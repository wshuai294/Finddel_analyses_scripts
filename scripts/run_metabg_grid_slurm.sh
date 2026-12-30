#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH -J metabg_case
#SBATCH -t 24:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/metabg_case_%A_%a.out
# Metagenome-background pair benchmark (iso_pair_metabg_v1): ONE array task = ONE row of <ROOT>/cases_<arm>/manifest.tsv
# (bench/build_metabg_case.py cases). A background case holds no reads.fq but reads.parts (the pair reads and the
# background fastq, one path per line): the task concatenates them into reads.fq, runs bench/run_pair_case.sh on the case
# dir (STATUS / stage_times.tsv; a finished stage is skipped on a resubmission), and when STATUS starts with DONE removes
# the materialised reads.fq and sim.pool/ (pool_size.txt keeps their sizes; KEEP_READS=1 keeps them). On any other status
# everything is kept, so a resubmission continues from the finished stages. Memory from sbatch (--mem); no timeout in
# here, SLURM owns the walltime.
# The code is a frozen snapshot (git archive of HEAD of ${FINDDEL_REPO:-$SLURM_SUBMIT_DIR}, taken once under a lock per
# commit) so edits in the live tree cannot reach a running job. Under sbatch $0 is the spooled copy: the repo is never
# derived from $0.
# Usage (from the repo root): sbatch --qos standard_expand -c 12 --mem <M> --array=1-N%20 scripts/run_metabg_grid_slurm.sh <ROOT>/cases_<arm>/manifest.tsv
# Env: FINDDEL_REPO (the worktree whose HEAD is frozen), KEEP_READS=1, SKIP_TOOLS=1 (Finddel only), TOOLS_ONLY=1,
#      T (threads, default $SLURM_CPUS_ON_NODE)
set -uo pipefail
MAN=${1:?manifest.tsv}
REPO=$(readlink -f "${FINDDEL_REPO:-${SLURM_SUBMIT_DIR:?run with sbatch from the repo root, or set FINDDEL_REPO}}")
[ -s "$REPO/finddel/cli.py" ] || { echo "no finddel/cli.py under $REPO: set FINDDEL_REPO"; exit 2; }   # bench/ comes from the analysis repository (bench/snapshot_analyses.sh)
LINE=$(sed -n "$(( ${SLURM_ARRAY_TASK_ID:-1} + 1 ))p" "$MAN")      # row k = line k+1 (line 1 is the header)
[ -n "$LINE" ] || { echo "no manifest row ${SLURM_ARRAY_TASK_ID:-1} in $MAN"; exit 2; }
CASE=$(echo "$LINE" | cut -f10)
if [ -e "$CASE/reads.parts" ] && [ ! -e "$CASE/reads.fq" ] && head -c 4 "$CASE/STATUS" 2>/dev/null | grep -q '^DONE'; then
  echo "already done: $CASE"; exit 0
fi
if [ -e "$CASE/reads.parts" ] && [ ! -e "$CASE/reads.fq" ]; then
  t0=$(date +%s)
  while read -r part; do
    [ -s "$part" ] || { echo "missing part $part"; rm -f "$CASE/reads.fq.tmp"; exit 2; }
    cat "$part"
  done < "$CASE/reads.parts" > "$CASE/reads.fq.tmp" || { echo "cat failed"; exit 2; }
  mv "$CASE/reads.fq.tmp" "$CASE/reads.fq"
  touch "$CASE/.reads_materialized"
  echo "== reads.fq materialised: $(stat -c %s "$CASE/reads.fq") bytes in $(( $(date +%s) - t0 )) s"
fi
[ -s "$CASE/reads.fq" ] || { echo "no reads.fq in $CASE"; exit 2; }
SNAPROOT=/groups/banfield/projects/multienv/findel/logs/pair_snap
COMMIT=$(git -C "$REPO" rev-parse --short HEAD); SNAP=$SNAPROOT/$COMMIT
mkdir -p "$SNAPROOT"
(
  flock 9
  if [ ! -e "$SNAP/.complete" ]; then
    rm -rf "$SNAP"; mkdir -p "$SNAP"
    git -C "$REPO" archive HEAD | tar -x -C "$SNAP" && bash /home/shuaiw/Finddel/bench/snapshot_analyses.sh "$SNAP" && touch "$SNAP/.complete"
  fi
  [ ! -e "$SNAP/.complete" ] || bash /home/shuaiw/Finddel/bench/snapshot_analyses.sh "$SNAP"     # an existing snapshot: the note when its bench/ is of another analyses commit
) 9>"$SNAPROOT/.lock"
[ -e "$SNAP/.complete" ] || { echo "snapshot $SNAP failed"; exit 2; }
export FINDDEL_ROOT=$SNAP
echo "== $(date '+%F %T') task ${SLURM_ARRAY_TASK_ID:-1} $CASE threads ${T:-${SLURM_CPUS_ON_NODE:-12}} code $SNAP ($COMMIT) mem ${SLURM_MEM_PER_NODE:-?}"
bash "$SNAP/bench/run_pair_case.sh" "$CASE" "${T:-${SLURM_CPUS_ON_NODE:-12}}"
rc=$?
echo "== $(date '+%F %T') exit $rc"
if [ -e "$CASE/.reads_materialized" ] && [ -f "$CASE/reads.fq" ] && [ ! -L "$CASE/reads.fq" ] \
   && head -c 4 "$CASE/STATUS" 2>/dev/null | grep -q '^DONE' && [ "${KEEP_READS:-0}" != 1 ]; then
  printf 'sim.pool_bytes\t%s\nreads.fq_bytes\t%s\n' "$(du -sb "$CASE/sim.pool" 2>/dev/null | cut -f1)" \
    "$(stat -c %s "$CASE/reads.fq")" > "$CASE/pool_size.txt"
  rm -f "$CASE/reads.fq"; rm -rf "$CASE/sim.pool"; rm -f "$CASE/.reads_materialized"
  echo "== removed reads.fq and sim.pool (sizes in $CASE/pool_size.txt)"
fi
exit $rc
