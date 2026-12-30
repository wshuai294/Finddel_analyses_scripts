#!/bin/bash
#SBATCH -p standard
#SBATCH -c 4
#SBATCH -J pair_case
#SBATCH -t 24:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/pair_case_%A_%a.out
# Isolate-pair benchmark (iso_pair_v1): ONE array task = ONE row of <outroot>/manifest.tsv (bench/build_pair_case.py);
# the task runs bench/run_pair_case.sh on the row's case_dir (STATUS / TOOLS_STATUS / stage_times.tsv in the case dir;
# a finished stage is skipped on a resubmission). Memory from sbatch (--mem); no timeout in here, SLURM owns the walltime.
# The code is a frozen snapshot (git archive of HEAD of ${FINDDEL_REPO:-$SLURM_SUBMIT_DIR}, taken once under a lock per
# commit) so edits in the live tree cannot reach a running job. Under sbatch $0 is the spooled copy: the repo is never
# derived from $0.
# Usage (from the repo root): sbatch --qos standard_expand --array=1-N%20 --mem 64G scripts/run_pair_grid_slurm.sh <outroot>/manifest.tsv
# Env: SKIP_TOOLS=1 (Finddel only), TOOLS_ONLY=1, FINDDEL_REPO, T (threads, default $SLURM_CPUS_ON_NODE), and for the
#      Nanopore arms PLATFORM=ont, MAP_PRESET, MI, MI_ANALYSIS (sbatch exports the caller's environment; run_strain_case.sh)
set -uo pipefail
MAN=${1:?manifest.tsv}
REPO=$(readlink -f "${FINDDEL_REPO:-${SLURM_SUBMIT_DIR:?run with sbatch from the repo root, or set FINDDEL_REPO}}")
[ -s "$REPO/finddel/cli.py" ] || { echo "no finddel/cli.py under $REPO: set FINDDEL_REPO"; exit 2; }   # bench/ comes from the analysis repository (bench/snapshot_analyses.sh)
LINE=$(sed -n "$(( ${SLURM_ARRAY_TASK_ID:-1} + 1 ))p" "$MAN")      # row k = line k+1 (line 1 is the header)
[ -n "$LINE" ] || { echo "no manifest row ${SLURM_ARRAY_TASK_ID:-1} in $MAN"; exit 2; }
CASE=$(echo "$LINE" | cut -f10)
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
echo "== $(date '+%F %T') task ${SLURM_ARRAY_TASK_ID:-1} $CASE threads ${T:-${SLURM_CPUS_ON_NODE:-4}} code $SNAP ($COMMIT) mem ${SLURM_MEM_PER_NODE:-?}"
bash "$SNAP/bench/run_pair_case.sh" "$CASE" "${T:-${SLURM_CPUS_ON_NODE:-4}}"
rc=$?
echo "== $(date '+%F %T') exit $rc"
exit $rc
