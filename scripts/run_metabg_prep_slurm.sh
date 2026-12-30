#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 32G
#SBATCH -J metabg_prep
#SBATCH -t 24:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/metabg_prep_%j.out
# iso_pair_metabg_v1, the preparation of ONE background sample (bench/build_metabg_case.py): `bg` writes the
# background fastq (read names bg_<sample>_...; a seeded draw at <fraction>), `screen` maps it to every host genome
# of the pairs (one minimap2 run per genome) and writes the species-absence gate. No timeout in here: SLURM owns
# the walltime. The code is a frozen snapshot of HEAD (git archive, as scripts/run_pair_grid_slurm.sh).
# Usage (from the repo root): sbatch scripts/run_metabg_prep_slurm.sh <sample> <reads.fq.gz> <fraction> [root]
# Env: FINDDEL_REPO (the worktree whose HEAD is frozen), SRC_ROOT (the iso_pair_v1 case tree), PAIRS (pairs_metabg.tsv,
#      default <root>/pairs_metabg.tsv).
set -uo pipefail
SAMPLE=${1:?sample}; READS=${2:?reads fastq(.gz)}; FRACTION=${3:?fraction (1 = all reads)}
ROOT=${4:-/groups/banfield/projects/multienv/findel/sim/iso_pair_metabg_v1}
SRC_ROOT=${SRC_ROOT:-/groups/banfield/projects/multienv/findel/sim/iso_pair_v1/cases}
PAIRS=${PAIRS:-$ROOT/pairs_metabg.tsv}
REPO=$(readlink -f "${FINDDEL_REPO:-${SLURM_SUBMIT_DIR:?run with sbatch from the repo root, or set FINDDEL_REPO}}")
[ -s "$REPO/finddel/cli.py" ] || { echo "no finddel/cli.py under $REPO: set FINDDEL_REPO"; exit 2; }   # bench/ comes from the analysis repository (bench/snapshot_analyses.sh)
[ -s "$PAIRS" ] || { echo "no pairs table $PAIRS (build_metabg_case.py select)"; exit 2; }
SNAPROOT=/groups/banfield/projects/multienv/findel/logs/pair_snap
COMMIT=$(git -C "$REPO" rev-parse --short HEAD); SNAP=$SNAPROOT/$COMMIT
mkdir -p "$SNAPROOT" "$ROOT/bg" "$ROOT/screen"
(
  flock 9
  if [ ! -e "$SNAP/.complete" ]; then
    rm -rf "$SNAP"; mkdir -p "$SNAP"
    git -C "$REPO" archive HEAD | tar -x -C "$SNAP" && bash /home/shuaiw/Finddel/bench/snapshot_analyses.sh "$SNAP" && touch "$SNAP/.complete"
  fi
  [ ! -e "$SNAP/.complete" ] || bash /home/shuaiw/Finddel/bench/snapshot_analyses.sh "$SNAP"     # an existing snapshot: the note when its bench/ is of another analyses commit
) 9>"$SNAPROOT/.lock"
[ -e "$SNAP/.complete" ] || { echo "snapshot $SNAP failed"; exit 2; }
source "${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}" && conda activate finddel
T=${SLURM_CPUS_ON_NODE:-4}
BG=$ROOT/bg/$SAMPLE.fq
echo "== $(date '+%F %T') $SAMPLE reads $READS fraction $FRACTION code $SNAP ($COMMIT) threads $T"
if [ ! -s "$BG" ]; then
  python "$SNAP/bench/build_metabg_case.py" bg --sample "$SAMPLE" --reads "$READS" --out "$BG" --fraction "$FRACTION" || { echo "bg failed"; exit 1; }
fi
cat "$BG.stats.tsv"
# the genomes: every host of the pairs table, plus every relative that is the host of some case of the source tree
# (the relatives' own assemblies are not on disk otherwise; a relative is the host's species at ANI >= 98.75 %)
GENOMES=()
for iso in $(awk -F'\t' 'NR > 1 {print $2; print $3}' "$PAIRS" | sort -u); do
  fa=$(ls "$SRC_ROOT"/pair_*_"${iso}"_*/af0.5_d30_bg0_s1/ref.fa 2>/dev/null | head -1)
  [ -n "$fa" ] && GENOMES+=("$iso=$fa") || echo "no assembly on disk for $iso (a relative): not screened"
done
echo "== $(date '+%F %T') screen against ${#GENOMES[@]} genomes"
python "$SNAP/bench/build_metabg_case.py" screen --sample "$SAMPLE" --bg "$BG" --genome "${GENOMES[@]}" --out "$ROOT/screen/$SAMPLE" --threads "$T"
rc=$?
echo "== $(date '+%F %T') exit $rc"
[ $rc -eq 0 ] && cat "$ROOT/screen/$SAMPLE/gate.tsv"
exit $rc
