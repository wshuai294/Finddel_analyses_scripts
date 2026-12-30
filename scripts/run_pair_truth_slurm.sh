#!/bin/bash
#SBATCH -p standard
#SBATCH -c 4
#SBATCH --mem 16G
#SBATCH -J pair_truth
#SBATCH -t 6:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/pair_truth_%A_%a.out
# Step 3 of the isolate-pair benchmark (bench/pair_truth.py): ONE array task = ONE line of the pair list
# (`<code>\t<host>\t<rel>`); writes <root>/truth/<host>__<rel>/ (truth.tsv, zones.tsv, other_sv.tsv, unplaced_rel_contigs.tsv,
# truth_events.fa, summary.tsv). A finished pair (truth.tsv present) is skipped on a resubmission.
# Usage (from the repo root): sbatch --qos standard_expand --array=1-$(wc -l < truth_pairs.txt)%20 scripts/run_pair_truth_slurm.sh <root>/truth_pairs.txt
# Afterwards: python bench/pair_truth.py --gather <root>/truth
# Env: FINDDEL_REPO = checkout whose bench/pair_truth.py runs (default: the directory sbatch was called from).
set -uo pipefail
LIST=${1:?pair list (<code><TAB><host><TAB><rel> per line)}
REPO=${FINDDEL_REPO:-$(readlink -f "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")/..}")}
[ -s "$REPO/bench/pair_truth.py" ] || { echo "no bench/pair_truth.py under $REPO: set FINDDEL_REPO"; exit 2; }
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID:-1}p" "$LIST")
[ -n "$LINE" ] || { echo "no pair at line ${SLURM_ARRAY_TASK_ID:-1} of $LIST"; exit 2; }
CODE=$(echo "$LINE" | cut -f1); HOST=$(echo "$LINE" | cut -f2); REL=$(echo "$LINE" | cut -f3)
ROOT=$(dirname "$(readlink -f "$LIST")")
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
echo "== $(date '+%F %T') task ${SLURM_ARRAY_TASK_ID:-1} $CODE $HOST $REL threads ${SLURM_CPUS_ON_NODE:-4} code $REPO ($(git -C "$REPO" rev-parse --short HEAD 2>/dev/null))"
python "$REPO/bench/pair_truth.py" --host "$HOST" --rel "$REL" --out "$ROOT/truth/${HOST}__${REL}" --threads "${SLURM_CPUS_ON_NODE:-4}"
rc=$?
echo "== $(date '+%F %T') exit $rc"
exit $rc
