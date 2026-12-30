#!/bin/bash
#SBATCH -p standard
#SBATCH -c 1
#SBATCH --mem 8G
#SBATCH -t 12:00:00
#SBATCH -J ont_heldout_build
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/ont_heldout_build_%A_%a.out
# Nanopore isolate-pair benchmark, held-out cases: ONE array task builds the nine figure cases of ONE pair, or the self
# case of ONE isolate (bench/ont_isolates/build_heldout_cases.py; refused without <iso_pair_ont_v1>/FREEZE). The work
# is reading two isolates' fastq files once per case (minutes each), so the 34 pairs / 48 isolates go in parallel.
# Usage (from a checkout that is not edited while the array runs, e.g. a detached pin):
#   python bench/ont_isolates/build_heldout_cases.py --list
#   sbatch --array=1-34%10 scripts/run_ont_heldout_build_slurm.sh pair <outroot>
#   sbatch --array=1-48%10 scripts/run_ont_heldout_build_slurm.sh self <outroot>
# A later selection: HELDOUT_TAG=<tag> in the environment of sbatch (build_heldout_cases.py --tag).
set -uo pipefail
WHAT=${1:?pair|self}; OUT=${2:?outroot}
REPO=$(readlink -f "${FINDDEL_REPO:-${SLURM_SUBMIT_DIR:?run with sbatch from the repo root, or set FINDDEL_REPO}}")
export PATH=/home/shuaiw/miniconda3/envs/finddel/bin:$PATH
echo "== $(date '+%F %T') $WHAT ${SLURM_ARRAY_TASK_ID:?array task} -> $OUT (code $REPO $(git -C "$REPO" rev-parse --short HEAD))"
python "$REPO/bench/ont_isolates/build_heldout_cases.py" --$WHAT "$SLURM_ARRAY_TASK_ID" --outroot "$OUT"
rc=$?
echo "== $(date '+%F %T') exit $rc"
exit $rc
