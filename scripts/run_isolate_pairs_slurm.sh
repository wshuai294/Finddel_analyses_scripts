#!/bin/bash
#SBATCH -p standard
#SBATCH -c 4
#SBATCH --mem 8G
#SBATCH -J iso_pairs
#SBATCH -t 12:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/iso_pairs_%A_%a.out
# Step 1 of the isolate-pair benchmark (bench/select_isolate_pairs.py): ONE array task = ONE host of <outroot>/hosts.txt
# (`<code>\t<host>` per line, written by step 0); the task aligns every relative of that host in pairs_todo_<code>.tsv
# (minimap2 asm5 + asm10, paftools call, collapsing) and writes pairs/<host>/<rel>.tsv + <rel>.summary.tsv (finished
# pairs are skipped on a resubmission). Afterwards: `python bench/select_isolate_pairs.py --gather`.
# Usage (from the repo root): sbatch --qos standard_expand --array=1-$(wc -l < hosts.txt)%20 scripts/run_isolate_pairs_slurm.sh <outroot>/hosts.txt
# Env: FINDDEL_REPO = the checkout whose bench/select_isolate_pairs.py runs (default: the directory sbatch was called
#      from, resolved with readlink -f; under sbatch $0 is the spooled copy, not the repo's script).
set -uo pipefail
HOSTS=${1:?hosts.txt (<code><TAB><host> per line)}
REPO=${FINDDEL_REPO:-$(readlink -f "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")/..}")}
[ -s "$REPO/bench/select_isolate_pairs.py" ] || { echo "no bench/select_isolate_pairs.py under $REPO: set FINDDEL_REPO"; exit 2; }
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID:-1}p" "$HOSTS")
[ -n "$LINE" ] || { echo "no host at line ${SLURM_ARRAY_TASK_ID:-1} of $HOSTS"; exit 2; }
CODE=$(echo "$LINE" | cut -f1); HOST=$(echo "$LINE" | cut -f2)
OUT=$(dirname "$(readlink -f "$HOSTS")")
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
echo "== $(date '+%F %T') task ${SLURM_ARRAY_TASK_ID:-1} $CODE $HOST threads ${SLURM_CPUS_ON_NODE:-4} code $REPO ($(git -C "$REPO" rev-parse --short HEAD 2>/dev/null))"
python "$REPO/bench/select_isolate_pairs.py" --out "$OUT" --task "$CODE" "$HOST" --threads "${SLURM_CPUS_ON_NODE:-4}"
rc=$?
echo "== $(date '+%F %T') exit $rc"
exit $rc
