#!/bin/bash
#SBATCH -p standard
#SBATCH -c 4
#SBATCH --mem 16G
#SBATCH -J iso_purity
#SBATCH -t 4:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/iso_purity_%A_%a.out
# Step 2a of the isolate-pair benchmark (bench/isolate_purity.py): ONE array task = ONE line of the list
# (`<code>\t<isolate>`, isolates_to_screen.txt); writes <outroot>/<isolate>/purity.tsv and the detail files.
# Pass 2 (species test against purity/skani_db, clip hot spots, 2 kb end zones on circular contigs too): each task removes its
# old purity.tsv first; --gather keeps only rows with pass == 2.
# Afterwards: python bench/isolate_purity.py --gather <outroot>
# Usage (repo root): sbatch --qos standard_expand --array=1-N%20 scripts/run_isolate_purity_slurm.sh <list>
# Env: FINDDEL_REPO = checkout whose bench/isolate_purity.py runs (default: sbatch's submit directory, readlink -f);
#      PURITY_OUT = output root (default /groups/banfield/projects/multienv/findel/sim/iso_pair_v1/purity).
set -uo pipefail
LIST=${1:?list (<code><TAB><isolate> per line)}
REPO=${FINDDEL_REPO:-$(readlink -f "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")/..}")}
[ -s "$REPO/bench/isolate_purity.py" ] || { echo "no bench/isolate_purity.py under $REPO: set FINDDEL_REPO"; exit 2; }
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID:-1}p" "$LIST")
[ -n "$LINE" ] || { echo "no line ${SLURM_ARRAY_TASK_ID:-1} in $LIST"; exit 2; }
ISO=$(echo "$LINE" | cut -f2)
OUT=${PURITY_OUT:-/groups/banfield/projects/multienv/findel/sim/iso_pair_v1/purity}
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
export PATH=/shared/software/bin:$PATH
echo "== $(date '+%F %T') task ${SLURM_ARRAY_TASK_ID:-1} $LINE threads ${SLURM_CPUS_ON_NODE:-4} code $REPO ($(git -C "$REPO" rev-parse --short HEAD 2>/dev/null))"
python "$REPO/bench/isolate_purity.py" --isolate "$ISO" --out "$OUT" --threads "${SLURM_CPUS_ON_NODE:-4}"
rc=$?
echo "== $(date '+%F %T') exit $rc"
exit $rc
