#!/bin/bash
#SBATCH -J loot_res
#SBATCH -p standard
#SBATCH --qos standard_expand
#SBATCH -c 24
#SBATCH --mem 48G
#SBATCH --array=1-30%8
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/loot_rice/%A_%a.out
# cmsearch of the LOOT RNA model (Rfam RF03000, gathering threshold, the release's setting) on one whole metagenome
# assembly per task: the LOOT census of the 30 rice (RES) hifiasm-meta assemblies.
# usage: sbatch scripts/run_loot_res_scan_slurm.sh <assemblies.txt, one FASTA path per line> <out dir>
# output: <out dir>/tbl/<assembly folder name>.tbl
set -euo pipefail
LIST=$1
OUT=$2
CM=/groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09/pattern/RF03000.cm
FA=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST" | cut -f1)
NAME=$(basename "$(dirname "$FA")")
mkdir -p "$OUT/tbl"
echo "$(date) start $NAME on $(hostname), ${SLURM_CPUS_ON_NODE:-1} threads"
/home/shuaiw/miniconda3/envs/bakta_env/bin/cmsearch --cpu "${SLURM_CPUS_ON_NODE:-1}" --cut_ga \
    --tblout "$OUT/tbl/$NAME.tbl.tmp" -o /dev/null "$CM" "$FA"
mv "$OUT/tbl/$NAME.tbl.tmp" "$OUT/tbl/$NAME.tbl"
echo "$(date) done $NAME: $(grep -vc '^#' "$OUT/tbl/$NAME.tbl") hits"
