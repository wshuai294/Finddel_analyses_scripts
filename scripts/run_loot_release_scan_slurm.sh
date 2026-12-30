#!/bin/bash
#SBATCH -J loot_scan
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem 24G
#SBATCH --array=0-9%10
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/loot_release/%A_%a.out
# cmsearch of the LOOT RNA model (Rfam RF03000, gathering threshold) on one chunk of the release genomes
# (bench/loot_release_prep.py). usage: sbatch scripts/run_loot_release_scan_slurm.sh <out dir>
set -euo pipefail
OUT=$1
CM=/groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09/pattern/RF03000.cm
i=$SLURM_ARRAY_TASK_ID
echo "$(date) start chunk $i on $(hostname), ${SLURM_CPUS_ON_NODE:-1} threads"
/home/shuaiw/miniconda3/envs/bakta_env/bin/cmsearch --cpu "${SLURM_CPUS_ON_NODE:-1}" --cut_ga --tblout "$OUT/chunks/chunk_$i.tbl.tmp" -o /dev/null "$CM" "$OUT/chunks/chunk_$i.fna"
mv "$OUT/chunks/chunk_$i.tbl.tmp" "$OUT/chunks/chunk_$i.tbl"
echo "$(date) done chunk $i: $(grep -vc '^#' "$OUT/chunks/chunk_$i.tbl") hits"
