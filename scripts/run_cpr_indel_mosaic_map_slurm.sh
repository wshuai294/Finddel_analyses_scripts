#!/bin/bash
#SBATCH -p standard
#SBATCH -J mosaic_map
#SBATCH -c 12
#SBATCH --mem 60G
#SBATCH -t 24:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/mosaic_map_%j.out
# Mosaic scan of the CPR InDels: every release genome, InDel sequence and pair genome (queries) on the contexts of
# the CPR records (reference). Inputs from bench/cpr_indel_mosaic_inputs.py.
#   -N 5000 -p 0.02       a genome region is reported on every context it fits, not only on the best one
#   -U 1000,1000000       minimizers up to 1,000 copies in the reference are used (the reference is redundant:
#                         one element family = many records)
# usage: sbatch -c 24 --qos standard_expand scripts/run_cpr_indel_mosaic_map_slurm.sh <out dir>
set -euo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
OUT=$1
INP=$OUT/input
minimap2 -cx asm20 --cs -N 5000 -p 0.02 -U 1000,1000000 -t "$SLURM_CPUS_ON_NODE" \
    "$INP/cpr_contexts.fa" "$INP/queries.fa" > "$OUT/queries_on_contexts.paf.tmp"
mv "$OUT/queries_on_contexts.paf.tmp" "$OUT/queries_on_contexts.paf"
wc -l "$OUT/queries_on_contexts.paf"
