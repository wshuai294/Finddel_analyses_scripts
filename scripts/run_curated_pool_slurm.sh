#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH -J curated_pool
#SBATCH -t 6:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/curated_pool_%A_%a.out
# One whole-read recruitment pool per RES sample of the curated CPR round (shuai 2026-11-06), as an ARRAY so this
# window never runs more than 15 jobs: array task i = row i of samples.tsv (sample<TAB>fastq) -> the body of
# scripts/run_run2_pool_slurm.sh with ROOT=$C/pools and FQ=<fastq> (idempotent on pool/pool.fa.mmi). A RES pool is
# ~3.7 M HiFi reads: ~29 GB pool.fa + ~45 GB index, built in 10-15 min at ~100-135 GB RSS (soil_s1_1 3.2 M reads:
# 131 GB), so the driver submits with --mem 200G. No `timeout`: SLURM owns the walltime.
# Usage: sbatch --array=1-30%15 --qos standard_expand --mem 200G --export=ALL,SNAP=<frozen code> \
#          scripts/run_curated_pool_slurm.sh [samples.tsv]
set -uo pipefail
C=${C:-/groups/banfield/projects/multienv/findel/curated_cpr}
SAMPLES=${1:-$C/samples.tsv}
LINE=$(( ${SLURM_ARRAY_TASK_ID:-1} + 1 ))
IFS=$'\t' read -r S FQ <<< "$(sed -n "${LINE}p" $SAMPLES)"
[ -n "${S:-}" ] || { echo "no row $LINE in $SAMPLES"; exit 0; }
echo "task ${SLURM_ARRAY_TASK_ID:-1}: sample $S reads $FQ -> $C/pools/$S/pool"
ROOT=$C/pools FQ=$FQ SNAP=${SNAP:-$C/.code/pool_${SLURM_ARRAY_JOB_ID:-local}} bash /home/shuaiw/Finddel/scripts/run_run2_pool_slurm.sh $S
