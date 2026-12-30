#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 32G
#SBATCH -t 12:00:00
#SBATCH -J trna_glu_reads
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/trna_glu_reads_%A_%a.out
# Array wrapper: task i = row i of samples.tsv (header skipped). Runs the frozen copy of the screen script.
# Usage: sbatch --array=1-30%8 run_cpr_trna_glu_modules_reads_slurm.sh   (no arguments; no --export)
set -euo pipefail
ROOT=/groups/banfield/projects/multienv/findel/curated_cpr
OUT=$ROOT/summary/2026-11-06_50c1fe7/trna_glu_synteny/modules_reads
PY=/home/shuaiw/miniconda3/envs/finddel/bin/python
export PATH=/home/shuaiw/miniconda3/envs/finddel/bin:$PATH
export SLURM_CPUS_ON_NODE=${SLURM_CPUS_ON_NODE:-1}
line=$(awk -F'\t' -v i="$SLURM_ARRAY_TASK_ID" 'NR==i+1' $ROOT/samples.tsv)
sample=$(echo "$line" | cut -f1)
fastq=$(echo "$line" | cut -f2)
if [ -e $OUT/$sample.DONE ]; then echo "skip $sample (DONE)"; exit 0; fi
echo "task $SLURM_ARRAY_TASK_ID sample $sample threads $SLURM_CPUS_ON_NODE"
$PY $OUT/code/cpr_trna_glu_modules_reads.py screen "$sample" "$fastq" $OUT
