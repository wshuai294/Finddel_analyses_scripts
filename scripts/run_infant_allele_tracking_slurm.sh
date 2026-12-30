#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 16G
#SBATCH -J allele_track
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/allele_track_%A_%a.out
# All reads of one infant gut sample against the locus windows of bench/infant_allele_tracking.py (prep), mapped reads only.
#   sbatch --array=1-<n samples>%8 scripts/run_infant_allele_tracking_slurm.sh <out dir>
# Task i = line i + 1 of <out dir>/samples.tsv (sample, cohort, subject, visit, fastq).
set -euo pipefail
OUT=$1
N=$SLURM_CPUS_ON_NODE
BIN=/home/shuaiw/miniconda3/envs/finddel/bin
read -r SAMPLE _ _ _ FQ < <(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$OUT/samples.tsv")
echo "start $(date) $(hostname) $SAMPLE $FQ cpus=$N"
mkdir -p "$OUT/bam"
if [ ! -s "$OUT/bam/$SAMPLE.bam.bai" ]; then
    $BIN/minimap2 -ax map-hifi --secondary=no -Y -t "$N" "$OUT/windows.fa" "$FQ" 2> "$OUT/bam/$SAMPLE.minimap2.log" \
        | $BIN/samtools view -b -F 4 - | $BIN/samtools sort -o "$OUT/bam/$SAMPLE.bam.tmp" -
    mv "$OUT/bam/$SAMPLE.bam.tmp" "$OUT/bam/$SAMPLE.bam"
    $BIN/samtools index "$OUT/bam/$SAMPLE.bam"
fi
echo "done $(date) mapped $($BIN/samtools view -c "$OUT/bam/$SAMPLE.bam")"
