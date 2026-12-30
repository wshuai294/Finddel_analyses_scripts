#!/bin/bash
#SBATCH -p standard
#SBATCH -c 24
#SBATCH --mem 24G
#SBATCH -J lsr_rna_rice
#SBATCH -t 2-00:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/lsr_rna_boundary/2026-11-22_rice/logs/map_%A_%a.out
# Local-alignment mapping of ONE RES metatranscriptome for the rice arm of the LSR boundary read-out
# (bench/lsr_rna_boundary_rice.py builds the reference, bench/lsr_rna_boundary_rice_quant.py reads the BAMs).
# Per sample: bbduk bait k=25 against the WHOLE representative contigs that carry >= 1 LSR-at-tRNA locus (reads are already
# adapter / quality trimmed: *_trim_clean.PE.{1,2}.fastq.gz, no trim step) | bowtie2 --local -X 1000 to the bowtie2 index of
# the SAME baited contigs, mapped AND unmapped mates kept | samtools sort, index, flagstat | <sample>.map.done.
# The array task picks line $SLURM_ARRAY_TASK_ID of tasks.tsv (run, reads dir, index prefix, bait fasta, bam dir, study).
# No timeout (SLURM owns the walltime); threads from $SLURM_CPUS_ON_NODE; positional arguments only (an --export list would
# remove the IPC). The QOS is passed at submission. HEAD=<n> maps only the first n read pairs into <bam dir>_head<n>/ (smoke
# test, plain bash).
# Usage: sbatch --array=1-90%20 [--qos ...] <frozen copy>/run_lsr_rna_boundary_rice_slurm.sh <out root> <tasks.tsv>
#        (plain bash: TASK=<line number> [T=<threads>] [HEAD=<pairs>] bash scripts/run_lsr_rna_boundary_rice_slurm.sh <out root> <tasks.tsv>)
set -euo pipefail
export PATH=/shared/software/bin:$PATH
OUT=${1:?out root}; TASKS=${2:?tasks.tsv}
N=${SLURM_ARRAY_TASK_ID:-${TASK:?line number of tasks.tsv}}
T=${SLURM_CPUS_ON_NODE:-${T:-8}}; HEAD=${HEAD:-0}
IFS=$'\t' read -r R READS IDX BAIT BAMDIR STUDY < <(sed -n "${N}p" "$TASKS")
O=$BAMDIR; [ "$HEAD" -gt 0 ] && O=${BAMDIR}_head$HEAD
mkdir -p "$O"
echo "start $(date) host $(hostname) run $R study $STUDY threads $T head $HEAD bait $BAIT index $IDX"
[ -e $O/$R.map.done ] && { echo "already mapped"; exit 0; }
f1=$READS/${R}_trim_clean.PE.1.fastq.gz; f2=$READS/${R}_trim_clean.PE.2.fastq.gz
[ -e $f1 ] && [ -e $f2 ] || { echo "$R: reads missing in $READS"; exit 1; }
[ -e $BAIT ] || { echo "no bait $BAIT"; exit 1; }
[ -e $IDX.1.bt2 ] || [ -e $IDX.1.bt2l ] || { echo "no bowtie2 index $IDX"; exit 1; }
lim=""; [ "$HEAD" -gt 0 ] && lim="reads=$HEAD"
TB=$((T > 8 ? 4 : 2)); TA=$((T - TB)); TS=$((T > 8 ? 4 : 2))
bbduk.sh -Xmx8g threads=$TB in1=$f1 in2=$f2 $lim ref=$BAIT k=25 outm=stdout.fq 2> $O/$R.bait.log \
  | bowtie2 -p $TA --local -x $IDX --interleaved - -X 1000 2> $O/$R.bowtie2.log \
  | samtools sort -@ $TS -m 1500M -T $O/$R.tmp -o $O/$R.bam -
samtools index -@ $TS $O/$R.bam
samtools flagstat -@ $TS $O/$R.bam > $O/$R.flagstat
grep -E "^Input:|^Contaminants:" $O/$R.bait.log || true
tail -n 6 $O/$R.bowtie2.log
touch $O/$R.map.done
echo "done $(date)"
