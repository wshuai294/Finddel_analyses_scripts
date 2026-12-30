#!/bin/bash
#SBATCH -p standard
#SBATCH -c 24
#SBATCH --mem 32G
#SBATCH -J lsr_rna_aspo
#SBATCH -t 1-00:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/lsr_rna_boundary/2026-11-22_aspo/logs/map_%A_%a.out
# Local-alignment mapping of ONE Aspo deep-groundwater metatranscriptome (PRJNA1023754, raw NovaSeq pairs, NOT trimmed) for the
# aspo arm of the LSR boundary read-out (bench/lsr_rna_boundary_aspo.py builds the reference, bench/lsr_rna_boundary_rice_quant.py
# --study aspo reads the BAMs). Per run: bbduk adapter / quality trim (as scripts/run_lsr_rna_boundary_slurm.sh) | bbduk bait k=25
# against the WHOLE representative MAGs with >= 1 locus, rRNA stretches masked to N (tasks.tsv column 4 = ref/bait_aspo_masked.fna) | bowtie2 --local -X 1000 to the index of the SAME MAGs, mapped AND
# unmapped mates kept | samtools sort (temp files in the run's BAM dir, not /tmp), index, flagstat | <run>.map.done.
# Task = line $SLURM_ARRAY_TASK_ID of tasks.tsv (run, reads dir, index prefix, bait fasta, bam dir, study). No timeout (SLURM owns
# the walltime); threads from $SLURM_CPUS_ON_NODE; positional arguments only. QOS passed at submission.
# HEAD=<n>: first n read pairs only, output to <bam dir>_head<n>/ (smoke test, plain bash). SE=1: single-end smoke test of
# <run>_1 only (chain check when mate 2 is not downloaded yet; no pairing, trim and bait on one mate).
# Usage: sbatch --array=1-3 <frozen copy> <out root> <tasks.tsv>
#        (plain bash: TASK=<line> [T=<threads>] [HEAD=<pairs>] [SE=1] bash scripts/run_lsr_rna_boundary_aspo_slurm.sh <out root> <tasks.tsv>)
set -euo pipefail
export PATH=/shared/software/bin:$PATH
OUT=${1:?out root}; TASKS=${2:?tasks.tsv}
N=${SLURM_ARRAY_TASK_ID:-${TASK:?line number of tasks.tsv}}
T=${SLURM_CPUS_ON_NODE:-${T:-8}}; HEAD=${HEAD:-0}; SE=${SE:-0}
IFS=$'\t' read -r R READS IDX BAIT BAMDIR STUDY < <(sed -n "${N}p" "$TASKS")
ADAPT=/shared/software/bbmap/39.10/resources/adapters.fa; [ -e $ADAPT ] || ADAPT=/shared/software/bbmap/v38.78/resources/adapters.fa
O=$BAMDIR; [ "$HEAD" -gt 0 ] && O=${BAMDIR}_head$HEAD
[ "$SE" = 1 ] && O=${O}_se
mkdir -p "$O"
echo "start $(date) host $(hostname) run $R study $STUDY threads $T head $HEAD se $SE bait $BAIT index $IDX"
[ -e $O/$R.map.done ] && { echo "already mapped"; exit 0; }
f1=$READS/${R}_1.fastq.gz; f2=$READS/${R}_2.fastq.gz
[ -e $f1 ] || { echo "$R: no $f1"; exit 1; }
if [ "$SE" != 1 ]; then
  [ -e $READS/fetch.done ] || [ "$HEAD" -gt 0 ] || { echo "$R: reads not fetched"; exit 1; }
  [ -e $f2 ] && [ ! -e $f2.aria2 ] || [ "$HEAD" -gt 0 ] || { echo "$R: mate 2 missing"; exit 1; }
fi
[ -e $BAIT ] || { echo "no bait $BAIT"; exit 1; }
[ -e $IDX.1.bt2 ] || [ -e $IDX.1.bt2l ] || { echo "no bowtie2 index $IDX"; exit 1; }
lim=""; [ "$HEAD" -gt 0 ] && lim="reads=$HEAD"
TB=$((T > 8 ? 4 : 2)); TA=$((T - TB)); TS=$((T > 8 ? 4 : 2))
if [ "$SE" = 1 ]; then
  bbduk.sh -Xmx4g threads=$TB in=$f1 out=stdout.fq interleaved=f $lim ref=$ADAPT ktrim=r k=23 mink=11 hdist=1 qtrim=rl trimq=10 minlen=50 2> $O/$R.bbduk.log \
    | bbduk.sh -Xmx8g threads=$TB in=stdin.fq interleaved=f ref=$BAIT k=25 outm=stdout.fq 2> $O/$R.bait.log \
    | bowtie2 -p $TA --local -x $IDX -U - 2> $O/$R.bowtie2.log \
    | samtools sort -@ $TS -m 1500M -T $O/$R.tmp -o $O/$R.bam -
else
  bbduk.sh -Xmx4g threads=$TB in1=$f1 in2=$f2 out=stdout.fq $lim ref=$ADAPT ktrim=r k=23 mink=11 hdist=1 tpe tbo qtrim=rl trimq=10 minlen=50 2> $O/$R.bbduk.log \
    | bbduk.sh -Xmx8g threads=$TB in=stdin.fq interleaved=t ref=$BAIT k=25 outm=stdout.fq 2> $O/$R.bait.log \
    | bowtie2 -p $TA --local -x $IDX --interleaved - -X 1000 2> $O/$R.bowtie2.log \
    | samtools sort -@ $TS -m 1500M -T $O/$R.tmp -o $O/$R.bam -
fi
samtools index -@ $TS $O/$R.bam
samtools flagstat -@ $TS $O/$R.bam > $O/$R.flagstat
grep -E "^Input:|^Result:" $O/$R.bbduk.log || true
grep -E "^Input:|^Contaminants:" $O/$R.bait.log || true
tail -n 6 $O/$R.bowtie2.log
touch $O/$R.map.done
echo "done $(date)"
