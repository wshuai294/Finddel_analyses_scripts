#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 40G
#SBATCH -J lsr_rna_bnd
#SBATCH -t 2-00:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/lsr_rna_boundary/2026-11-21/logs/map_%A_%a.out
# Local-alignment mapping of ONE metatranscriptome run for the LSR boundary read-out (bench/lsr_rna_boundary_quant.py --mode local).
# Per run: bbduk adapter / quality trim (as scripts/run_loot_rna_map_slurm.sh) | bbduk bait k=25 against the WHOLE genomes of every
# MAG with an LSR-at-tRNA locus (bench/lsr_rna_boundary_bait.py) | bowtie2 --local to the study's bowtie2 index (626 groundwater
# MAGs / 3 digester MAGs), mapped AND unmapped mates kept | samtools sort, index, flagstat | <run>.map.done. The array task
# picks line $SLURM_ARRAY_TASK_ID of tasks.tsv (run, reads dir, index prefix, bait fasta, bam dir, study). No timeout (SLURM
# owns the walltime); threads from $SLURM_CPUS_ON_NODE; positional arguments only (an --export list would remove the IPC).
# HEAD=<n> maps only the first n read pairs into <bam dir>_head<n>/ (smoke test, plain bash).
# Usage: sbatch --array=1-11 scripts/run_lsr_rna_boundary_slurm.sh <out root> <tasks.tsv>
#        (plain bash: TASK=<line number> bash scripts/run_lsr_rna_boundary_slurm.sh <out root> <tasks.tsv>)
set -euo pipefail
export PATH=/shared/software/bin:$PATH
OUT=${1:?out root}; TASKS=${2:?tasks.tsv}
N=${SLURM_ARRAY_TASK_ID:-${TASK:?line number of tasks.tsv}}
T=${SLURM_CPUS_ON_NODE:-${T:-8}}; HEAD=${HEAD:-0}
IFS=$'\t' read -r R READS IDX BAIT BAMDIR STUDY < <(sed -n "${N}p" "$TASKS")
ADAPT=/shared/software/bbmap/39.10/resources/adapters.fa; [ -e $ADAPT ] || ADAPT=/shared/software/bbmap/v38.78/resources/adapters.fa
O=$BAMDIR; [ "$HEAD" -gt 0 ] && O=${BAMDIR}_head$HEAD
mkdir -p "$O"
echo "start $(date) host $(hostname) run $R study $STUDY threads $T head $HEAD bait $BAIT index $IDX"
[ -e $O/$R.map.done ] && { echo "already mapped"; exit 0; }
[ -e $READS/$R/fetch.done ] || { echo "$R: reads not fetched"; exit 1; }
[ -e $BAIT ] || { echo "no bait $BAIT"; exit 1; }
[ -e $IDX.1.bt2 ] || [ -e $IDX.1.bt2l ] || { echo "no bowtie2 index $IDX"; exit 1; }
f1=$(ls $READS/$R/*_1.fastq.gz); f2=$(ls $READS/$R/*_2.fastq.gz)
lim=""; [ "$HEAD" -gt 0 ] && lim="reads=$HEAD"
TB=$((T > 8 ? 4 : 2)); TA=$((T - TB)); TS=$((T > 8 ? 4 : 2))
bbduk.sh -Xmx4g threads=$TB in1=$f1 in2=$f2 out=stdout.fq interleaved=t $lim ref=$ADAPT ktrim=r k=23 mink=11 hdist=1 tpe tbo \
    qtrim=rl trimq=10 minlen=50 2> $O/$R.bbduk.log \
  | bbduk.sh -Xmx8g threads=$TB in=stdin.fq interleaved=t ref=$BAIT k=25 outm=stdout.fq 2> $O/$R.bait.log \
  | bowtie2 -p $TA --local -x $IDX --interleaved - -X 1000 2> $O/$R.bowtie2.log \
  | samtools sort -@ $TS -m 1500M -T $O/$R.tmp -o $O/$R.bam -
samtools index -@ $TS $O/$R.bam
samtools flagstat -@ $TS $O/$R.bam > $O/$R.flagstat
grep -E "^Input:|^Result:" $O/$R.bbduk.log || true
grep -E "^Input:|^Contaminants:" $O/$R.bait.log || true
tail -n 6 $O/$R.bowtie2.log
touch $O/$R.map.done
echo "done $(date)"
