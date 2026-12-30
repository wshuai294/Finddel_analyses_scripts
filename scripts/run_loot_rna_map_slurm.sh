#!/bin/bash
#SBATCH -p standard
#SBATCH -c 24
#SBATCH --mem 64G
#SBATCH -J loot_rna_map
#SBATCH -t 2-00:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/loot_rna/map_%j.out
# Map ONE paired-end (meta)transcriptome run (scripts/run_loot_rna_fetch_slurm.sh) to the study's reference genomes
# for the LOOT RNA transcription test (bench/loot_rna_quant.py): bbduk (adapters, quality 10, >= 50 bp) piped into
# bowtie2 (end-to-end, -X 1000, unaligned pairs dropped), sorted BAM + index + flagstat. The reference is every genome
# of the study (<study dir>/ref/ref.fna + bowtie2 index ref): a community's reads go to their own genome, not to the
# LOOT carriers only. HEAD=<n> maps the first n read pairs only (smoke test) into <study dir>/bam_head<n>/.
# BAIT=<fasta> (large metatranscriptomes): only the read pairs that share a 23-mer with the bait genomes (the LOOT
# carriers, <study dir>/annot/loot_genomes.fna) go on to bowtie2, which still maps them against EVERY genome. A read
# that aligns to a bait genome at >= 97 % identity over >= 100 bp holds an exact 23-mer of it, so the coverage of the
# LOOT carriers is that of a full mapping; the other genomes' coverage is NOT complete in this mode. BAIT_MEM = the
# bait filter's Java heap (default 8g: the 33 groundwater carrier genomes, 31 M 23-mers, use 1.7 GB). With the bait the
# whole pipeline needs ~20 GB at 12 threads (trimmer 4 GB, bait 8 GB, bowtie2 index, sort 4 x 1.5 GB).
# Idempotent on <run>.map.done.
# Usage: sbatch scripts/run_loot_rna_map_slurm.sh <study dir> <reads dir> <run>     (also runs under plain bash, T=<threads>)
set -euo pipefail
export PATH=/shared/software/bin:$PATH
S=${1:?study dir}; READS=${2:?reads dir}; R=${3:?run accession}
T=${T:-${SLURM_CPUS_PER_TASK:-8}}; HEAD=${HEAD:-0}; BAIT=${BAIT:-}; BAIT_MEM=${BAIT_MEM:-8g}
ADAPT=/shared/software/bbmap/39.10/resources/adapters.fa; [ -e $ADAPT ] || ADAPT=/shared/software/bbmap/v38.78/resources/adapters.fa
O=$S/bam; [ "$HEAD" -gt 0 ] && O=$S/bam_head$HEAD
mkdir -p $O
echo "start $(date) host $(hostname) run $R study $S threads $T head $HEAD"
[ -e $O/$R.map.done ] && { echo "already mapped"; exit 0; }
[ -e $READS/$R/fetch.done ] || { echo "$R: reads not fetched"; exit 1; }
[ -e $S/ref/ref.1.bt2 ] || [ -e $S/ref/ref.1.bt2l ] || { echo "no bowtie2 index $S/ref/ref"; exit 1; }
f1=$READS/$R/${R}_1.fastq.gz; f2=$READS/$R/${R}_2.fastq.gz
lim=""; [ "$HEAD" -gt 0 ] && lim="reads=$HEAD"
TB=$((T > 8 ? 4 : 2)); TA=$((T - TB)); TS=$((T > 8 ? 4 : 2))
bait() {
  if [ -n "$BAIT" ]; then bbduk.sh -Xmx$BAIT_MEM threads=$TB in=stdin.fq interleaved=t ref=$BAIT k=23 outm=stdout.fq 2> $O/$R.bait.log; else cat; fi
}
[ -z "$BAIT" ] || [ -e "$BAIT" ] || { echo "no bait fasta $BAIT"; exit 1; }
bbduk.sh -Xmx4g threads=$TB in1=$f1 in2=$f2 out=stdout.fq interleaved=t $lim ref=$ADAPT ktrim=r k=23 mink=11 hdist=1 tpe tbo \
    qtrim=rl trimq=10 minlen=50 2> $O/$R.bbduk.log \
  | bait \
  | bowtie2 -p $TA -x $S/ref/ref --interleaved - -X 1000 --no-unal 2> $O/$R.bowtie2.log \
  | samtools sort -@ $TS -m 1500M -T $O/$R.tmp -o $O/$R.bam -
samtools index -@ $TS $O/$R.bam
samtools flagstat -@ $TS $O/$R.bam > $O/$R.flagstat
grep -E "^Input:|^Result:" $O/$R.bbduk.log || true
[ -z "$BAIT" ] || grep -E "^Input:|^Contaminants:" $O/$R.bait.log || true
tail -n 6 $O/$R.bowtie2.log
touch $O/$R.map.done
echo "done $(date)"
