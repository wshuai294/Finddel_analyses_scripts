#!/bin/bash
#SBATCH -p standard
#SBATCH -c 4
#SBATCH --mem 8G
#SBATCH -J ont_fetch
#SBATCH -t 2-00:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/ont_fetch/fetch_%A_%a.out
# Download the Nanopore runs of ONE public isolate from ENA over https (URL and md5 asked from the ENA portal API
# at run time; the request holds the run accession only), md5 checked, one file per run:
#   <ROOT>/<isolate>/raw/<run>.fastq.gz  + <run>.stats.tsv (seqkit stats -a)
# The runs of an isolate are NOT merged here: a sample with several runs may mix chemistries, so each run is first
# measured against the isolate's assembly (scripts/run_ont_reads_qc_slurm.sh) and only the accepted runs go into
# <isolate>.ont.qc.fq.gz. Read count and bases are compared with ENA's. Idempotent on raw/fetch.done.
# Usage: sbatch --array=1-N%10 scripts/run_ont_fetch_slurm.sh <list.tsv>     (list: isolate <TAB> run[;run...])
#        bash scripts/run_ont_fetch_slurm.sh <list.tsv> <line number>        (one isolate, in the terminal)
# ENA refuses a client above ~100 open connections: keep the array at %10 (4 connections each).
set -uo pipefail
export PATH=/shared/software/bin:$PATH
ROOT=${ROOT:-/groups/banfield/projects/multienv/findel/ont_isolates/iso}
LIST=${1:?list.tsv: isolate <TAB> runs}
I=${2:-${SLURM_ARRAY_TASK_ID:?line number of the list}}
row=$(sed -n "${I}p" "$LIST"); [ -n "$row" ] || { echo "no line $I in $LIST"; exit 1; }
S=$(echo "$row" | cut -f1); RUNS=$(echo "$row" | cut -f2 | tr ';' ' ')
W=$ROOT/$S/raw; mkdir -p $W
echo "start $(date) host $(hostname) isolate $S runs $RUNS -> $W"
[ -e $W/fetch.done ] && { echo "already fetched"; exit 0; }
for r in $RUNS; do
  meta=$(curl -sS -A curl --retry 5 --retry-delay 20 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$r&result=read_run&fields=run_accession,fastq_ftp,fastq_md5,read_count,base_count&format=tsv" | awk -F'\t' -v r=$r '$1==r')
  [ -n "$meta" ] || { echo "$r: no ENA record"; exit 1; }
  urls=$(echo "$meta" | cut -f2); md5s=$(echo "$meta" | cut -f3)
  nf=$(echo "$urls" | tr ';' '\n' | grep -c .)
  [ "$nf" -eq 1 ] || { echo "$r: $nf fastq files at ENA ($urls), expected one single-end file"; exit 1; }
  f=$W/$r.fastq.gz
  # A refused or broken download WAITS and resumes (aria2c -c) instead of failing; only a complete file with a
  # wrong md5 is downloaded again, three times at most.
  ok=0; bad=0; waits=0
  while [ $bad -lt 3 ]; do
    if [ ! -s $f ] || [ -e $f.aria2 ]; then
      if ! aria2c -c -x 4 -s 4 --file-allocation=none --console-log-level=error --summary-interval=0 --max-tries=3 --retry-wait=20 \
           -d $W -o $r.fastq.gz "https://$urls" > $W/$r.aria2.log 2>&1; then
        waits=$((waits + 1))
        echo "$r: download interrupted ($(grep -o 'cause: [A-Za-z ]*' $W/$r.aria2.log | sort | uniq -c | sort -k1,1nr | head -1 | xargs)), wait $waits"
        [ $waits -ge 150 ] && { echo "$r: gave up after $waits waits"; exit 1; }
        sleep 240; continue
      fi
    fi
    if [ "$(md5sum $f | cut -d' ' -f1)" = "$md5s" ]; then ok=1; break; fi
    bad=$((bad + 1)); echo "$r: md5 mismatch $bad, downloading again"; rm -f $f $f.aria2
  done
  rm -f $W/$r.aria2.log
  [ $ok -eq 1 ] || { echo "$r: MD5 FAILED"; exit 1; }
  seqkit stats -a -T -j ${SLURM_CPUS_ON_NODE:-4} $f > $W/$r.stats.tsv
  got_reads=$(awk -F'\t' 'NR==2{print $4}' $W/$r.stats.tsv); got_bases=$(awk -F'\t' 'NR==2{print $5}' $W/$r.stats.tsv)
  echo "$r: $(du -h $f | cut -f1) md5 ok, reads $got_reads (ENA $(echo "$meta" | cut -f4)) bases $got_bases (ENA $(echo "$meta" | cut -f5))"
  [ "$got_reads" = "$(echo "$meta" | cut -f4)" ] && [ "$got_bases" = "$(echo "$meta" | cut -f5)" ] || { echo "$r: COUNT MISMATCH with ENA"; exit 1; }
done
touch $W/fetch.done
echo "done $(date)"
