#!/bin/bash
#SBATCH -p standard
#SBATCH -c 4
#SBATCH --mem 8G
#SBATCH -J findel_pubfetch
#SBATCH -t 2-00:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/public/fetch_%x_%j.out
# Download ONE public HiFi sample of bench/public_hifi/samples.tsv: the fastq of each of its runs from ENA over
# https (URL and md5 asked from the ENA portal API at run time), md5 checked, the runs of a merged sample
# concatenated (gzip members) into <sample>.hifi.fastq.gz, the name MODIFI's assembly.smk gives the raw reads.
# Read count and bases are compared with ENA's read_count / base_count. Idempotent on fetch.done.
# Usage: sbatch -J fetch_<sample> scripts/run_public_fetch_slurm.sh <sample>
set -uo pipefail
export PATH=/shared/software/bin:$PATH
CODE=${CODE:-/home/shuaiw/Finddel}
SAMPLES=$CODE/bench/public_hifi/samples.tsv
ROOT=${ROOT:-/groups/banfield/projects/multienv/findel/public}
S=${1:?sample name of bench/public_hifi/samples.tsv}
row=$(awk -F'\t' -v s=$S '$1==s' $SAMPLES); [ -n "$row" ] || { echo "no sample $S in $SAMPLES"; exit 1; }
ENV=$(echo "$row" | cut -f2); RUNS=$(echo "$row" | cut -f3 | tr ';' ' ')
W=$ROOT/$ENV/$S; mkdir -p $W/raw
echo "start $(date) host $(hostname) sample $S environment $ENV runs $RUNS -> $W"
[ -e $W/fetch.done ] && { echo "already fetched"; exit 0; }
want_reads=0; want_bases=0; files=""
for r in $RUNS; do
  meta=$(curl -sS --retry 5 --retry-delay 20 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$r&result=read_run&fields=run_accession,fastq_ftp,fastq_md5,read_count,base_count&format=tsv" | awk -F'\t' -v r=$r '$1==r')
  [ -n "$meta" ] || { echo "$r: no ENA record"; exit 1; }
  urls=$(echo "$meta" | cut -f2); md5s=$(echo "$meta" | cut -f3)
  nf=$(echo "$urls" | tr ';' '\n' | grep -c .)
  [ "$nf" -eq 1 ] || { echo "$r: $nf fastq files at ENA ($urls), expected one single-end file"; exit 1; }
  f=$W/raw/$(basename $urls)
  # ENA refuses connections above ~100 per client ("Connection refused", seen 2026-11-11 with 11 jobs x 8
  # connections open): a refused or broken download WAITS and resumes (aria2c -c) instead of failing the chain;
  # only a complete file with a wrong md5 is downloaded again, three times at most.
  ok=0; bad=0; waits=0
  while [ $bad -lt 3 ]; do
    if ! aria2c -c -x 4 -s 4 --file-allocation=none --console-log-level=error --summary-interval=0 --max-tries=3 --retry-wait=20 \
         -d $W/raw -o $(basename $urls) "https://$urls" > $W/raw/aria2.log 2>&1; then
      waits=$((waits + 1))
      echo "$r: download interrupted ($(grep -o 'cause: [A-Za-z ]*' $W/raw/aria2.log | sort | uniq -c | sort -k1,1nr | head -1 | xargs)), wait $waits"
      [ $waits -ge 150 ] && { echo "$r: gave up after $waits waits"; exit 1; }
      sleep 240; continue
    fi
    if [ "$(md5sum $f | cut -d' ' -f1)" = "$md5s" ]; then ok=1; break; fi
    bad=$((bad + 1)); echo "$r: md5 mismatch $bad, downloading again"; rm -f $f $f.aria2
  done
  rm -f $W/raw/aria2.log
  [ $ok -eq 1 ] || { echo "$r: MD5 FAILED"; exit 1; }
  echo "$r: $(basename $f) $(du -h $f | cut -f1) md5 ok"
  want_reads=$((want_reads + $(echo "$meta" | cut -f4))); want_bases=$((want_bases + $(echo "$meta" | cut -f5)))
  files="$files $f"
done
if [ $(echo $files | wc -w) -eq 1 ]; then mv $files $W/$S.hifi.fastq.gz; else cat $files > $W/$S.hifi.fastq.gz && rm -f $files; fi
rmdir $W/raw 2>/dev/null
seqkit stats -T -j 4 $W/$S.hifi.fastq.gz > $W/$S.hifi.stats.tsv
got_reads=$(awk -F'\t' 'NR==2{print $4}' $W/$S.hifi.stats.tsv); got_bases=$(awk -F'\t' 'NR==2{print $5}' $W/$S.hifi.stats.tsv)
echo "reads $got_reads (ENA $want_reads) bases $got_bases (ENA $want_bases)"
[ "$got_reads" = "$want_reads" ] && [ "$got_bases" = "$want_bases" ] || { echo "COUNT MISMATCH with ENA"; exit 1; }
touch $W/fetch.done
echo "done $(date)"
