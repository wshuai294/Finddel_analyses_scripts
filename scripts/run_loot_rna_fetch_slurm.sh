#!/bin/bash
#SBATCH -p standard
#SBATCH -c 4
#SBATCH --mem 8G
#SBATCH -J loot_rna_fetch
#SBATCH -t 2-00:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/loot_rna/fetch_%j.out
# Download ONE paired-end (meta)transcriptome run for the LOOT RNA transcription test (bench/loot_rna_quant.py):
# the _1 / _2 fastq of the run from ENA over https (URL and md5 asked from the ENA portal API at run time), md5
# checked, the read count of _1 compared with ENA's read_count. Same download loop as run_public_fetch_slurm.sh
# (a refused connection waits and resumes). Idempotent on <out dir>/<run>/fetch.done.
# Usage: sbatch scripts/run_loot_rna_fetch_slurm.sh <run accession> <out dir>     (also runs under plain bash)
set -uo pipefail
export PATH=/shared/software/bin:$PATH
R=${1:?run accession}; OUT=${2:?out dir}
W=$OUT/$R; mkdir -p $W
echo "start $(date) host $(hostname) run $R -> $W"
[ -e $W/fetch.done ] && { echo "already fetched"; exit 0; }
meta=$(curl -sS --retry 5 --retry-delay 20 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$R&result=read_run&fields=run_accession,fastq_ftp,fastq_md5,read_count,base_count&format=tsv" | awk -F'\t' -v r=$R '$1==r')
[ -n "$meta" ] || { echo "$R: no ENA record"; exit 1; }
urls=($(echo "$meta" | cut -f2 | tr ';' ' ')); md5s=($(echo "$meta" | cut -f3 | tr ';' ' '))
n=0
for i in "${!urls[@]}"; do
  u=${urls[$i]}; b=$(basename $u)
  case $b in *_1.fastq.gz|*_2.fastq.gz) ;; *) echo "$R: skip $b (not a mate file)"; continue ;; esac
  f=$W/$b; ok=0; bad=0; waits=0
  while [ $bad -lt 3 ]; do
    if ! aria2c -c -x 4 -s 4 --file-allocation=none --console-log-level=error --summary-interval=0 --max-tries=3 --retry-wait=20 \
         -d $W -o $b "https://$u" > $W/aria2.log 2>&1; then
      waits=$((waits + 1))
      echo "$R: download of $b interrupted ($(grep -o 'cause: [A-Za-z ]*' $W/aria2.log | sort | uniq -c | sort -k1,1nr | head -1 | xargs)), wait $waits"
      [ $waits -ge 150 ] && { echo "$R: gave up after $waits waits"; exit 1; }
      sleep 240; continue
    fi
    if [ "$(md5sum $f | cut -d' ' -f1)" = "${md5s[$i]}" ]; then ok=1; break; fi
    bad=$((bad + 1)); echo "$R: md5 mismatch $bad for $b, downloading again"; rm -f $f $f.aria2
  done
  rm -f $W/aria2.log
  [ $ok -eq 1 ] || { echo "$R: MD5 FAILED for $b"; exit 1; }
  echo "$R: $b $(du -h $f | cut -f1) md5 ok"; n=$((n + 1))
done
[ $n -eq 2 ] || { echo "$R: $n mate files, expected 2"; exit 1; }
want=$(echo "$meta" | cut -f4)
got=$(seqkit stats -T -j 4 $W/${R}_1.fastq.gz | awk -F'\t' 'NR==2{print $4}')
echo "read pairs $got (ENA $want)"
[ "$got" = "$want" ] || { echo "COUNT MISMATCH with ENA"; exit 1; }
touch $W/fetch.done
echo "done $(date)"
