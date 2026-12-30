#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 16G
#SBATCH -J findel_dsstats
#SBATCH -t 2-00:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/public/dataset_stats_%j.out
# Reads, bases and length statistics (seqkit stats -a) of every reads file of the batch dataset, for the dataset
# table (bench/dataset_table.py): the distinct real files behind the reads_fq column of batch/*/manifest.tsv.
# Output <OUT> = one seqkit row per file (appended file by file, so a rerun skips the files already counted).
# Usage: sbatch scripts/run_dataset_stats_slurm.sh [out.tsv]
set -uo pipefail
export PATH=/shared/software/bin:$PATH
B=/groups/banfield/projects/multienv/findel/batch
OUT=${1:-/groups/banfield/projects/multienv/findel/public/own_reads_stats.tsv}
T=${SLURM_CPUS_ON_NODE:-4}
mkdir -p $(dirname $OUT)
[ -s $OUT ] || printf "file\tformat\ttype\tnum_seqs\tsum_len\tmin_len\tavg_len\tmax_len\tQ1\tQ2\tQ3\tsum_gap\tN50\tN50_num\tQ20(%%)\tQ30(%%)\tAvgQual\tGC(%%)\tsum_n\n" > $OUT
# Own data only: the public samples' reads (files under $PUB) are counted by their own chain (<s>.hifi.stats.tsv,
# dehost.tsv) and dataset_table.py reads them there.
PUB=/groups/banfield/projects/multienv/findel/public
for m in $B/*/manifest.tsv; do awk -F'\t' 'NR>1{print $(NF-1)}' $m; done | sort -u | while read -r f; do readlink -f "$f"; done \
  | grep -v "^$PUB/" | sort -u > $OUT.files
# One seqkit per file, T files at a time. seqkit's -j is the number of FILES it reads in parallel, so the earlier
# one-file-per-call loop used 1 of its 12 CPUs and ran 97 files (4-13 h each for the RES samples) into the 2-day
# limit (job 76781, 2026-11-13). Each file writes its own row to <OUT>.parts/; finished rows are appended to <OUT>.
mkdir -p $OUT.parts
todo=$(while read -r f; do grep -q -F "$f"$'\t' $OUT || echo "$f"; done < $OUT.files)
echo "start $(date) files $(wc -l < $OUT.files), to count $(echo "$todo" | grep -c .)"
echo "$todo" | grep . | xargs -P $T -I{} bash -c '
  f="$1"; part="$2/$(echo "$f" | md5sum | cut -c1-16).tsv"
  [ -s "$f" ] || { echo "missing $f"; exit 0; }
  seqkit stats -a -T -j 1 "$f" | tail -n +2 > "$part.tmp" && mv "$part.tmp" "$part" && echo "$(date +%T) $f"
' _ {} $OUT.parts
for p in $OUT.parts/*.tsv; do [ -e "$p" ] || continue; f=$(cut -f1 "$p"); grep -q -F "$f"$'\t' $OUT || cat "$p" >> $OUT; done
echo "done $(date) rows $(($(wc -l < $OUT) - 1))"
