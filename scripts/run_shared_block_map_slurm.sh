#!/bin/bash
#SBATCH -p standard
#SBATCH -J shared_block_map
#SBATCH -t 24:00:00
#SBATCH -c 24
#SBATCH --mem 48G
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/shared_block_map_%A_%a.out
# Map ALL reads of one sample to several small references, one BAM per reference (read check of shared blocks,
# bench/shared_block_read_check.py). The reads file is decompressed ONCE and copied to one minimap2 per reference through
# FIFOs: the step is bound by the decompression of the fastq.gz, not by the alignment. Each reference is mapped on its own
# (non-competitive, as `finddel map`: map-hifi, --secondary=no), but without the 0.98 identity filter and the depth cap of
# `finddel map`, so that reads of another organism that carry the shared block stay in the BAM.
# One array task = one line of the task list: <sample> <reads.fq.gz> <ref1,ref2,...>; output
# <out>/bam/<sample>__on__<ref>.bam (+ .bai); a reference whose BAM exists is skipped.
# usage: sbatch --qos standard_expand --array=1-N%10 scripts/run_shared_block_map_slurm.sh <out dir> <task list>
#        (<out dir>/ref/<ref>.fa must exist)
set -euo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
O=$1; TASKS=$2
read -r S READS REFS < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$TASKS")
mkdir -p "$O/bam"
todo=()
for R in ${REFS//,/ }; do
  [ -s "$O/ref/$R.fa" ] || { echo "missing reference $O/ref/$R.fa"; exit 1; }
  [ -s "$O/bam/${S}__on__${R}.bam.bai" ] || todo+=("$R")
done
echo "$(date) $S on $(hostname): ${#todo[@]} references to map: ${todo[*]:-none}"
[ ${#todo[@]} -eq 0 ] && exit 0
T=$(( SLURM_CPUS_ON_NODE / ${#todo[@]} )); [ "$T" -lt 2 ] && T=2
D=$(mktemp -d -p "${TMPDIR:-/tmp}" sbmap.XXXXXX); trap 'rm -rf "$D"' EXIT
pids=(); fifos=()
for R in "${todo[@]}"; do
  mkfifo "$D/$R.fq"; fifos+=("$D/$R.fq")
  out=$O/bam/${S}__on__${R}.bam
  ( minimap2 -ax map-hifi -t "$T" -Y --MD --secondary=no "$O/ref/$R.fa" "$D/$R.fq" 2> "$O/bam/${S}__on__${R}.minimap2.log" \
      | samtools view -u -F 4 - | samtools sort -@ 1 -m 1G -T "$D/$R.sort" -o "$out.part.bam" - \
      && samtools index "$out.part.bam" && mv "$out.part.bam" "$out" && mv "$out.part.bam.bai" "$out.bai" ) &
  pids+=($!)
done
pigz -dc -p 4 "$READS" | tee -p "${fifos[@]}" > /dev/null
rc=0
for p in "${pids[@]}"; do wait "$p" || rc=1; done
for R in "${todo[@]}"; do
  [ -s "$O/bam/${S}__on__${R}.bam.bai" ] && echo "done $S on $R: $(samtools view -c "$O/bam/${S}__on__${R}.bam") alignments" || { echo "FAILED $S on $R"; rc=1; }
done
echo "$(date) $S finished, rc $rc"
exit $rc
