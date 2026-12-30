#!/bin/bash
#SBATCH -c 12
#SBATCH --mem 24G
#SBATCH -J circ_scan
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/circ_scan_%j.out
# Map ALL raw reads of one sample to the probe set of bench/element_circle_junction_scan.py (E3 / INT / EMPTY per
# element); only mapped reads are written. usage: sbatch scripts/run_circle_junction_scan_slurm.sh <probes.fa> <reads.fq.gz> <out.paf>
set -euo pipefail
PROBES=$1; READS=$2; OUT=$3
T=${SLURM_CPUS_ON_NODE:-1}
/home/shuaiw/miniconda3/envs/finddel/bin/minimap2 -c -x map-hifi -N 50 -p 0.3 -t "$T" "$PROBES" "$READS" > "$OUT.tmp"
mv "$OUT.tmp" "$OUT"
echo "done $(wc -l < "$OUT") alignments"
