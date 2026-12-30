#!/bin/bash
#SBATCH -J loot_alle
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 64G
#SBATCH --array=1-30%4
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/loot_rice/alleles_%A_%a.out
# Other alleles of the rice LOOT sites: the +-30 kb windows around every LOOT hit of the 30 RES assemblies
# (bench/loot_rice_dynamics.py contigs: contigs/work/windows.fna) aligned to one whole assembly per task, so that
# contigs of other samples that share a window's flanks (with or without the LOOT element) are found.
# usage: sbatch scripts/run_loot_res_alleles_slurm.sh <assemblies.txt> <windows.fna> <out dir>
# output: <out dir>/paf/<assembly folder name>.paf (minimap2 asm10, CIGAR, secondaries kept)
set -euo pipefail
LIST=$1
WIN=$2
OUT=$3
FA=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST" | cut -f1)
NAME=$(basename "$(dirname "$FA")")
mkdir -p "$OUT/paf"
echo "$(date) start $NAME on $(hostname), ${SLURM_CPUS_ON_NODE:-1} threads"
/home/shuaiw/miniconda3/envs/finddel/bin/minimap2 -x asm10 -c --secondary=yes -N 50 -p 0.5 \
    -t "${SLURM_CPUS_ON_NODE:-1}" "$FA" "$WIN" > "$OUT/paf/$NAME.paf.tmp"
mv "$OUT/paf/$NAME.paf.tmp" "$OUT/paf/$NAME.paf"
echo "$(date) done $NAME: $(wc -l < "$OUT/paf/$NAME.paf") alignments"
