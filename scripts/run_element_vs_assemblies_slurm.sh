#!/bin/bash
#SBATCH -c 4
#SBATCH --mem 16G
#SBATCH -J el_vs_asm
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/el_vs_asm_%A_%a.out
# Map every contig of one assembly (line $SLURM_ARRAY_TASK_ID of <assemblies.txt>) onto a small set of element
# sequences: minimap2 asm20, the elements are the (tiny) reference, so 100+ GB of assemblies stream through fast.
# Usage: sbatch --array=1-N%20 scripts/run_element_vs_assemblies_slurm.sh <elements.fa> <assemblies.txt> <out dir>
set -euo pipefail
export PATH=/home/shuaiw/miniconda3/envs/finddel/bin:$PATH
EL=$1; LIST=$2; OUT=$3
ASM=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
minimap2 -c -x asm20 -N 50 -t "$SLURM_CPUS_ON_NODE" "$EL" "$ASM" > "$OUT/$SLURM_ARRAY_TASK_ID.paf.tmp"
mv "$OUT/$SLURM_ARRAY_TASK_ID.paf.tmp" "$OUT/$SLURM_ARRAY_TASK_ID.paf"
echo "done $ASM"
