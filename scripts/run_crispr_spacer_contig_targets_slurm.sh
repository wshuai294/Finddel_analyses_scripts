#!/bin/bash
#SBATCH -J ps_link
#SBATCH -c 12
#SBATCH --mem 32G
#SBATCH -p standard
# Spacers of one sample against its assembly, the real search and (MODE = both / shuffle) the shuffled-spacer chance
# control (bench/crispr_spacer_contig_targets.py). Usage:
#   sbatch -o LOG scripts/run_crispr_spacer_contig_targets_slurm.sh SAMPLE SPACERS ASSEMBLY GFA GTDB_DIR HOSTS_DIR OUT CODE MODE
#   OUT/SAMPLE = the real search, OUT/SAMPLE.shuffled = the control; CODE = a frozen copy of the script.
set -euo pipefail
SAMPLE=$1; SPACERS=$2; ASM=$3; GFA=$4; GTDB=$5; HOSTS=$6; OUT=$7; CODE=$8; MODE=${9:-both}
PY=/home/shuaiw/miniconda3/envs/finddel/bin/python
T=${SLURM_CPUS_ON_NODE:-1}
export PATH=/home/shuaiw/miniconda3/envs/finddel/bin:/shared/software/bin:$PATH
echo "host $(hostname) threads $T start $(date)"
run() { $PY "$CODE" --sample "$SAMPLE" --spacers "$SPACERS" --assembly "$ASM" --gfa "$GFA" --gtdb-dir "$GTDB" \
        --hosts-dir "$HOSTS" --threads "$T" "$@"; }
if [ "$MODE" != shuffle ]; then run --out "$OUT/$SAMPLE"; fi
if [ "$MODE" != real ]; then run --out "$OUT/$SAMPLE.shuffled" --shuffle-seed 1; fi
echo "end $(date)"
