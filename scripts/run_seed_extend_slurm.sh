#!/bin/bash
#SBATCH -J seed_extend
#SBATCH -c 24
#SBATCH --qos standard_expand
#SBATCH --mem 200G
#SBATCH -p standard
# finddel seed-extend / finddel crispr for one sample (finddel/seedwalk.py, finddel/crispr.py).
# Usage: sbatch -o LOG scripts/run_seed_extend_slurm.sh CODE SUBCOMMAND [options of the subcommand]
#   CODE = a frozen copy of the repository (git archive <commit> | tar -x -C CODE), never the live tree: an edit
#   while a job runs kills it. SUBCOMMAND = seed-extend | crispr. --threads is set from the allocation.
# Memory: the whole-pool index is about twice the pool FASTA (hotspring_1: 20 GB of reads, 48 GB to build).
set -euo pipefail
CODE=$1; shift
SUB=$1; shift
T=${SLURM_CPUS_ON_NODE:-1}
export PATH=/home/shuaiw/miniconda3/envs/finddel/bin:/shared/software/bin:$PATH
export PYTHONPATH="$CODE"
cd "$CODE"   # `python -m` imports from the working directory first: a job submitted from a checkout ran THAT tree
echo "host $(hostname) threads $T code $CODE start $(date)"
python -m finddel.cli "$SUB" --threads "$T" "$@"
echo "end $(date)"
