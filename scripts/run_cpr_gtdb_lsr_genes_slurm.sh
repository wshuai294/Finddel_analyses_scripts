#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 48G
#SBATCH -J cpr_gtdb_lsr
#SBATCH -t 24:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/cpr_gtdb_lsr_genes_%j.out
# LSR genes of the 6,435 GTDB r226 Patescibacteria species representatives (bench/cpr_gtdb_lsr_genes.py).
# Usage: sbatch -c 24 --qos standard_expand scripts/run_cpr_gtdb_lsr_genes_slurm.sh <repo snapshot> <out dir>
set -euo pipefail
REPO=$1; OUT=$2
echo "start $(date) host $(hostname) cpus ${SLURM_CPUS_ON_NODE:-1}"
/home/shuaiw/miniconda3/envs/finddel/bin/python $REPO/bench/cpr_gtdb_lsr_genes.py $OUT --threads ${SLURM_CPUS_ON_NODE:-1}
echo "done $(date)"
