#!/bin/bash
#SBATCH -J ps_gnm
#SBATCH -c 12
#SBATCH --mem 64G
#SBATCH -p standard
# geNomad on the target contigs of one sample (bench/crispr_spacer_linkage_fig_data.py --write-targets wrote them).
# Usage: sbatch -o LOG scripts/run_crispr_target_genomad_slurm.sh DIR/<sample>/target_contigs.fa DIR/<sample>/genomad
# On biotite `genomad` is a singularity wrapper that runs with the host PATH: the two variables put its own mmseqs2
# first (the same call as finddel/annotate.py genomad_command).
set -euo pipefail
export PATH=/shared/software/bin:$PATH
T=${SLURM_CPUS_ON_NODE:-1}
echo "host $(hostname) threads $T start $(date)"
SINGULARITYENV_PREPEND_PATH=/opt/conda/bin APPTAINERENV_PREPEND_PATH=/opt/conda/bin \
    genomad end-to-end --cleanup --threads "$T" "$1" "$2" /shared/db/genomad/latest/db
touch "$2/done"
echo "end $(date)"
