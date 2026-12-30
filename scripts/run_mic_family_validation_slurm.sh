#!/bin/bash
# Validate the Micrarchaeales integrase clade (bench/mic_family_validation.py).
#   sbatch scripts/run_mic_family_validation_slurm.sh <step>     step = reseed | denovo | bac | place | collate
# The bac step wants -c 24 --qos standard_expand (198 GB of bacterial proteins):
#   sbatch -c 24 --qos standard_expand --mem 24G scripts/run_mic_family_validation_slurm.sh bac
#SBATCH -J micfam
#SBATCH -c 12
#SBATCH --mem 48G
#SBATCH -p standard
#SBATCH -t 2-00:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/micfam_%j.out
#SBATCH -e /groups/banfield/projects/multienv/findel/logs/micfam_%j.out
set -euo pipefail
STEP="${1:?step required}"
PY=/home/shuaiw/miniconda3/envs/sv_bench/bin/python
REPO="${FINDDEL_REPO:-/home/shuaiw/Finddel}"
echo "host $(hostname) step $STEP threads ${SLURM_CPUS_ON_NODE:-1} start $(date)"
"$PY" "$REPO/bench/mic_family_validation.py" --step "$STEP" "${@:2}"
echo "done $(date)"
