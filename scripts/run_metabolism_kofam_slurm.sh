#!/bin/bash
#SBATCH -J kofam_indel
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 16G
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/kofam_indel_%A_%a.out
# One chunk of the KOfam search of bench/metabolism_indel_data.py (step 1) per array task.
# usage: sbatch --array=0-9%10 scripts/run_metabolism_kofam_slurm.sh <frozen script> <out dir> <first KO> <n tasks>
set -euo pipefail
/home/shuaiw/miniconda3/envs/finddel/bin/python "$1" "$2" "$SLURM_CPUS_ON_NODE" "$3" "$SLURM_ARRAY_TASK_ID" "$4"
