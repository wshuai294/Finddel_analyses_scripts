#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 48G
#SBATCH -J cpr_habitat_sum
#SBATCH -t 12:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/cpr_habitat_sum_%j.out
# Habitat-wide CPR screen, summarize step (bench/cpr_habitat_screen.py): PAF -> big table, LSR, InDel status, families.
# Caches in <run dir>/work make a rerun incremental. No `timeout`: SLURM owns the walltime.
# Usage: sbatch scripts/run_cpr_habitat_screen_summarize_slurm.sh <run dir>
set -uo pipefail
RUN=${1:?run dir}
T=${SLURM_CPUS_ON_NODE:-12}
echo "start $(date) host $(hostname) cpus $T run $RUN"
/home/shuaiw/miniconda3/envs/finddel/bin/python /home/shuaiw/Finddel/bench/cpr_habitat_screen.py "$RUN" "$T" || { echo "ERROR: summarize failed"; exit 1; }
echo "done $(date)"
