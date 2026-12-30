#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem=48G
#SBATCH -J cpr_coabund
#SBATCH -t 12:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/cpr_coabund_%A_%a.out
# One madison sample per array task: all reads vs the species-level reference (bench/cpr_host_coabundance.py map).
# Usage: sbatch --array=1-14%14 scripts/run_cpr_host_coabundance_slurm.sh <sample_list.txt> <frozen code dir> [<map dir>]
#   a third argument = write into that folder and keep <sample>.cpr.bam (every CPR representative; cpr_lsr_timeseries).
#   sample = line $SLURM_ARRAY_TASK_ID of the list; the job runs <code dir>/cpr_host_coabundance.py (a frozen copy).
# The junctions and stats sub-commands are run afterwards by hand (they read map/*.targets.bam and map/*.depth.tsv).
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate sv_bench
export PATH=/home/shuaiw/miniconda3/envs/finddel/bin:$PATH
LIST=${1:?sample list}; CODE=${2:?frozen code dir}
S=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $LIST)
[ -n "$S" ] || { echo "no sample on line $SLURM_ARRAY_TASK_ID of $LIST"; exit 1; }
T=${SLURM_CPUS_ON_NODE:-1}
echo "sample $S start $(date) host $(hostname) threads $T code $CODE"
python $CODE/cpr_host_coabundance.py map --sample $S --threads $T ${3:+--map-dir $3 --keep-cpr}
echo "done $(date)"
