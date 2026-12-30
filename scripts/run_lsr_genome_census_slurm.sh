#!/bin/bash
#SBATCH -p standard
#SBATCH -c 24
#SBATCH --qos standard_expand
#SBATCH --mem 48G
#SBATCH -J lsr_census
#SBATCH -t 12:00:00
#SBATCH --array=0-7
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/lsr_genome_census_%A_%a.out
# Genome-wide LSR census (bench/lsr_genome_census.py, `chunk` = one eighth of the 2,469 genomes of release
# complete_indels_2026-11-20 per array task). Runs the FROZEN code copy in <root>/code/ (made at submission).
# Usage: scripts/run_lsr_genome_census_slurm.sh submit [%N]   (copies the code, then sbatch; %N throttles the array)
#        after the array: merge, relate, stats, see the python docstring.
# Threads = $SLURM_CPUS_ON_NODE (one process per genome). SLURM manages the walltime.
set -euo pipefail
ROOT=/groups/banfield/projects/multienv/findel/lsr_genome_census/2026-11-21
REPO=/home/shuaiw/Finddel
if [ "${1:-}" = "submit" ]; then
    mkdir -p $ROOT/code/cpr_elements
    cp $REPO/bench/lsr_genome_census.py $REPO/bench/cpr_all_lsr_set.py $ROOT/code/
    cp $REPO/bench/cpr_elements/pattern_common.py $ROOT/code/cpr_elements/
    ARR="0-7${2:-}"
    sbatch --array=$ARR "$0" run
    exit 0
fi
export PATH=/home/shuaiw/miniconda3/envs/finddel/bin:$PATH
echo "start $(date) host $(hostname) task $SLURM_ARRAY_TASK_ID cpus ${SLURM_CPUS_ON_NODE:-1}"
/home/shuaiw/miniconda3/envs/finddel/bin/python $ROOT/code/lsr_genome_census.py chunk --root $ROOT \
    --task $SLURM_ARRAY_TASK_ID --ntasks 8
echo "done $(date)"
