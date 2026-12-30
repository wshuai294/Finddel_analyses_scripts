#!/bin/bash
#SBATCH -p standard
#SBATCH -c 1
#SBATCH -J findel_r2summ
#SBATCH -t 4:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/run2_summ_%j.out
# Summary tables of the run2 batch (walks ~6.5k contig directories, so SLURM). Usage: sbatch scripts/run_summarize_run2_slurm.sh [root]
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
cd /home/shuaiw/Finddel
python bench/summarize_run2.py ${1:-/groups/banfield/projects/multienv/findel/results/run2}
