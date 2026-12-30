#!/bin/bash
#SBATCH -c 12
#SBATCH --mem 64G
#SBATCH -t 1-00:00:00
#SBATCH -J af3_g00802
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/af3_g00802_%x_%A_%a.out
# AlphaFold3 monomer folds of g00802 segments (bench/g00802_af3_fold.py; inputs from `... inputs <work dir>`).
#   stage data (CPU, array, one task per segment JSON):
#     sbatch -c 24 --qos standard_expand --mem 64G --array=1-14%20 scripts/run_g00802_af3_slurm.sh data <work>
#   stage fold (GPU, all segments in one job):
#     sbatch -p gpu --qos gpu_h200_4 --gres=gpu:1 -c 4 --dependency=afterok:<data job> scripts/run_g00802_af3_slurm.sh fold <work>
set -euo pipefail
STAGE=$1
W=${2:-/groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-11-24_g00802_af3}
CODE=${3:-$W/code}
SIF=/shared/software/alphafold3/3.0.4/container/alphafold3.sif
DB=/groups/shared/db/alphafold3
N=${SLURM_CPUS_ON_NODE:-1}
export APPTAINER_BINDPATH=/shared,/groups
echo "start $(date) $(hostname) stage=$STAGE cpus=$N"

if [ "$STAGE" = data ]; then
    J=$(ls $W/inputs_data/*.json | sed -n "${SLURM_ARRAY_TASK_ID}p")
    echo "input $J"
    /usr/local/bin/singularity exec --pwd /app/alphafold $SIF python run_alphafold.py \
        --json_path $J --output_dir $W/data --db_dir $DB --norun_inference \
        --jackhmmer_n_cpu $N --nhmmer_n_cpu $N
elif [ "$STAGE" = fold ]; then
    nvidia-smi -L
    /home/shuaiw/miniconda3/envs/finddel/bin/python $CODE/g00802_af3_fold.py fold $W
    mkdir -p $W/fold $W/jax_cache
    /usr/local/bin/singularity exec --nv --pwd /app/alphafold $SIF python run_alphafold.py \
        --input_dir $W/inputs_fold --output_dir $W/fold --model_dir $DB/weights --db_dir $DB \
        --norun_data_pipeline --jax_compilation_cache_dir $W/jax_cache
    /home/shuaiw/miniconda3/envs/sv_bench/bin/python $CODE/g00802_af3_fold.py score $W
else
    echo "unknown stage $STAGE"; exit 2
fi
echo "done $(date)"
