#!/bin/bash
#SBATCH -c 12
#SBATCH --mem 64G
#SBATCH -t 1-00:00:00
#SBATCH -J af3_cpr_lsr
#SBATCH -o /groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09/lsr_cofold/logs/%x_%A_%a.out
# AlphaFold3 co-folding of two curated Saccharibacteria LSRs with their att DNA and the LOOT RNA
# (bench/cpr_lsr_cofold.py; inputs from `python bench/cpr_lsr_cofold.py data <work dir>`).
#
#   stage data  (CPU, one array task per unique polymer): MSA / template search only
#     sbatch --array=1-4 scripts/run_cpr_lsr_cofold_slurm.sh data
#   stage fold  (GPU): builds the complexes from the data stage and runs inference on all of them
#     sbatch -p gpu --qos gpu_h200_4 --gres=gpu:1 -c 4 --dependency=afterok:<data job> \
#            scripts/run_cpr_lsr_cofold_slurm.sh fold
#
# The site wrapper /shared/software/alphafold3/latest/bin/run_alphafold3 binds $HOME/af_input and $HOME/af_output;
# /home is a 100 GB SSD, so the container is called here with the work dir instead.
set -euo pipefail
STAGE=$1
W=${2:-/groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09/lsr_cofold}
CODE=${3:-$W/code}                       # frozen copy of bench/cpr_lsr_cofold.py made at submission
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
    /home/shuaiw/miniconda3/envs/finddel/bin/python $CODE/cpr_lsr_cofold.py fold $W
    mkdir -p $W/fold $W/jax_cache
    /usr/local/bin/singularity exec --nv --pwd /app/alphafold $SIF python run_alphafold.py \
        --input_dir $W/inputs_fold --output_dir $W/fold --model_dir $DB/weights --db_dir $DB \
        --norun_data_pipeline --jax_compilation_cache_dir $W/jax_cache
    /home/shuaiw/miniconda3/envs/sv_bench/bin/python $CODE/cpr_lsr_cofold.py score $W
else
    echo "unknown stage $STAGE"; exit 2
fi
echo "done $(date)"
