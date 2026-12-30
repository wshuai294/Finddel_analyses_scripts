#!/bin/bash
#SBATCH -c 12
#SBATCH --mem 64G
#SBATCH -t 1-00:00:00
#SBATCH -J af3_lsr_bb
#SBATCH -o /groups/banfield/projects/multienv/findel/cpr_elements/2026-11-16/lsr_ser_backbone_cofold/logs/%x_%A_%a.out
# AlphaFold3 co-folding of the tRNA-Ser element backbone (LSR, small ORF, HTH): bench/lsr_ser_backbone_cofold.py
#
#   stage data (CPU, one array task per unique polymer): MSA / template search only
#     sbatch --array=1-8%6 scripts/run_lsr_ser_backbone_cofold_slurm.sh data
#   stage fold (GPU): builds the complexes from the data stage, runs inference, scores
#     sbatch -p gpu --qos gpu_h200_4 --gres=gpu:1 -c 4 --dependency=afterok:<data job> \
#            scripts/run_lsr_ser_backbone_cofold_slurm.sh fold
# Arguments are positional (never sbatch --export). Run from the frozen copy in <work dir>/code/.
set -euo pipefail
STAGE=$1
W=${2:-/groups/banfield/projects/multienv/findel/cpr_elements/2026-11-16/lsr_ser_backbone_cofold}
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
    /home/shuaiw/miniconda3/envs/finddel/bin/python $CODE/lsr_ser_backbone_cofold.py fold $W
    mkdir -p $W/fold $W/jax_cache
    /usr/local/bin/singularity exec --nv --pwd /app/alphafold $SIF python run_alphafold.py \
        --input_dir $W/inputs_fold --output_dir $W/fold --model_dir $DB/weights --db_dir $DB \
        --norun_data_pipeline --jax_compilation_cache_dir $W/jax_cache
    /home/shuaiw/miniconda3/envs/sv_bench/bin/python $CODE/lsr_ser_backbone_cofold.py score $W
else
    echo "unknown stage $STAGE"; exit 2
fi
echo "done $(date)"
