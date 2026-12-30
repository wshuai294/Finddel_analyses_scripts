#!/bin/bash
#SBATCH -c 16
#SBATCH --mem 96G
#SBATCH -t 1-00:00:00
#SBATCH -J af3_r2
#SBATCH -o /groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09/lsr_cofold_r2/logs/%x_%j.out
# Round 2 of the AlphaFold3 co-folding of the LOOT RNA with the CPR LSRs (bench/cpr_lsr_cofold_r2.py):
# known recombinase - DNA controls first (ctrl), the LOOT complexes (loot) only after the controls pass.
#
#   python bench/cpr_lsr_cofold_r2.py prep <work dir>          (login node; sequences, LOOT alignments, inputs_data/)
#   sbatch -p gpu --qos gpu_h200_4 --gres=gpu:1 -J af3_r2_ctrl <code>/run_cpr_lsr_cofold_r2_slurm.sh ctrl
#   sbatch -p gpu --qos gpu_h200_4 --gres=gpu:1 -J af3_r2_loot <code>/run_cpr_lsr_cofold_r2_slurm.sh loot
#
# One GPU job per set: the MSA / template search of the proteins still missing in data/ (the CPU lanes were full on
# 2026-11-13, so it runs here, the three proteins side by side), then the complexes, inference and the scores.
# Submit the frozen copy in <work dir>/code, never the live tree.
set -euo pipefail
SET=$1
W=${2:-/groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09/lsr_cofold_r2}
CODE=$W/code
SIF=/shared/software/alphafold3/3.0.4/container/alphafold3.sif
DB=/groups/shared/db/alphafold3
N=${SLURM_CPUS_ON_NODE:-4}
export APPTAINER_BINDPATH=/shared,/groups
echo "start $(date) $(hostname) set=$SET cpus=$N"
nvidia-smi -L

mkdir -p $W/data $W/fold_$SET $W/jax_cache
PIDS=()
for J in $W/inputs_data/*.json; do
    NAME=$(basename $J .json)
    ls $W/data/$NAME/*_data.json >/dev/null 2>&1 && continue
    echo "data pipeline $NAME"
    /usr/local/bin/singularity exec --pwd /app/alphafold $SIF python run_alphafold.py \
        --json_path $J --output_dir $W/data --db_dir $DB --norun_inference \
        --jackhmmer_n_cpu 4 --nhmmer_n_cpu 4 > $W/logs/data_$NAME.log 2>&1 &
    PIDS+=($!)
done
for P in "${PIDS[@]}"; do wait $P; done
echo "data pipeline done $(date)"

/home/shuaiw/miniconda3/envs/finddel/bin/python $CODE/cpr_lsr_cofold_r2.py $SET $W
/usr/local/bin/singularity exec --nv --pwd /app/alphafold $SIF python run_alphafold.py \
    --input_dir $W/inputs_$SET --output_dir $W/fold_$SET --model_dir $DB/weights --db_dir $DB \
    --norun_data_pipeline --jax_compilation_cache_dir $W/jax_cache
/home/shuaiw/miniconda3/envs/sv_bench/bin/python $CODE/cpr_lsr_cofold_r2.py score $W $SET
echo "done $(date)"
