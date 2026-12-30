#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 24G
#SBATCH -J defensefinder
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/defensefinder_%A_%a.out
# DefenseFinder 3.0.0 (models 3.1.0, CasFinder 3.1.0, with AntiDefenseFinder) on every whole genome of a
# complete-InDel release, and on the context proteins of the inserted sequences (bench/defensefinder_genomes.py).
# One array task = one chunk of genomes (genes by pyrodigal, then `defense-finder run`); the task after the last
# chunk runs the context proteins.
# Usage:
#   OUT=/groups/banfield/projects/multienv/findel/defensefinder/<date>
#   mkdir -p $OUT/code && cp bench/defensefinder_genomes.py $OUT/code/        (a FROZEN copy: the job reads only it)
#   /groups/banfield/projects/multienv/findel/envs/defensefinder/bin/python $OUT/code/defensefinder_genomes.py --out $OUT plan -n 20
#   sbatch --qos standard_expand --array 0-20%20 scripts/run_defensefinder_genomes_slurm.sh $OUT 20
set -euo pipefail
OUT=$1
N=$2                                  # the number of genome chunks; array index N = the context proteins
T=${SLURM_CPUS_ON_NODE:-12}
I=$SLURM_ARRAY_TASK_ID
PY=/groups/banfield/projects/multienv/findel/envs/defensefinder/bin/python
echo "start $(date) host $(hostname) cpus $T task $I out $OUT"
if [ "$I" -lt "$N" ]; then
    $PY $OUT/code/defensefinder_genomes.py --out $OUT --threads $T chunk -i $I
else
    $PY $OUT/code/defensefinder_genomes.py --out $OUT --threads $T context
fi
echo "done $(date)"
