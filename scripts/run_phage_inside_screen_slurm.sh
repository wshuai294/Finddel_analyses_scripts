#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 48G
#SBATCH -J findel_phage_inside
#SBATCH -t 12:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/phage_inside_%A_%a.out
# Screen for mobile elements inside phage genomes (bench/satellite_screen/phage_inside_screen.py, shuai 2026-11-12).
# Two modes:
#   context   one array task per sample of <out>/context/tasks.tsv (written by `phage_inside_screen.py tasks`): the
#             sample's whole assembly mapped ONTO the sample's elements (minimap2 asm10, the elements are the index,
#             so the number of places an element occurs in is not capped by -N; -N 50 -p 0.5 covers elements that
#             overlap each other). Evidence group D, read by `phage_inside_screen.py call`.
#   evidence  the end repeats / tRNA / circle-junction reads of every complete element (stage `evidence`).
# Usage (the code is frozen per submission: CODE = a `git archive` copy, never the live tree):
#   N=$(($(wc -l < $OUT/context/tasks.tsv) - 1))
#   sbatch -c 24 --qos standard_expand --array=1-$N%12 --export=ALL,CODE=$CODE scripts/run_phage_inside_screen_slurm.sh context $OUT
#   sbatch -c 24 --qos standard_expand --export=ALL,CODE=$CODE scripts/run_phage_inside_screen_slurm.sh evidence $OUT [SRC]
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
export PATH=/shared/software/bin:$PATH
MODE=${1:?context | evidence}
OUT=${2:-/groups/banfield/projects/multienv/findel/satellites/2026-11-12_phage_inside}
SRC=${3:-/groups/banfield/projects/multienv/findel/satellites/2026-11-09/phage_all_sizes}
CODE=${CODE:-/home/shuaiw/Finddel}
T=${SLURM_CPUS_ON_NODE:-12}
echo "start $(date) host $(hostname) cpus $T mode $MODE out $OUT code $CODE"

if [ "$MODE" = context ]; then
  LINE=$(sed -n "$((${SLURM_ARRAY_TASK_ID:?array task} + 1))p" $OUT/context/tasks.tsv)
  SAMPLE=$(echo "$LINE" | cut -f1); ASM=$(echo "$LINE" | cut -f2); FA=$(echo "$LINE" | cut -f3); PAF=$(echo "$LINE" | cut -f4)
  echo "sample $SAMPLE assembly $ASM elements $(grep -c '>' $FA)"
  minimap2 -x asm10 -c -N 50 -p 0.5 -t $T $FA $ASM > $PAF.tmp 2> $PAF.log && mv $PAF.tmp $PAF
  echo "exit $? ; $(wc -l < $PAF) alignments"
elif [ "$MODE" = evidence ]; then
  FINDDEL_ROOT=$CODE python $CODE/bench/satellite_screen/phage_inside_screen.py evidence --src $SRC --out $OUT --threads $T
  echo "exit $?"
else
  echo "unknown mode $MODE"; exit 2
fi
echo "done $(date)"
