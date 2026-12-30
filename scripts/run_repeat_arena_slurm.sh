#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH -J arena
#SBATCH -t 24:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/arena_%A_%a.out
#
# The repeat-insertion arena: 8 payload architectures x AF {0.15, 0.4, 1.0} x relatives {0, 12} x 3 seeds
# = 18 cases, 144 site comparisons, three arms each (pipeline / greedy+backtracking / recruit+assemble).
#
# Submit:  sbatch --array=1-18%6 --qos unlimit-submit-20-run scripts/run_repeat_arena_slurm.sh <outroot>
# Then:    python bench/summarize_arena.py --root <outroot> --out-prefix <outroot>/arena
#
# The working tree is frozen once per job so an edit in another VS Code window cannot change the code halfway
# through the grid (the trap of 2026-09-18); every task of the array runs the same frozen copy.
set -uo pipefail
ROOT=${1:?usage: sbatch scripts/run_repeat_arena_slurm.sh <outroot>}
REF=${2:-/groups/banfield/projects/multienv/findel/results/geneious_example/ref.fa}
SRC=/home/shuaiw/Finddel
CODE=$ROOT/.code
T=${SLURM_CPUS_ON_NODE:-16}

mkdir -p $ROOT
if [ ! -d $CODE ]; then
  mkdir -p $CODE
  rsync -a --exclude .git --exclude figures --exclude data $SRC/ $CODE/ 2>/dev/null
  echo "frozen code in $CODE ($(cd $SRC && git rev-parse --short HEAD), $(cd $SRC && git status --short | wc -l) uncommitted file(s))"
fi
export FINDDEL_ROOT=$CODE

i=0
for SEED in 1 2 3; do
  for AF in 1.0 0.4 0.15; do
    for REL in 0 12; do
      i=$((i+1))
      [ "${SLURM_ARRAY_TASK_ID:-$i}" = "$i" ] || continue
      RELD=0; [ "$REL" = "12" ] && RELD=40
      OUT=$ROOT/af${AF}_rel${REL}_s${SEED}
      echo "== task $i: af=$AF relatives=$REL x ${RELD}x seed=$SEED -> $OUT ($T threads)"
      bash $CODE/bench/run_repeat_arena_case.sh $REF $OUT $AF 30 $REL $RELD $T $SEED B,C
      echo "== task $i done"
    done
  done
done
