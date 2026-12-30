#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH -J findel_simgrid
#SBATCH -t 6:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/simgrid_%j.out
# Simulation grid v1 on one node from a frozen copy of the committed code (see bench/run_sim_grid.sh).
# Usage: sbatch scripts/run_sim_grid_slurm.sh [outroot=/groups/.../sim/grid_v1] [only=all|main|long] [redo=no|finddel]
# redo=finddel re-runs only the Finddel stages and the evaluation on the existing simulations, BAMs and competitor
# VCFs (stage checks in bench/run_sim_case.sh), which is how a grid is re-scored after a Finddel code change.
set -uo pipefail
ROOT=${1:-/groups/banfield/projects/multienv/findel/sim/grid_v1}; ONLY=${2:-all}; REDO=${3:-no}; SHARED=${4:-no}
# SHARED=<ref.fa>:<repeats.tsv> reruns a grid whose BAMs were aligned to ONE reference (the per-seed references are
# the default since 2026-09-18; a rerun of an older grid against new references silently scores garbage).
SNAP=/groups/banfield/projects/multienv/findel/sim/.code/job_${SLURM_JOB_ID:-local}
# Freeze the WORKING TREE, not HEAD: `git archive HEAD` silently benchmarks the last commit, so a job submitted
# after a code change measured the OLD code (2026-09-18). Tracked files are taken with their working-tree content.
mkdir -p $SNAP && git -C /home/shuaiw/Finddel ls-files -z | tar -C /home/shuaiw/Finddel -cf - --null -T - | tar -x -C $SNAP
DIRTY=$(git -C /home/shuaiw/Finddel status --porcelain --untracked-files=no | wc -l)
echo "code: $(git -C /home/shuaiw/Finddel rev-parse --short HEAD)$([ $DIRTY -gt 0 ] && echo " + $DIRTY uncommitted file(s)") frozen in $SNAP"
export FINDDEL_ROOT=$SNAP
# PAR cases x T threads within the job's cores (12 by default since 2026-10-12: PAR 4 x 3 threads); env PAR overrides
C=${SLURM_CPUS_ON_NODE:-12}; PAR=${PAR:-$(( C / 14 ))}; [ $PAR -lt 4 ] && PAR=4
T=$(( C / PAR )); [ $T -lt 2 ] && T=2
bash $SNAP/bench/run_sim_grid.sh $ROOT $PAR $T $ONLY $REDO $SHARED
