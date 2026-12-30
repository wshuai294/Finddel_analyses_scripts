#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 16G
#SBATCH -J dnd_screen
#SBATCH -t 12:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/dnd_screen_%j.out
# Which complete InDels of the release carry the phosphorothioation system DndABCDE and its restriction module
# DndFGH (bench/dnd_screen.py): MacSyFinder with the two Dnd definitions of the DefenseFinder models 2.0.2 on the
# in-element proteins of every record, plus hmmsearch --cut_ga of the eight profiles for the partial cases.
# Usage: sbatch scripts/run_dnd_screen_slurm.sh [work dir] [code dir]
#   work dir  default /groups/banfield/projects/multienv/findel/dnd_screen/2026-12-12
#   code dir  a FROZEN copy of bench/dnd_screen.py (default <work dir>/code); the repo copy is not read by the job
set -euo pipefail
W=${1:-/groups/banfield/projects/multienv/findel/dnd_screen/2026-12-12}
CODE=${2:-$W/code}
T=${SLURM_CPUS_ON_NODE:-12}
PY=/home/shuaiw/miniconda3/envs/sv_bench/bin/python
echo "start $(date) host $(hostname) cpus $T work $W"
$PY $CODE/dnd_screen.py --out $W --threads $T
echo "done $(date)"
