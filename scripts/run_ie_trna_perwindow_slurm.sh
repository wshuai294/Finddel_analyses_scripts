#!/bin/bash
#SBATCH -J ie_trna
#SBATCH -p standard
#SBATCH -c 2
#SBATCH --mem 6G
#SBATCH --array=0-9%10
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/ie_trna/%A_%a.out
# tRNAscan-SE on the empty-site windows of the release InDels, one window per input sequence (the form of the CPR
# pattern analysis, bench/cpr_elements/pattern_arch_sites.py). Chunks chunk_<i>.<B|A>.fna are written beside
# bench/release_ie_trna.py's work folder; -B for bacterial hosts, -A for archaeal hosts.
# usage: sbatch scripts/run_ie_trna_perwindow_slurm.sh <out dir>/work/perwin
set -euo pipefail
DIR=$1
export PATH=/home/shuaiw/miniconda3/envs/bakta_env/bin:$PATH
cd "$DIR"
f=$(ls chunk_${SLURM_ARRAY_TASK_ID}.*.fna)
mode=$(echo "$f" | cut -d. -f2)
rm -f "${f%.fna}.out" "${f%.fna}.ss"
echo "$(date) start $f mode -$mode on $(hostname)"
tRNAscan-SE -$mode -q --thread "${SLURM_CPUS_ON_NODE:-1}" -o "${f%.fna}.out" -f "${f%.fna}.ss" "$f"
echo "$(date) done $f: $(grep -c . "${f%.fna}.out") lines"
