#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 16G
#SBATCH -J corkscrew
#SBATCH -t 12:00:00
# Corkscrew genes x release indels (bench/share_corkscrew_indels.py + the unmodified detector of the colleague).
# CODE = a directory holding a frozen copy of share_corkscrew_indels.py. Arguments are positional only.
# Usage (30 gene-calling tasks, then the scan; WORK/logs must exist):
#   mkdir -p WORK/logs
#   sbatch --array=1-30%30 --qos standard_expand -o WORK/logs/genes_%a.log scripts/run_corkscrew_scan_slurm.sh genes CODE REL WORK 30
#   sbatch --dependency=afterok:<jobid> -c 24 --mem 32G --qos standard_expand -o WORK/logs/scan.log scripts/run_corkscrew_scan_slurm.sh scan CODE REL WORK SHARE 30
# Threads = $SLURM_CPUS_ON_NODE. SLURM manages the walltime.
set -euo pipefail
PY=/home/shuaiw/miniconda3/envs/finddel/bin/python
PY_SCAN=/home/shuaiw/miniconda3/envs/sv_bench/bin/python
SCAN=/groups/banfield/projects/multienv/corkscrew/sp-workbench/corkscrew/scripts/search/scan_proteins_corkscrew.py
T=${SLURM_CPUS_ON_NODE:-4}
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1

usage() { echo "usage: $0 genes CODE REL WORK N | scan CODE REL WORK SHARE N" >&2; exit 2; }
STAGE=${1:-}
CODE=${2:-}
case "$STAGE" in
    genes)
        [ $# -eq 5 ] || usage
        REL=$3 WORK=$4 N=$5
        echo "genes start $(date) host $(hostname) task $SLURM_ARRAY_TASK_ID/$N threads $T"
        $PY "$CODE/share_corkscrew_indels.py" proteins "$REL" "$WORK" --threads "$T" \
            --chunk "${SLURM_ARRAY_TASK_ID}/$N"
        echo "genes done $(date)"
        ;;
    scan)
        [ $# -eq 6 ] || usage
        REL=$3 WORK=$4 SHARE=$5 N=$6
        echo "merge $(date) host $(hostname) threads $T"
        $PY "$CODE/share_corkscrew_indels.py" merge "$WORK" "$N"
        echo "corkscrew scan $(date)"
        PATH=/shared/software/bin:$PATH $PY_SCAN $SCAN --proteins "$WORK/proteins_all.faa" \
            --outdir "$WORK/corkscrew_out" --threads "$T"
        echo "relate $(date)"
        $PY "$CODE/share_corkscrew_indels.py" relate "$REL" "$WORK" "$SHARE"
        echo "done $(date)"
        ;;
    *)
        usage
        ;;
esac
