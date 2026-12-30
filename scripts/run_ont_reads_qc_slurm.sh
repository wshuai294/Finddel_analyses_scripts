#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 32G
#SBATCH -J ont_readsqc
#SBATCH -t 1-00:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/ont_reads_qc/qc_%A_%a.out
# Read QC of ONE isolate's ONT runs against its own assembly (bench/ont_isolates/reads_qc.py): per run minimap2 -ax lr:hq,
# raw/<run>.own.bam, raw/<run>.readstats.tsv.gz, <iso>/reads_qc.tsv; with `--accept RUN[,RUN]|all` also the QC fastq,
# <iso>.align.bam, <iso>.align.count.csv and reads_qc.done. Without --accept: measurement only. Idempotent.
# Usage: sbatch --array=1-N%10 scripts/run_ont_reads_qc_slurm.sh <list.tsv> [--accept all]   (list: isolate <TAB> run[;run...])
#        bash scripts/run_ont_reads_qc_slurm.sh <list.tsv> <line number> [--accept all]       (one isolate, in the terminal)
# Threads come from $SLURM_CPUS_ON_NODE (12 here; `sbatch -c N` overrides). The log folder must exist for sbatch:
# mkdir -p /groups/banfield/projects/multienv/findel/logs/ont_reads_qc
set -uo pipefail
export PATH=/home/shuaiw/miniconda3/envs/finddel/bin:/shared/software/bin:$PATH
ROOT=${ROOT:-/groups/banfield/projects/multienv/findel/ont_isolates/iso}
REPO=${FINDDEL_REPO:-${SLURM_SUBMIT_DIR:-$(pwd)}}
LIST=${1:?list.tsv: isolate <TAB> runs}; shift
if [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then I=$SLURM_ARRAY_TASK_ID; else I=${1:?line number of the list}; shift; fi
row=$(sed -n "${I}p" "$LIST"); [ -n "$row" ] || { echo "no line $I in $LIST"; exit 1; }
S=$(echo "$row" | cut -f1); RUNS=$(echo "$row" | cut -f2 | tr ';' ',')
THREADS=${SLURM_CPUS_ON_NODE:-12}
echo "start $(date) host $(hostname) isolate $S runs $RUNS threads $THREADS extra: $*"
[ -e $ROOT/$S/reads_qc.done ] && { echo "already done"; exit 0; }
/usr/bin/time -v python $REPO/bench/ont_isolates/reads_qc.py $S --runs $RUNS --threads $THREADS --root $ROOT "$@" || { echo "FAILED"; exit 1; }
echo "done $(date)"
