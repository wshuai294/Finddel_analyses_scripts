#!/bin/bash
#SBATCH -p standard
#SBATCH -c 24
#SBATCH --mem 32G
#SBATCH -J findel_gapannot
#SBATCH -t 6:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/gapannot_%A_%a.out
#SBATCH --exclude=node-48-256g-2,node-48-256g-3,node-48-256g-8,node-48-256g-9,node-48-256g-12,node-48-256g-13,node-48-256g-14,node-48-256g-18
# One task of the annotation gap-fill (shuai 2026-11-13: "annotate the missing rows", so that the mobility class of
# every complete InDel >= 500 bp is known and the size distribution by class has no hole below a dataset's old scope).
# A task = one genome of tasks.tsv (written by scripts/gapfill_annot_submit.sh): it calls the UNCHANGED
# scripts/run_batch_annotate_slurm.sh of the frozen code with MINLEN=500, the dataset's old lower bound as the upper
# bound (10000 for CPR / DPANN, 1000 for the others) and ANNOT=annot_gap500, so the records of 500 bp up to the old
# scope are annotated into <run>/<dataset>/<genome_id>/annot_gap500/ and the existing annot/ is never touched.
# Usage: sbatch --array=1-N%15 --qos standard_expand <gap run>/.code/scripts/run_gapfill_annot_task.sh <gap run>/tasks.tsv
#        sbatch --array=1-16%8 --export=ALL,NPACK=16 ... (16 jobs, each a 16th of the genomes; see NPACK below)
#   Login node: SLURM_ARRAY_TASK_ID=<task> SLURM_CPUS_ON_NODE=4 bash <gap run>/.code/scripts/run_gapfill_annot_task.sh <tasks.tsv>
set -uo pipefail
TASKS=${1:?tasks.tsv}
GAP=$(cd "$(dirname "$TASKS")" && pwd)
# NPACK=<n>: the array has n tasks and array task k runs the genomes k, k+n, k+2n, ... of tasks.tsv one after the other
# (the QOS submit limit of 200 jobs per user cannot take one job per genome while other runs are queued; the stride
# spreads the datasets evenly over the packs). Without NPACK an array task is one genome.
K=${SLURM_ARRAY_TASK_ID:?task id}; NPACK=${NPACK:-0}
if [ "$NPACK" -gt 0 ]; then IDS=$(awk -F'\t' -v k=$K -v n=$NPACK 'NR>1 && ($1-1)%n==k-1{print $1}' "$TASKS"); else IDS=$K; fi
FAIL=0
for ID in $IDS; do
  ROW=$(awk -F'\t' -v t=$ID 'NR>1 && $1==t' "$TASKS")
  [ -n "$ROW" ] || { echo "no task $ID in $TASKS"; continue; }
  IFS=$'\t' read -r TASK DATASET ORUN MAXLEN MANIFEST MROW GID NREC <<< "$ROW"
  echo "gap-fill task $TASK: $DATASET $GID, $NREC release rows without a class, scope 500 <= size < $MAXLEN bp, run $ORUN"
  RUN=$ORUN SNAP=$GAP/.code MINLEN=500 ANNOT=annot_gap500 OFFSET=0 SLURM_ARRAY_TASK_ID=$MROW \
    bash $GAP/.code/scripts/run_batch_annotate_slurm.sh "$MANIFEST" "$MAXLEN" || { echo "task $TASK ($GID) FAILED"; FAIL=$((FAIL+1)); }
done
echo "pack $K: $(echo $IDS | wc -w) genomes, $FAIL failed"
[ $FAIL -eq 0 ]
