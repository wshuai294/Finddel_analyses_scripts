#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 150G
#SBATCH -J gtdb_r232
#SBATCH -t 48:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/gtdb_r232_%A_%a.out
# GTDB-Tk 2.7.2 / r232 on one folder of single-genome FASTAs (<name>.fa, user_genome = <name>): the reclassification
# that puts every circular genome of the release on one GTDB release (bench/gtdb_r232_unify.py writes the folders
# release/ and candidates/ and compares the result). Same call as scripts/run_public_assemble_slurm.sh (rule GTDB).
# An array: task i takes every N-th FASTA of the sorted folder (its own folder of links, <out root>/chunk_i/in) and
# writes <out root>/chunk_i; a genome's classification does not depend on the other genomes of its job.
# Usage: sbatch --array=0-$((N-1)) scripts/run_gtdb_r232_unify_slurm.sh <genome dir> <out root> <N>
set -uo pipefail
SRC=${1:?folder of <name>.fa}; ROOT=${2:?output root}; N=${3:?number of chunks}
I=${SLURM_ARRAY_TASK_ID:?run as an array}
OUT=$ROOT/chunk_$I; IN=$OUT/in
mkdir -p "$IN"
ls "$SRC" | grep '\.fa$' | sort | awk -v n="$N" -v i="$I" '(NR - 1) % n == i' | while read -r f; do
  ln -sfn "$(readlink -f "$SRC/$f")" "$IN/$f"
done
T=${SLURM_CPUS_ON_NODE:-1}
export GTDBTK_DATA_PATH=/shared/db/gtdbtk/latest
export PATH=/shared/software/bin:$PATH
echo "start $(date) host $(hostname) cpus $T genomes $(ls "$IN"/*.fa | wc -l) db $(readlink -f $GTDBTK_DATA_PATH)"
gtdbtk classify_wf --genome_dir "$IN" --extension fa --out_dir "$OUT/gtdb" --cpus "$T" --pplacer_cpus 1
rc=$?
echo "gtdbtk exit $rc $(date)"
{ head -1 "$OUT"/gtdb/gtdbtk.bac120.summary.tsv 2>/dev/null || head -1 "$OUT"/gtdb/gtdbtk.ar53.summary.tsv 2>/dev/null
  for f in "$OUT"/gtdb/gtdbtk.bac120.summary.tsv "$OUT"/gtdb/gtdbtk.ar53.summary.tsv; do [ -s "$f" ] && tail -n +2 "$f"; done; } \
  > "$OUT"/gtdb/gtdbtk.all.summary.tsv
[ $rc -eq 0 ] && [ -s "$OUT"/gtdb/gtdbtk.all.summary.tsv ] || { echo "gtdbtk FAILED (exit $rc)"; exit 1; }
echo "classified $(tail -n +2 "$OUT"/gtdb/gtdbtk.all.summary.tsv | wc -l) genomes -> $OUT/gtdbtk.all.summary.tsv"
echo "done $(date)"
