#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 64G
#SBATCH -J ont_checkm2
#SBATCH -t 12:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/ont_checkm2_%j.out
# CheckM2 over every isolate assembly of the Nanopore isolate folder (bench/ont_isolates/prepare_public_isolates.py): ONE run
# over all <iso>/<iso>.asm.rename.fa, then a per-isolate <iso>/checkM2/quality_report.tsv (header + that isolate's row; the
# layout bench/select_isolate_pairs.py reads: Name, Completeness, Contamination, ...). Threads from $SLURM_CPUS_ON_NODE.
# SLURM owns the walltime (no wall-clock wrapper in here). Database: the CheckM2 1.0.1 diamond file used by the batch-2 runs.
# Usage (from the repo root): sbatch scripts/run_ont_checkm2_slurm.sh [<ont_isolates root>]
# Afterwards re-run bench/ont_isolates/prepare_public_isolates.py (it fills contamination / completeness in species_choice.tsv).
set -uo pipefail
ROOT=${1:-/groups/banfield/projects/multienv/findel/ont_isolates}
DB=${CHECKM2_DB:-/shared/db/checkm2/1.0.1/CheckM2_database/uniref100.KO.1.dmnd}
T=${SLURM_CPUS_ON_NODE:-12}
OUT=$ROOT/checkm2
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
export PATH=/shared/software/bin:$PATH
command -v checkm2 >/dev/null || { echo "checkm2 not on PATH"; exit 2; }
[ -s "$DB" ] || { echo "no CheckM2 database $DB"; exit 2; }
mkdir -p "$OUT/input"
n=0
for fa in "$ROOT"/iso/*/*.asm.rename.fa; do
  iso=$(basename "$fa" .asm.rename.fa)
  ln -sfn "$fa" "$OUT/input/$iso.fna"; n=$((n+1))
done
[ "$n" -gt 0 ] || { echo "no assemblies under $ROOT/iso"; exit 2; }
echo "== $(date '+%F %T') checkm2 on $n genomes, $T threads, db $DB"
checkm2 predict --input "$OUT/input" -x fna --output-directory "$OUT/run" --threads "$T" --database_path "$DB" --force
rc=$?
[ $rc -eq 0 ] && [ -s "$OUT/run/quality_report.tsv" ] || { echo "checkm2 failed rc=$rc"; exit 1; }
python - "$OUT/run/quality_report.tsv" "$ROOT/iso" <<'PY'
import sys, os
rep, iso_root = sys.argv[1:3]
lines = open(rep).read().splitlines()
head, rows = lines[0], lines[1:]
done = 0
for r in rows:
    name = r.split("\t")[0]
    d = os.path.join(iso_root, name, "checkM2")
    if not os.path.isdir(os.path.join(iso_root, name)):
        print("no isolate folder for", name); continue
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "quality_report.tsv"), "w").write(head + "\n" + r + "\n")
    done += 1
print(f"quality_report.tsv written for {done} of {len(rows)} genomes")
PY
echo "== $(date '+%F %T') done"
