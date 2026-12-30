#!/bin/bash
#SBATCH -p memory
#SBATCH -c 12
#SBATCH -J findel_gtdb
#SBATCH -t 48:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/gtdb_%j.out
# Per-contig GTDB-Tk classification (same convention as run2: one contig = one "genome", user_genome = contig name).
# The per-contig FASTAs (contigs >= MINLEN, header cut at the first space) are built on the compute node into
# INPUT_DIR unless it already holds the expected number of files; then classify_wf runs on them.
# GTDB-Tk 2.7.2 (/shared/software/bin/gtdbtk, db r232) screens with skani and has no --skip_ani_screen flag
# (the 2026-09-16 run 1200079 died on that argument before doing anything).
# Usage: sbatch scripts/run_gtdbtk_slurm.sh <ref.fa (with .fai)> <input_dir> <out_dir> [minlen=100000]
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
REF=${1:?reference fasta}; IN=${2:?per-contig fasta dir}; OUT=${3:?gtdbtk output dir}; MINLEN=${4:-100000}
T=${SLURM_CPUS_ON_NODE:-32}
export GTDBTK_DATA_PATH=/shared/db/gtdbtk/latest
export PATH=/shared/software/bin:$PATH
mkdir -p "$IN" "$OUT"
WANT=$(awk -F'\t' -v m=$MINLEN '$2>=m' "$REF.fai" | wc -l)
HAVE=$(ls "$IN"/*.fa 2>/dev/null | wc -l)
echo "start $(date) host $(hostname) cpus $T ref $REF contigs >= $MINLEN bp: $WANT (input dir has $HAVE)"
if [ "$HAVE" -ne "$WANT" ]; then
  python - "$REF" "$IN" "$MINLEN" <<'PY'
import sys, os, pysam
ref, out, minlen = sys.argv[1], sys.argv[2], int(sys.argv[3])
fa = pysam.FastaFile(ref); n = 0
for name, length in zip(fa.references, fa.lengths):
    if length < minlen: continue
    seq = fa.fetch(name)
    with open(os.path.join(out, name + ".fa"), "w") as fh:
        fh.write(">" + name + "\n")
        for i in range(0, len(seq), 80): fh.write(seq[i:i+80] + "\n")
    n += 1
print("wrote", n, "per-contig fastas to", out)
PY
fi
echo "genomes $(ls $IN/*.fa | wc -l) db $GTDBTK_DATA_PATH"
gtdbtk classify_wf --genome_dir "$IN" --extension fa --out_dir "$OUT" --cpus $T --pplacer_cpus 1
rc=$?
echo "gtdbtk exit $rc $(date)"; ls "$OUT"
# one joined summary, like run2's gtdbtk.all.summary.tsv
{ head -1 "$OUT"/gtdbtk.bac120.summary.tsv 2>/dev/null || head -1 "$OUT"/gtdbtk.ar53.summary.tsv; \
  for f in "$OUT"/gtdbtk.bac120.summary.tsv "$OUT"/gtdbtk.ar53.summary.tsv; do [ -s "$f" ] && tail -n +2 "$f"; done; } > "$OUT"/gtdbtk.all.summary.tsv
echo "classified $(tail -n +2 $OUT/gtdbtk.all.summary.tsv | wc -l) contigs -> $OUT/gtdbtk.all.summary.tsv"
echo "done $(date)"
