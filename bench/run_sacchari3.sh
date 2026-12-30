#!/bin/bash
# Sacchari-3 (RHZ contig ctg000583c, results/geneious_example/remap.bam) real-data benchmark: the complete Finddel
# pipeline at analysis identity 0.995 and 0.98, min support 1 (four curated sites are single-read), then the 19
# curated sequences (sacchari-3-indels.fasta) are compared with what Finddel REPORTS (bench/compare_manual_seqs.py).
# shuai (2026-09-17): run this after every major change, next to the simulations. Never overwrites the pinned files
# remap.finddel*.vcf; results go to results/geneious_example/bench_<tag>/.
# Usage: bench/run_sacchari3.sh <tag> [threads=8]
#   SACCHARI_OUT=<dir>: write there instead of results/geneious_example/bench_<tag>/; SACCHARI_POOL=<dir>: the read
#   pool (default the pinned results/geneious_example/pool, as bench/run_ladder.sh).
#   Cross-sample recruitment (finddel extend part C, default unset): POOL_SOURCES=<tsv sample<TAB>fastq> (live
#   screening), FOREIGN_HITS=<dir of <sample>.fa> (a batch screen), SAMPLE=<this sample's name>, XS_ITERATIONS=<passes>.
#   Only extend sees them; the vcf stage's circle test keeps the own pool.
set -uo pipefail
TAG=$1; T=${2:-8}
G=/groups/banfield/projects/multienv/findel/results/geneious_example
MANUAL=${MANUAL:-/home/shuaiw/methylation/findel/examples/sacchari-3-indels.fasta}
OUT=${SACCHARI_OUT:-$G/bench_$TAG}; mkdir -p $OUT
P=${SACCHARI_POOL:-$G/pool}
XS=""
if [ -n "${POOL_SOURCES:-}${FOREIGN_HITS:-}" ]; then
  XS="${POOL_SOURCES:+--pool-sources $POOL_SOURCES} ${FOREIGN_HITS:+--foreign-hits $FOREIGN_HITS} ${SAMPLE:+--sample $SAMPLE} ${XS_ITERATIONS:+--cross-sample-iterations $XS_ITERATIONS}"
fi
source "${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}" && conda activate finddel
cd ${FINDDEL_ROOT:-/home/shuaiw/Finddel}
for MI in 0.995 0.98; do
  N=$OUT/rhz.id$MI
  # POOL_LOW_MEM=1: bounded-memory pool (finddel --low-mem); cluster default: unset
  LOWMEM=${POOL_LOW_MEM:+"--low-mem --workdir $N.lowmem.pool"}
  python -m finddel.cli signals $G/remap.bam --seq --ref $G/ref.fa --min-identity $MI -o $N.signals.tsv 2> $N.signals.log
  python -m finddel.cli big-events --threads $T $N.signals.tsv --bam $G/remap.bam --ref $G/ref.fa --min-size 50 --min-support 1 --min-clip 300 --bridge --bridge-fasta $N.ins.fa --reuse-pool $P ${LOWMEM:-} -o $N.big1k.tsv 2> $N.big.log
  python -m finddel.cli extend $N.big1k.tsv $N.signals.tsv --seeds-fasta $N.ins.fa --bam $G/remap.bam --ref $G/ref.fa --reuse-pool $P ${LOWMEM:-} ${XS:-} --min-support 1 --threads $T --fasta $N.extended.fa -o $N.extended.tsv 2> $N.extend.log
  python -m finddel.cli refine $N.extended.tsv --bam $G/remap.bam --ref $G/ref.fa --min-identity $MI --min-support 1 --threads $T $([ -s $N.ins.fa ] && echo --ins-fasta $N.ins.fa) $([ -s $N.extended.fa ] && echo --ins-fasta $N.extended.fa) --reuse-pool $P ${LOWMEM:-} -o $N.refined.tsv 2> $N.refine.log
  python -m finddel.cli vcf $N.refined.tsv --ref $G/ref.fa --bam $G/remap.bam --ins-fasta $N.ins.fa --ins-fasta $N.extended.fa --sample Sacchari-3 --min-support 1 --reuse-pool $P ${LOWMEM:-} --threads $T -o $N.finddel.vcf 2> $N.vcf.log
  cat $N.ins.fa $N.extended.fa > $N.all_ins.fa 2>/dev/null
  python bench/compare_manual_seqs.py $MANUAL $G/ref.fa $N.finddel.vcf $N.all_ins.fa -o $N.manual_vs_finddel.tsv > /dev/null
  python - "$N" "$MI" <<'PY'
import sys, re
n, mi = sys.argv[1], sys.argv[2]
rows = [l.rstrip("\n").split("\t") for l in open(n + ".manual_vs_finddel.tsv")][1:]
full = [r for r in rows if int(r[3]) >= 0.99 * int(r[1])]
sites = lambda rs: {re.search(r"(\d{3})\s*kb", r[0].replace("-", " ")).group(1) if re.search(r"(\d{3})\s*kb", r[0].replace("-", " ")) else r[0] for r in rs}
vcf = [l for l in open(n + ".finddel.vcf") if not l.startswith("#")]
types = {}
for l in vcf:
    t = re.search(r"SVTYPE=(\w+)", l).group(1); types[t] = types.get(t, 0) + 1
print(f"Sacchari-3 identity {mi}: {len(full)}/{len(rows)} curated sequences reported verbatim (>= 99 % of their length), "
      f"{len(sites(full))}/{len(sites(rows))} sites; VCF {len(vcf)} records {dict(sorted(types.items()))}")
for r in rows:
    if int(r[3]) < 0.99 * int(r[1]):
        print(f"    missing: {r[0]} ({r[1]} bp) best {r[3]} bp in {r[2][:70]}")
PY
done
