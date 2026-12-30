#!/bin/bash
# The circle test (finddel/circle.py) on every run2 contig VCF (shuai 2026-09-25: "看看run2里的哪些是circular的"). The
# run2 pools were deleted with each sample, so `finddel circle --reads` keeps only the reads that map to the records'
# junction cores (one minimap2 pass over the sample's QC'd HiFi reads, the file hifiasm assembled) and tests every
# complete record from that candidate pool. The run2 VCFs are not touched: the annotated copies go to
# <outroot>/<sample>/vcf/<contig>.finddel.vcf (the input's own name when it is older). Local (shuai: no SLURM); samples PAR at a time, T threads each.
# Usage: bench/run_run2_circles.sh <outroot> [par=3] [threads=24] [samples...]; KEEP_POOL=1 keeps each sample's candidate
# pool (<outroot>/<sample>/pool) so a later circle rule can re-annotate with `finddel circle --reuse-pool`
set -uo pipefail
OUTROOT=${1:?outroot}; PAR=${2:-3}; T=${3:-24}; shift 3 2>/dev/null || shift $#
RUN2=/home/shuaiw/borg/paper/run2
RES=/groups/banfield/projects/multienv/findel/results/run2
cd ${FINDDEL_ROOT:-/home/shuaiw/Finddel}
source "${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}" && conda activate finddel
SAMPLES=${*:-$(awk -F'\t' 'NR > 1 && $5 != "" && $5 + 0 > 0 {print $1}' $RES/final_2026-09-24/summary_per_sample.tsv)}
mkdir -p $OUTROOT
JOBS=$OUTROOT/jobs.txt; : > $JOBS
for s in $SAMPLES; do
  [ -s $OUTROOT/$s/done ] && continue
  echo "mkdir -p $OUTROOT/$s && ${TIME_BIN:-/usr/bin/time} -f '$s wall %e s, RSS %M KB' python -m finddel.cli circle $(ls $RES/$s/phylum/*/*.finddel.vcf $RES/$s/phylum/*/*.findel.vcf 2>/dev/null | tr "\\n" " ") --ref $RUN2/$s/$s.hifiasm.p_ctg.rename.fa --reads $RUN2/$s/$s.hifi.qc.HR.fq.gz --threads $T --workdir $OUTROOT/$s/pool --out-dir $OUTROOT/$s/vcf > $OUTROOT/$s/circle.log 2>&1 && $([ "${KEEP_POOL:-0}" = 1 ] && echo true || echo rm -rf $OUTROOT/$s/pool) && date > $OUTROOT/$s/done" >> $JOBS
done
echo "start $(date): $(wc -l < $JOBS) samples, $PAR at a time, $T threads each, code $(pwd)"
xargs -d '\n' -n 1 -P $PAR bash -c < $JOBS
echo "done $(date): $(ls $OUTROOT/*/done 2>/dev/null | wc -l) samples finished"
