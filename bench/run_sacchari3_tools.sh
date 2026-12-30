#!/bin/bash
# The other callers on the Sacchari-3 real-data benchmark (results/geneious_example/remap.bam, 1,241 primary reads,
# 9.6x): sniffles2 default, sniffles2 best-effort (--mosaic --mosaic-include-germline, both output windows open),
# cuteSV and SVIM, with the parameters of bench/run_sim_case.sh, at min support 1 (the setting Finddel uses on this
# benchmark, four curated sites are single-read) and at min support 2 (the simulation setting). SVIM has no support
# filter of its own: its VCF is written once and filtered on SUPPORT by bench/sacchari3_tools_compare.py.
# Usage: bench/run_sacchari3_tools.sh <tag> [threads=8]   -> results/geneious_example/tools_<tag>/ms{1,2}/
set -uo pipefail
TAG=$1; T=${2:-8}
G=/groups/banfield/projects/multienv/findel/results/geneious_example
BAM=$G/remap.bam; REF=$G/ref.fa
source "${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}" && conda activate sv_bench
for MS in 1 2; do
  OUT=$G/tools_$TAG/ms$MS; mkdir -p $OUT/sniffles $OUT/cutesv/work $OUT/svim
  sniffles --input $BAM --vcf $OUT/sniffles/sniffles_default.vcf --reference $REF --minsupport $MS --minsvlen 50 --threads $T --allow-overwrite > $OUT/sniffles/default.log 2>&1
  sniffles --input $BAM --vcf $OUT/sniffles/sniffles_besteffort.vcf --reference $REF --minsupport $MS --minsvlen 50 --threads $T --mosaic --mosaic-include-germline --max-svlen-mosaic 1000000 --allow-overwrite > $OUT/sniffles/besteffort.log 2>&1
  rm -rf $OUT/cutesv/work/*; cuteSV $BAM $REF $OUT/cutesv/cutesv.vcf $OUT/cutesv/work --max_cluster_bias_INS 1000 --diff_ratio_merging_INS 0.9 --max_cluster_bias_DEL 1000 --diff_ratio_merging_DEL 0.5 --min_support $MS --min_size 50 --genotype --threads $T > $OUT/cutesv/cutesv.log 2>&1
  rm -rf $OUT/svim/*; svim alignment $OUT/svim $BAM $REF --min_sv_size 50 --minimum_depth $MS --min_mapq 20 > $OUT/svim/svim.log 2>&1
  for v in sniffles/sniffles_default sniffles/sniffles_besteffort cutesv/cutesv svim/variants; do
    echo "ms$MS $v: $(grep -vc '^#' $OUT/$v.vcf) records"
  done
done
