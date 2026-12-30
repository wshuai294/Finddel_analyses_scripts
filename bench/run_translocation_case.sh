#!/bin/bash
# One translocation case: simulate_translocation -> map -> Finddel (signals, big-events --bridge, extend, refine,
# vcf) -> sniffles2 x2 / cuteSV / SVIM. Scoring is grid-level (bench/run_translocation_grid.sh runs evaluate.py on
# the manifest). A copy of bench/run_tandem_case.sh (self-contained, no cluster paths).
# Usage: bench/run_translocation_case.sh <host.fa> <outdir> <af> <depth> [threads=4] [seed=1]
# Env: CONDA_SH, FINDDEL_ROOT (the code under test; a frozen snapshot for an A/B arm), READ_LENS, SIM_EXTRA
#      (extra simulate_translocation args, e.g. "--m72 2"), SVIM_EXTRA (default --skip_consensus: Apple Silicon),
#      SKIP_TOOLS=1 (Finddel only; the competitors do not depend on the Finddel arm).
# Resumable by stage: an existing sim.bam.bai skips simulate + map, an existing competitor VCF skips that caller.
set -euo pipefail
HOST=$1; OUT=$2; AF=$3; DEPTH=$4; T=${5:-4}; SEED=${6:-1}
CONDA=${CONDA_SH:-$HOME/miniforge3/etc/profile.d/conda.sh}
cd ${FINDDEL_ROOT:-$HOME/findel}
mkdir -p $OUT/tools/sniffles $OUT/tools/cutesv/work $OUT/tools/svim
source $CONDA && conda activate finddel
if [ ! -s $OUT/sim.bam.bai ]; then
  python bench/simulate_translocation.py --ref $HOST --out $OUT --af $AF --depth $DEPTH --seed $SEED ${SIM_EXTRA:-} \
    $([ -n "${READ_LENS:-}" ] && echo --read-lengths $READ_LENS) > $OUT/simulate.log
  minimap2 -ax map-hifi -t $T -Y --MD $OUT/ref.fa $OUT/reads.fq 2>/dev/null | samtools sort -@ 4 -o $OUT/sim.bam - && samtools index $OUT/sim.bam
fi
REF=$OUT/ref.fa
python -m finddel.cli signals $OUT/sim.bam --seq --ref $REF -o $OUT/sim.signals.tsv 2>/dev/null
python -m finddel.cli big-events --threads $T $OUT/sim.signals.tsv --bam $OUT/sim.bam --ref $REF --min-size 50 --min-clip 300 --bridge --bridge-fasta $OUT/sim.bridged_ins.fa --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool -o $OUT/sim.big1k.tsv 2>/dev/null
python -m finddel.cli extend $OUT/sim.big1k.tsv $OUT/sim.signals.tsv --seeds-fasta $OUT/sim.bridged_ins.fa --bam $OUT/sim.bam --ref $REF --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool --fasta $OUT/sim.extended_ins.fa -o $OUT/sim.extended.tsv 2> $OUT/extend.log || { echo "WARNING: finddel extend failed, see $OUT/extend.log"; cp $OUT/sim.big1k.tsv $OUT/sim.extended.tsv; }
python -m finddel.cli refine $OUT/sim.extended.tsv --bam $OUT/sim.bam --ref $REF --threads $T $([ -s $OUT/sim.bridged_ins.fa ] && echo --ins-fasta $OUT/sim.bridged_ins.fa) $([ -s $OUT/sim.extended_ins.fa ] && echo --ins-fasta $OUT/sim.extended_ins.fa) --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool -o $OUT/sim.final.tsv 2> $OUT/refine.log || cp $OUT/sim.extended.tsv $OUT/sim.final.tsv
python -m finddel.cli vcf $OUT/sim.final.tsv --ref $REF --bam $OUT/sim.bam --ins-fasta $OUT/sim.bridged_ins.fa --ins-fasta $OUT/sim.extended_ins.fa --sample sim --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool --threads $T -o $OUT/sim.finddel.vcf 2> $OUT/vcf.log || true
[ -n "${SKIP_TOOLS:-}" ] && { echo "== done $OUT (Finddel only)"; exit 0; }
conda activate sv_bench
[ -s $OUT/tools/sniffles/sniffles_default.vcf ] || sniffles --input $OUT/sim.bam --vcf $OUT/tools/sniffles/sniffles_default.vcf --reference $REF --minsupport 2 --minsvlen 50 --threads $T --allow-overwrite > $OUT/tools/sniffles/default.log 2>&1
[ -s $OUT/tools/sniffles/sniffles_besteffort.vcf ] || sniffles --input $OUT/sim.bam --vcf $OUT/tools/sniffles/sniffles_besteffort.vcf --reference $REF --minsupport 2 --minsvlen 50 --threads $T --mosaic --mosaic-include-germline --max-svlen-mosaic 1000000 --allow-overwrite > $OUT/tools/sniffles/besteffort.log 2>&1
[ -s $OUT/tools/cutesv/cutesv.vcf ] || { rm -rf $OUT/tools/cutesv/work/*; cuteSV $OUT/sim.bam $REF $OUT/tools/cutesv/cutesv.vcf $OUT/tools/cutesv/work --max_cluster_bias_INS 1000 --diff_ratio_merging_INS 0.9 --max_cluster_bias_DEL 1000 --diff_ratio_merging_DEL 0.5 --min_support 2 --min_size 50 --genotype --threads $T > $OUT/tools/cutesv/cutesv.log 2>&1; }
[ -s $OUT/tools/svim/variants.vcf ] || { rm -rf $OUT/tools/svim/*; svim alignment $OUT/tools/svim $OUT/sim.bam $REF --min_sv_size 50 --minimum_depth 2 --min_mapq 20 ${SVIM_EXTRA:---skip_consensus} > $OUT/tools/svim/svim.log 2>&1 || true; }
echo "== done $OUT af=$AF depth=$DEPTH seed=$SEED"
