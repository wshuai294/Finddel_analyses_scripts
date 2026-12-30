#!/bin/bash
# One simulation case: simulate -> map -> Finddel (signals, big-events --bridge, extend, refine) -> sniffles/cuteSV/SVIM -> eval.
# Usage: bench/run_sim_case.sh <ref.fa> <outdir> <af> <depth> <threads> [events] [seed] [extend_args] [min_gap]
# Resumable by stage: an existing sim.bam skips simulate + map, an existing competitor VCF skips that caller; the
# Finddel stages always run (seconds, except extend), so a case can be re-scored with new Finddel code on the same BAM.
set -euo pipefail
REF=$1; OUT=$2; AF=$3; DEPTH=$4; T=${5:-8}
EVENTS=${6:-"INS:3000,INS:8000,INS:12000,INS:20000,INS:35000,DEL:5000,DEL:12000,DEL:25000"}
SEED=${7:-7}
EXTEND_ARGS=${8:-""}
MINGAP=${9:-60000}
CONDA=${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}
# READ_LENS overrides the read-length file (READ_LENS=none: the simulator's own distribution, median ~7.6 kb);
# SIM_EXTRA adds simulate.py options (e.g. --read-model empirical:<profile.json>); SVIM_EXTRA=--skip_consensus on Apple Silicon
LENS=${READ_LENS:-/groups/banfield/projects/multienv/findel/sim/single_strain_v1/real_read_lengths.txt}
LENARG=$([ "$LENS" = none ] && echo "" || echo "--read-lengths $LENS")
cd ${FINDDEL_ROOT:-/home/shuaiw/Finddel}
mkdir -p $OUT/tools/sniffles $OUT/tools/cutesv/work $OUT/tools/svim
source $CONDA && conda activate finddel
if [ ! -s $OUT/sim.bam.bai ]; then
  python bench/simulate.py --ref $REF --out $OUT --events "$EVENTS" --depth $DEPTH $LENARG --af $AF --seed $SEED --min-gap $MINGAP ${SIM_EXTRA:-} > $OUT/simulate.log
  minimap2 -ax map-hifi -t $T -Y --MD $REF $OUT/reads.fq 2>/dev/null | samtools sort -@ 4 -o $OUT/sim.bam - && samtools index $OUT/sim.bam
fi
python -m finddel.cli signals $OUT/sim.bam --seq --ref $REF -o $OUT/sim.signals.tsv 2>/dev/null
python -m finddel.cli big-events --threads $T $OUT/sim.signals.tsv --bam $OUT/sim.bam --ref $REF --min-size 50 --min-clip 300 --bridge --bridge-fasta $OUT/sim.bridged_ins.fa --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool -o $OUT/sim.big1k.tsv 2>/dev/null
python -m finddel.cli extend $OUT/sim.big1k.tsv $OUT/sim.signals.tsv --seeds-fasta $OUT/sim.bridged_ins.fa --bam $OUT/sim.bam --ref $REF --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool --fasta $OUT/sim.extended_ins.fa $EXTEND_ARGS -o $OUT/sim.extended.tsv 2> $OUT/extend.log || { echo "WARNING: finddel extend failed, see $OUT/extend.log"; cp $OUT/sim.big1k.tsv $OUT/sim.extended.tsv; }
python -m finddel.cli refine $OUT/sim.extended.tsv --bam $OUT/sim.bam --ref $REF --threads $T $([ -s $OUT/sim.bridged_ins.fa ] && echo --ins-fasta $OUT/sim.bridged_ins.fa) $([ -s $OUT/sim.extended_ins.fa ] && echo --ins-fasta $OUT/sim.extended_ins.fa) --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool -o $OUT/sim.final.tsv 2> $OUT/refine.log || cp $OUT/sim.extended.tsv $OUT/sim.final.tsv
# the VCF is Finddel's output; bench/evaluate.py scores every caller from its VCF (2026-09-18)
python -m finddel.cli vcf $OUT/sim.final.tsv --ref $REF --bam $OUT/sim.bam --ins-fasta $OUT/sim.bridged_ins.fa --ins-fasta $OUT/sim.extended_ins.fa --sample sim --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool --threads $T -o $OUT/sim.finddel.vcf 2> $OUT/vcf.log || true
conda activate sv_bench
[ -s $OUT/tools/sniffles/sniffles_default.vcf ] || sniffles --input $OUT/sim.bam --vcf $OUT/tools/sniffles/sniffles_default.vcf --reference $REF --minsupport 2 --minsvlen 50 --threads $T --allow-overwrite > $OUT/tools/sniffles/default.log 2>&1
# sniffles2 --mosaic is NOT scored any more (shuai, 2026-09-19): it is not a more sensitive mode, it is a
# different output window (only 0.05 <= AF <= --mosaic-af-max 0.218 is emitted, everything above it is dropped as
# NOT_MOSAIC_VAF, and --max-svlen-mosaic 50000 removes every larger SV), so what it measures is that window.
# Measured on grid v1: mosaic recall by AF 0.1/0.2/0.3/0.5/1.0 = 0.446/0.310/0.083/0.012/0.000 vs default
# 0.036/0.256/0.554/0.702/0.762, and 0/16 vs 3/16 on the 50/100 kb set. The run below is sniffles at its strongest
# setting (both windows open), which is the fair comparison and covers what mosaic was there for.
[ -s $OUT/tools/sniffles/sniffles_besteffort.vcf ] || sniffles --input $OUT/sim.bam --vcf $OUT/tools/sniffles/sniffles_besteffort.vcf --reference $REF --minsupport 2 --minsvlen 50 --threads $T --mosaic --mosaic-include-germline --max-svlen-mosaic 1000000 --allow-overwrite > $OUT/tools/sniffles/besteffort.log 2>&1
[ -s $OUT/tools/cutesv/cutesv.vcf ] || { rm -rf $OUT/tools/cutesv/work/*; cuteSV $OUT/sim.bam $REF $OUT/tools/cutesv/cutesv.vcf $OUT/tools/cutesv/work --max_cluster_bias_INS 1000 --diff_ratio_merging_INS 0.9 --max_cluster_bias_DEL 1000 --diff_ratio_merging_DEL 0.5 --min_support 2 --min_size 50 --genotype --threads $T > $OUT/tools/cutesv/cutesv.log 2>&1; }
[ -s $OUT/tools/svim/variants.vcf ] || { rm -rf $OUT/tools/svim/*; svim alignment $OUT/tools/svim $OUT/sim.bam $REF --min_sv_size 50 --minimum_depth 2 --min_mapq 20 ${SVIM_EXTRA:-} > $OUT/tools/svim/svim.log 2>&1 || true; }
conda activate finddel
python bench/eval_truth.py --csv $OUT/eval.csv --truth $OUT/truth.tsv --finddel $OUT/sim.final.tsv --min-support 2 --vcf sniffles=$OUT/tools/sniffles/sniffles_default.vcf --vcf sniffles_besteffort=$OUT/tools/sniffles/sniffles_besteffort.vcf --vcf cutesv=$OUT/tools/cutesv/cutesv.vcf --vcf svim=$OUT/tools/svim/variants.vcf > $OUT/eval.txt
echo "== $OUT af=$AF depth=$DEPTH"; cat $OUT/eval.txt
