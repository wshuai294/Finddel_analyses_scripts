#!/bin/bash
# False-positive case on a repeat-laden reference: simulate reads (no or few events) -> finddel map (one genome,
# --secondary=no) -> signals -> big-events (--bridge) -> vcf (before) and refine -> vcf (after) -> sniffles/cuteSV/SVIM -> eval_fp.
# Usage: bench/run_fp_case.sh <ref_repeats.fa> <repeats.tsv> <outdir> <depth> <threads> [events=NONE] [seed=7] [min_identity=0.995]
set -euo pipefail
REF=$1; REP=$2; OUT=$3; DEPTH=$4; T=${5:-8}; EVENTS=${6:-NONE}; SEED=${7:-7}; MI=${8:-0.995}
CONDA=${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}
LENS=/groups/banfield/projects/multienv/findel/sim/single_strain_v1/real_read_lengths.txt
cd ${FINDDEL_ROOT:-/home/shuaiw/Finddel}
mkdir -p $OUT/tools/sniffles $OUT/tools/cutesv/work $OUT/tools/svim
source $CONDA && conda activate finddel
python bench/simulate.py --ref $REF --out $OUT --events "$EVENTS" --depth $DEPTH --read-lengths $LENS --af 1.0 --seed $SEED ${SIM_EXTRA:-} > $OUT/simulate.log
python -m finddel.cli map --ref $REF --reads $OUT/reads.fq -o $OUT/sim.bam --threads $T --min-identity 0.98 2> $OUT/map.log
python -m finddel.cli signals $OUT/sim.bam --seq --ref $REF --min-identity $MI -o $OUT/sim.signals.tsv 2>/dev/null
python -m finddel.cli big-events --threads $T $OUT/sim.signals.tsv --bam $OUT/sim.bam --ref $REF --min-size 50 --min-clip 300 --bridge --bridge-fasta $OUT/sim.ins.fa --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool -o $OUT/sim.big.tsv 2> $OUT/bigevents.log
python -m finddel.cli vcf $OUT/sim.big.tsv --ref $REF --bam $OUT/sim.bam --ins-fasta $OUT/sim.ins.fa --sample sim -o $OUT/sim.finddel.vcf 2>/dev/null
python -m finddel.cli refine $OUT/sim.big.tsv --bam $OUT/sim.bam --ref $REF --threads $T --min-identity $MI $([ -s $OUT/sim.ins.fa ] && echo --ins-fasta $OUT/sim.ins.fa) --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool -o $OUT/sim.refined.tsv 2> $OUT/refine.log
python -m finddel.cli vcf $OUT/sim.refined.tsv --ref $REF --bam $OUT/sim.bam --ins-fasta $OUT/sim.ins.fa --sample sim --pool-fastq $OUT/reads.fq --workdir $OUT/sim.circle.pool --threads $T -o $OUT/sim.finddel.refined.vcf 2> $OUT/vcf.log
conda activate sv_bench
sniffles --input $OUT/sim.bam --vcf $OUT/tools/sniffles/sniffles_default.vcf --reference $REF --minsupport 2 --minsvlen 50 --threads $T --allow-overwrite > $OUT/tools/sniffles/default.log 2>&1
# sniffles2 --mosaic is NOT scored any more (shuai, 2026-09-19): it is not a more sensitive mode, it is a
# different output window (only 0.05 <= AF <= --mosaic-af-max 0.218 is emitted, everything above it is dropped as
# NOT_MOSAIC_VAF, and --max-svlen-mosaic 50000 removes every larger SV), so what it measures is that window.
# Measured on grid v1: mosaic recall by AF 0.1/0.2/0.3/0.5/1.0 = 0.446/0.310/0.083/0.012/0.000 vs default
# 0.036/0.256/0.554/0.702/0.762, and 0/16 vs 3/16 on the 50/100 kb set. The run below is sniffles at its strongest
# setting (both windows open), which is the fair comparison and covers what mosaic was there for.
sniffles --input $OUT/sim.bam --vcf $OUT/tools/sniffles/sniffles_besteffort.vcf --reference $REF --minsupport 2 --minsvlen 50 --threads $T --mosaic --mosaic-include-germline --max-svlen-mosaic 1000000 --allow-overwrite > $OUT/tools/sniffles/besteffort.log 2>&1
rm -rf $OUT/tools/cutesv/work/*; cuteSV $OUT/sim.bam $REF $OUT/tools/cutesv/cutesv.vcf $OUT/tools/cutesv/work --max_cluster_bias_INS 1000 --diff_ratio_merging_INS 0.9 --max_cluster_bias_DEL 1000 --diff_ratio_merging_DEL 0.5 --min_support 2 --min_size 50 --genotype --threads $T > $OUT/tools/cutesv/cutesv.log 2>&1
rm -rf $OUT/tools/svim/*; svim alignment $OUT/tools/svim $OUT/sim.bam $REF --min_sv_size 50 --minimum_depth 2 --min_mapq 20 > $OUT/tools/svim/svim.log 2>&1 || true
conda activate finddel
python bench/eval_fp.py --truth $OUT/truth.tsv --repeats $REP --vcf finddel=$OUT/sim.finddel.vcf --vcf finddel_refined=$OUT/sim.finddel.refined.vcf --vcf sniffles=$OUT/tools/sniffles/sniffles_default.vcf --vcf sniffles_besteffort=$OUT/tools/sniffles/sniffles_besteffort.vcf --vcf cutesv=$OUT/tools/cutesv/cutesv.vcf --vcf svim=$OUT/tools/svim/variants.vcf --csv $OUT/fp_calls.csv > $OUT/eval_fp.txt
echo "== $OUT depth=$DEPTH events=$EVENTS seed=$SEED"; cat $OUT/eval_fp.txt
