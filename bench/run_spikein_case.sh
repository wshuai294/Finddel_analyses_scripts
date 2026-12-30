#!/bin/bash
# One spike-in case (bench/simulate_spikein.py): InDels spiked into REAL reads -> map -> Finddel (signals, big-events
# --bridge, extend, refine, vcf; identity 0.98 / min support 2 = the real-data settings) -> sniffles2 x2 / cuteSV /
# SVIM. Scoring is grid-level (bench/run_spikein_grid.sh runs evaluate.py on the manifest). A copy of
# bench/run_translocation_case.sh's skeleton.
# Usage: bench/run_spikein_case.sh <outdir> <af> <seed> [threads=4]
# Env (required): HOST_BAM (the host contig's real BAM), HOST_CONTIG, REF (the assembly FASTA, indexed);
#      DONOR_BAM (default HOST_BAM), DONORS (comma list; required for INS events), EVENTS, SIM_EXTRA (extra
#      simulate_spikein args), MI (identity, default 0.98), MS (min support, default 2), CONDA_SH, FINDDEL_ROOT
#      (the code under test), SVIM_EXTRA (default --skip_consensus: Apple Silicon), SKIP_TOOLS=1 (Finddel only).
# `af` 0 = the BACKGROUND arm: the unedited reads of the host, same pipeline (the host's own real records).
# Resumable by stage: an existing sim.bam.bai skips simulate + map, an existing competitor VCF skips that caller.
set -euo pipefail
OUT=$1; AF=$2; SEED=$3; T=${4:-4}
CONDA=${CONDA_SH:-$HOME/miniforge3/etc/profile.d/conda.sh}
MI=${MI:-0.98}; MS=${MS:-2}
cd ${FINDDEL_ROOT:-$HOME/findel}
mkdir -p $OUT/tools/sniffles $OUT/tools/cutesv/work $OUT/tools/svim
source $CONDA && conda activate finddel
if [ ! -s $OUT/sim.bam.bai ]; then
  python bench/simulate_spikein.py --bam $HOST_BAM --contig $HOST_CONTIG --ref $REF ${DONOR_BAM:+--donor-bam $DONOR_BAM} \
    ${DONORS:+--donors $DONORS} ${EVENTS:+--events $EVENTS} --out $OUT --af $AF --seed $SEED ${SIM_EXTRA:-} > $OUT/simulate.log
  minimap2 -ax map-hifi -t $T -Y --MD $OUT/ref.fa $OUT/reads.fq 2>/dev/null | samtools sort -@ 4 -o $OUT/sim.bam - && samtools index $OUT/sim.bam
fi
SREF=$OUT/ref.fa
CTG=$(head -1 $SREF | sed 's/^>//; s/ .*//')
echo "$CTG" > $OUT/contig.txt
python -m finddel.cli signals $OUT/sim.bam --contigs $OUT/contig.txt --seq --ref $SREF --min-identity $MI -o $OUT/sim.signals.tsv 2>/dev/null
python -m finddel.cli big-events --threads $T $OUT/sim.signals.tsv --bam $OUT/sim.bam --ref $SREF --min-size 50 --min-support $MS --min-clip 300 --bridge --bridge-fasta $OUT/sim.bridged_ins.fa --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool -o $OUT/sim.big1k.tsv 2> $OUT/bigevents.log
python -m finddel.cli extend $OUT/sim.big1k.tsv $OUT/sim.signals.tsv --seeds-fasta $OUT/sim.bridged_ins.fa --bam $OUT/sim.bam --ref $SREF --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool --min-support $MS --threads $T --partner-fasta $OUT/sim.bridged_ins.fa.partner.fa --fasta $OUT/sim.extended_ins.fa -o $OUT/sim.extended.tsv 2> $OUT/extend.log || { echo "WARNING: finddel extend failed, see $OUT/extend.log"; cp $OUT/sim.big1k.tsv $OUT/sim.extended.tsv; }
python -m finddel.cli refine $OUT/sim.extended.tsv --bam $OUT/sim.bam --ref $SREF --min-identity $MI --threads $T $([ -s $OUT/sim.bridged_ins.fa ] && echo --ins-fasta $OUT/sim.bridged_ins.fa) $([ -s $OUT/sim.extended_ins.fa ] && echo --ins-fasta $OUT/sim.extended_ins.fa) --min-support $MS --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool -o $OUT/sim.final.tsv 2> $OUT/refine.log || cp $OUT/sim.extended.tsv $OUT/sim.final.tsv
python -m finddel.cli vcf $OUT/sim.final.tsv --ref $SREF --bam $OUT/sim.bam --ins-fasta $OUT/sim.bridged_ins.fa --ins-fasta $OUT/sim.extended_ins.fa $([ -s $OUT/sim.bridged_ins.fa.partner.fa ] && echo --ins-fasta $OUT/sim.bridged_ins.fa.partner.fa) --sample sim --min-support $MS --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool --threads $T -o $OUT/sim.finddel.vcf 2> $OUT/vcf.log || true
[ -n "${SKIP_TOOLS:-}" ] && { echo "== done $OUT (Finddel only)"; exit 0; }
conda activate sv_bench
[ -s $OUT/tools/sniffles/sniffles_default.vcf ] || sniffles --input $OUT/sim.bam --vcf $OUT/tools/sniffles/sniffles_default.vcf --reference $SREF --minsupport 2 --minsvlen 50 --threads $T --allow-overwrite > $OUT/tools/sniffles/default.log 2>&1
[ -s $OUT/tools/sniffles/sniffles_besteffort.vcf ] || sniffles --input $OUT/sim.bam --vcf $OUT/tools/sniffles/sniffles_besteffort.vcf --reference $SREF --minsupport 2 --minsvlen 50 --threads $T --mosaic --mosaic-include-germline --max-svlen-mosaic 1000000 --allow-overwrite > $OUT/tools/sniffles/besteffort.log 2>&1
[ -s $OUT/tools/cutesv/cutesv.vcf ] || { rm -rf $OUT/tools/cutesv/work/*; cuteSV $OUT/sim.bam $SREF $OUT/tools/cutesv/cutesv.vcf $OUT/tools/cutesv/work --max_cluster_bias_INS 1000 --diff_ratio_merging_INS 0.9 --max_cluster_bias_DEL 1000 --diff_ratio_merging_DEL 0.5 --min_support 2 --min_size 50 --genotype --threads $T > $OUT/tools/cutesv/cutesv.log 2>&1; }
[ -s $OUT/tools/svim/variants.vcf ] || { rm -rf $OUT/tools/svim/*; svim alignment $OUT/tools/svim $OUT/sim.bam $SREF --min_sv_size 50 --minimum_depth 2 --min_mapq 20 ${SVIM_EXTRA:---skip_consensus} > $OUT/tools/svim/svim.log 2>&1 || true; }
echo "== done $OUT af=$AF seed=$SEED"
