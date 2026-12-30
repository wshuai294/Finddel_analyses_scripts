#!/bin/bash
# HG002 low-AF dilution benchmark: real HG002 reads mixed with reads simulated from the reference
# itself (bench/simulate_background.py, a "reference strain" with no SV), total depth fixed. The
# HG002 read fraction f lowers every Tier1 event's AF to ~f (1/1) or ~f/2 (0/1); truth and truvari
# scoring stay those of bench/run_hg002_truvari.sh. Never use another sample's real reads as the
# background: their own SVs would not be diluted where shared with HG002.
#
# One read set per f, defined by read NAME: samtools -s SEED.FRAC decides by a hash of the qname,
# so the same seed + fraction picks the same reads in the filtered BAM, the unfiltered slice and
# the decoy slice (the pool), i.e. the insertion-interior decoy reads are diluted with their
# carriers. Each f has its own seed (nested subsamples would make gradient points dependent).
#
# Needs the prep products of bench/run_hg002_chr20.sh for this CHR (filtered hg002.chr$CHR.full.bam).
# Usage: [CHR=20] bench/run_hg002_lowaf.sh "1 0.5 0.3 0.2 0.1" [depth=30] [threads=14]
set -uo pipefail
FS=${1:-"1 0.5 0.3 0.2 0.1"}; TARGET=${2:-30}; T=${3:-14}; CHR=${CHR:-20}
ROOT=${FINDDEL_ROOT:-/home/shuaiw/Finddel}
DATA=${HG002_DATA:-$ROOT/findel_data/hg002}
BASE=$ROOT/results/mac_hg002_chr$CHR            # the undiluted run: its filtered BAM is the HG002 source
LOWAF=${HG002_LOWAF_OUT:-$ROOT/results/mac_hg002_lowaf}
REF=$DATA/ref/hs37d5.fa
BG=$DATA/background
# A REAL diluent instead of the simulated background (plan item A', 2026-10-03): DILUENT_RAW = the other genome's reads
# mapped to hs37d5 (every record), DILUENT_FILT = its chromosome records after map-filter 0.98, DILUENT_PREFIX = the
# read-name prefix that tells them from HG002 (counting only). The truth must then be the Tier1 events that genome
# does NOT carry (bench/chm13_truth_filter.py -> HG002_TRUTH / HG002_BED, read by run_hg002_truvari.sh).
if [ -n "${DILUENT_FILT:-}" ]; then BG=$(dirname $DILUENT_FILT); fi
BGPFX=${DILUENT_PREFIX:-bg}
source "${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}" && conda activate finddel
cd $ROOT
mkdir -p $BG $LOWAF

# 1. background, once: simulated from the reference, mapped like the real reads (whole hs37d5,
#    so reads of segmental duplications may land elsewhere), identity-filtered like them
if [ -n "${DILUENT_FILT:-}" ]; then
  ln -sfn $DILUENT_FILT $BG/bg_chr$CHR.filt.bam; ln -sfn $DILUENT_FILT.bai $BG/bg_chr$CHR.filt.bam.bai
  ln -sfn $DILUENT_RAW $BG/bg_chr$CHR.raw.bam; ln -sfn $DILUENT_RAW.bai $BG/bg_chr$CHR.raw.bam.bai
  echo "== real diluent: $DILUENT_FILT =="
elif [ ! -s $BG/bg_chr$CHR.filt.bam.bai ]; then
  echo "== background $(date) =="
  samtools view -F 0x900 $BASE/hg002.chr$CHR.full.bam | awk '{print length($10)}' > $BG/hg002_chr${CHR}_readlengths.txt
  python bench/simulate_background.py --ref $REF --contig $CHR --depth $TARGET \
    --read-lengths $BG/hg002_chr${CHR}_readlengths.txt --seed 1 --threads $T --out $BG/bg_chr$CHR.fq
  minimap2 -ax map-hifi -Y --eqx -t $T $REF $BG/bg_chr$CHR.fq 2> $BG/minimap2_chr$CHR.log \
    | samtools sort -@ 4 -m 2G -o $BG/bg_chr$CHR.raw.bam - && samtools index $BG/bg_chr$CHR.raw.bam
  # the records overlapping the chromosome, as the real slice was fetched
  samtools view -h $BG/bg_chr$CHR.raw.bam $CHR \
    | python -m finddel.cli map-filter --min-identity 0.98 \
    | samtools view -b -o $BG/bg_chr$CHR.filt.bam - && samtools index $BG/bg_chr$CHR.filt.bam
  rm -f $BG/bg_chr$CHR.fq
fi
D_HG=$(samtools coverage -r $CHR $BASE/hg002.chr$CHR.full.bam | awk 'NR==2{print $7}')
D_BG=$(samtools coverage -r $CHR $BG/bg_chr$CHR.filt.bam | awk 'NR==2{print $7}')
echo "filtered depth: HG002 ${D_HG}x, background ${D_BG}x"
[ "${BG_ONLY:-0}" = 1 ] && exit 0      # build + check the background only

# samtools -s wants SEED.FRACTION; a fraction >= 1 means keep everything
sub() { awk -v s=$1 -v x=$2 'BEGIN{if(x>=1){print ""; exit} f=sprintf("%.6f",x); sub(/^0/,"",f); print "-s " s f}'; }

i=0
for F in $FS; do
  i=$((i + 1)); SEED=$((10 + i))
  OUT=$LOWAF/chr${CHR}_f$F
  mkdir -p $OUT/pool
  P=$(awk -v t=$TARGET -v f=$F -v d=$D_HG 'BEGIN{print t*f/d}')
  Q=$(awk -v t=$TARGET -v f=$F -v d=$D_BG 'BEGIN{print t*(1-f)/d}')
  SP=$(sub $SEED $P); SQ=$(sub $SEED $Q)
  echo "== f=$F $(date): HG002 fraction $P ($SP), background fraction $Q ($SQ) =="
  if [ ! -s $OUT/hg002.chr$CHR.bam.bai ]; then
    samtools view -b $SP -@ 4 -o $OUT/hg.sub.bam $BASE/hg002.chr$CHR.full.bam
    if awk -v q=$Q 'BEGIN{exit !(q>0)}'; then
      samtools view -b $SQ -@ 4 -o $OUT/bg.sub.bam $BG/bg_chr$CHR.filt.bam
      samtools merge -f -c -p -@ 4 -o $OUT/hg002.chr$CHR.full.bam $OUT/hg.sub.bam $OUT/bg.sub.bam
      rm -f $OUT/bg.sub.bam
    else
      mv $OUT/hg.sub.bam $OUT/hg002.chr$CHR.full.bam
    fi
    rm -f $OUT/hg.sub.bam
    samtools index $OUT/hg002.chr$CHR.full.bam
    ln -f $OUT/hg002.chr$CHR.full.bam $OUT/hg002.chr$CHR.bam
    samtools index $OUT/hg002.chr$CHR.bam
  fi
  samtools view -F 0x900 $OUT/hg002.chr$CHR.bam | awk -v p="$BGPFX" '{n[index($1,p)==1?"background":"HG002"]++} END{for(k in n) printf "%s %d  ", k, n[k]; print ""}'
  samtools coverage -r $CHR $OUT/hg002.chr$CHR.bam | awk 'NR==2{print "analysis BAM depth: "$7"x"}'
  # pool = the sample's own raw reads: HG002 slice primaries + decoy primaries + background
  # primaries on the chromosome, each subsampled with the SAME seed and fraction as the BAM
  if [ ! -s $OUT/pool/pool.fa.fai ]; then
    samtools view -b $SP $DATA/bam/chr$CHR.slice.bam | samtools fasta -F 0x900 - > $OUT/pool/pool.fa 2> $OUT/pool_fasta.log
    samtools view -b $SP -@ 4 $DATA/bam/decoy.slice.bam | samtools fasta -F 0x900 - >> $OUT/pool/pool.fa 2>> $OUT/pool_fasta.log
    if awk -v q=$Q 'BEGIN{exit !(q>0)}'; then
      samtools view -b $SQ $BG/bg_chr$CHR.raw.bam $CHR | samtools fasta -F 0x900 - >> $OUT/pool/pool.fa 2>> $OUT/pool_fasta.log
    fi
    samtools faidx $OUT/pool/pool.fa
    echo "pool: $(wc -l < $OUT/pool/pool.fa.fai) reads ($(grep -c "^$BGPFX" $OUT/pool/pool.fa.fai) background)"
  fi
  # the undiluted pipeline on the mix: every prep step is guarded by "file exists", so only the
  # chr rename, Finddel and the competitors run
  HG002_OUT=$OUT HG002_POOL=$OUT/pool CHR=$CHR bash bench/run_hg002_chr20.sh all $TARGET $T > $OUT/run_all.log 2>&1
  grep -E 'wall|records|done' $OUT/run_all.log | tail -12
  HG002_OUT=$OUT CHR=$CHR bash bench/run_hg002_truvari.sh 2>&1 | tail -14
done
echo "done $(date)"
