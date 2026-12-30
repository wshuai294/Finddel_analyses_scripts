#!/bin/bash
# Finddel + competitors on one GIAB HG002 chromosome (GRCh37, GIAB HiFi 15+20 kb pbmm2 slice,
# truth = GIAB HG002 SVs Tier1 v0.6 scored by bench/run_hg002_truvari.sh). The chr20 pilot is the
# default; CHR=21 / CHR=22 run the same recipe on another chromosome (name kept for history).
# Inputs prepared beforehand under $HG002_DATA (see the plan / PROGRESS 2026-09-28):
#   ref/hs37d5.fa.gz  truth/HG002_SVs_Tier1_v0.6.vcf.gz  bam/chr$CHR.slice.bam  bam/decoy.slice.bam
# Stages (resumable): prep -> finddel -> tools.
# Usage: [CHR=20] bench/run_hg002_chr20.sh <prep|finddel|tools|all> [target_depth=30] [threads=14]
set -uo pipefail
STAGE=${1:-all}; TARGET=${2:-30}; T=${3:-14}; CHR=${CHR:-20}
ROOT=${FINDDEL_ROOT:-/home/shuaiw/Finddel}
DATA=${HG002_DATA:-$ROOT/findel_data/hg002}
OUT=${HG002_OUT:-$ROOT/results/mac_hg002_chr$CHR}
REF=$DATA/ref/hs37d5.fa
POOL=${HG002_POOL:-$DATA/pool_chr$CHR}   # chr20: a link to the pilot's pool/; HG002_POOL: a prebuilt pool (bench/run_hg002_lowaf.sh)
mkdir -p $OUT
source "${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}" && conda activate finddel
cd $ROOT

if [ "$STAGE" = prep ] || [ "$STAGE" = all ]; then
  echo "== prep $(date) =="
  if [ ! -s $REF.fai ]; then
    [ -s $REF ] || gunzip -k -c $DATA/ref/hs37d5.fa.gz > $REF
    samtools faidx $REF
  fi
  # The GIAB pbmm2 BAM carries NO NM/MD tags; Finddel computes identity from NM/CIGAR.
  # Since 2026-09-28 finddel derives NM from the =/X CIGAR when the tag is absent (this BAM is
  # pure =/X), so calmd is defense in depth here: the competitors, IGV and the audit tools still
  # want real NM/MD. Known limitation, unfixable without realigning: the SA:Z NM sub-fields of
  # this BAM are wrong (e.g. NM=0 beside a 4D) and calmd does NOT rewrite SA:Z, so signals'
  # "supplementary below the analysis identity defines no junction" rule never fires here
  # (second-order at MAPQ 60 HiFi).
  if [ ! -s $DATA/bam/chr$CHR.slice.nm.bam ]; then
    samtools calmd -b -@ $T $DATA/bam/chr$CHR.slice.bam $REF > $DATA/bam/chr$CHR.slice.nm.bam.tmp 2> $OUT/calmd.log \
      && mv $DATA/bam/chr$CHR.slice.nm.bam.tmp $DATA/bam/chr$CHR.slice.nm.bam
  fi
  # identity filter (the run2 pattern) + strip kinetics / haplotag tags
  if [ ! -s $OUT/hg002.chr$CHR.full.bam.bai ]; then
    samtools view -h $DATA/bam/chr$CHR.slice.nm.bam \
      | python -m finddel.cli map-filter --min-identity 0.98 \
      | samtools view -b -x fi,fp,ri,rp,HP,PS -o $OUT/hg002.chr$CHR.full.bam -
    samtools index -@ $T $OUT/hg002.chr$CHR.full.bam
  fi
  DEPTH=$(samtools coverage -r $CHR $OUT/hg002.chr$CHR.full.bam | awk 'NR==2{print $7}')
  echo "filtered depth on $CHR: ${DEPTH}x (target ${TARGET}x)"
  if [ ! -s $OUT/hg002.chr$CHR.bam.bai ]; then
    KEEP=$(awk -v d=$DEPTH -v t=$TARGET 'BEGIN{f=t/d; if(f>=1)f=1; printf "%.4f", f}')
    if [ "$KEEP" = "1.0000" ]; then
      ln -f $OUT/hg002.chr$CHR.full.bam $OUT/hg002.chr$CHR.bam
    else
      samtools view -b -s 1$(echo $KEEP | sed 's/^0//') -@ $T -o $OUT/hg002.chr$CHR.bam $OUT/hg002.chr$CHR.full.bam
    fi
    samtools index -@ $T $OUT/hg002.chr$CHR.bam
    samtools coverage -r $CHR $OUT/hg002.chr$CHR.bam | awk 'NR==2{print "analysis BAM depth: "$7"x"}'
  fi
  # Finddel's TSV readers infer a PURELY NUMERIC contig name as int (pandas dtype inference), and
  # the int never matches the str names of the reference / BAM downstream (extend: mappy TypeError,
  # vcf: "contig not in the reference"). Metagenome contigs are never numeric, human chromosomes
  # are. Workaround at the bench level (finddel/ untouched, defect recorded for the cluster fix):
  # the analysis runs under the name chr20 (renamed ref copy + BAM incl. SA tags), and the final
  # VCF is renamed back to b37's "20" for truvari / the competitors.
  RREF=$DATA/ref/hs37d5.chr$CHR.fa
  if [ ! -s $RREF.fai ]; then
    awk -v c=$CHR '{if($1==">"c) $1=">chr"c; print}' $REF > $RREF
    samtools faidx $RREF
  fi
  if [ ! -s $OUT/hg002.chr${CHR}r.bam.bai ]; then
    samtools view -h $OUT/hg002.chr$CHR.bam | awk -v c=$CHR 'BEGIN{FS=OFS="\t"}
      /^@/ {if($1=="@SQ" && $2=="SN:"c) $2="SN:chr"c; print; next}
      {if($3==c)$3="chr"c; if($7==c)$7="chr"c;
       for(i=12;i<=NF;i++) if($i~/^SA:Z:/){sub("^SA:Z:"c",","SA:Z:chr"c",",$i); gsub(";"c",",";chr"c",",$i)}
       print}' \
      | samtools view -b -o $OUT/hg002.chr${CHR}r.bam -
    samtools index -@ $T $OUT/hg002.chr${CHR}r.bam
  fi
  # pool = full-length primaries of the UNFILTERED chromosome slice PLUS the whole DECOY contig's
  # primaries (bam/decoy.slice.bam, remote-sliced like chr20). GRCh37's decoy holds sequence
  # absent from the primary assembly, which is exactly where pbmm2 places insertion-interior
  # reads: the 41 kb Tier1 insertion at 20:54123229 IS decoy 17.83-17.87 Mb and extend starves
  # (no_growth round 1) without those reads (results/mac_hg002_chr20/decoy_pool_test/). Still
  # an approximation of the whole-genome pool (other chromosomes' reads absent), documented.
  [ "$CHR" = 20 ] && [ ! -e $POOL ] && ln -s pool $POOL
  if [ ! -s $POOL/pool.fa.fai ]; then
    mkdir -p $POOL
    # the decoy primaries are the same for every chromosome: extracted once, then appended
    if [ -s $DATA/bam/decoy.slice.bam ] && [ ! -s $DATA/bam/decoy.primary.fa ]; then
      samtools fasta -@ $T -F 0x900 $DATA/bam/decoy.slice.bam > $DATA/bam/decoy.primary.fa.tmp 2>> $OUT/pool_fasta.log \
        && mv $DATA/bam/decoy.primary.fa.tmp $DATA/bam/decoy.primary.fa
    fi
    samtools fasta -@ $T -F 0x900 $DATA/bam/chr$CHR.slice.bam > $POOL/pool.fa 2> $OUT/pool_fasta.log
    [ -s $DATA/bam/decoy.primary.fa ] && cat $DATA/bam/decoy.primary.fa >> $POOL/pool.fa
    samtools faidx $POOL/pool.fa
    echo "pool: $(wc -l < $POOL/pool.fa.fai) reads, $(du -h $POOL/pool.fa | cut -f1)"
  fi
fi

if [ "$STAGE" = finddel ] || [ "$STAGE" = all ]; then
  echo "== finddel $(date) =="
  bash bench/run_contig.sh hg002_chr$CHR chr$CHR $DATA/ref/hs37d5.chr$CHR.fa $OUT/hg002.chr${CHR}r.bam $POOL 0.98 2 $T \
    2>&1 | tee $OUT/finddel_run.log
  # back to b37 naming for truvari and IGV beside the competitors
  V=$OUT/hg002_chr$CHR/hg002_chr$CHR.finddel.vcf   # bench/run_contig.sh writes the new name
  [ -s $V ] && sed "s/chr$CHR/$CHR/g" $V > $OUT/hg002_chr$CHR/hg002_chr$CHR.finddel.b37.vcf \
    && echo "b37-renamed VCF: $(grep -vc '^#' $OUT/hg002_chr$CHR/hg002_chr$CHR.finddel.b37.vcf) records"
fi

if [ "$STAGE" = tools ] || [ "$STAGE" = all ]; then
  echo "== competitors $(date) =="
  conda activate sv_bench
  BAM=$OUT/hg002.chr$CHR.bam; MS=2
  mkdir -p $OUT/tools/sniffles $OUT/tools/cutesv/work $OUT/tools/svim
  sniffles --input $BAM --vcf $OUT/tools/sniffles/sniffles_default.vcf --reference $REF --minsupport $MS --minsvlen 50 --threads $T --allow-overwrite > $OUT/tools/sniffles/default.log 2>&1
  sniffles --input $BAM --vcf $OUT/tools/sniffles/sniffles_besteffort.vcf --reference $REF --minsupport $MS --minsvlen 50 --threads $T --mosaic --mosaic-include-germline --max-svlen-mosaic 1000000 --allow-overwrite > $OUT/tools/sniffles/besteffort.log 2>&1
  rm -rf $OUT/tools/cutesv/work/*; cuteSV $BAM $REF $OUT/tools/cutesv/cutesv.vcf $OUT/tools/cutesv/work --max_cluster_bias_INS 1000 --diff_ratio_merging_INS 0.9 --max_cluster_bias_DEL 1000 --diff_ratio_merging_DEL 0.5 --min_support $MS --min_size 50 --genotype --threads $T > $OUT/tools/cutesv/cutesv.log 2>&1
  # SVIM_EXTRA=--skip_consensus on Apple Silicon: SVIM's SSE4.1 check (py-cpuinfo "flags") KeyErrors on arm64
  rm -rf $OUT/tools/svim/*; svim alignment $OUT/tools/svim $BAM $REF --min_sv_size 50 --minimum_depth $MS --min_mapq 20 ${SVIM_EXTRA:-} > $OUT/tools/svim/svim.log 2>&1
  for v in sniffles/sniffles_default sniffles/sniffles_besteffort cutesv/cutesv svim/variants; do
    echo "$v: $(grep -vc '^#' $OUT/tools/$v.vcf) records"
  done
fi
echo "done $(date)"
