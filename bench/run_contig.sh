#!/bin/bash
# Finddel on ONE contig of a non-competitive BAM, in the terminal: repeats (Red, information only) -> signals -> big-events (--ref, bridge) -> interim vcf
# -> extend (all-read pool, no pairing) -> refine -> vcf.  Every step prints its wall time.
# Usage: bench/run_contig.sh <name> <contig> <ref.fa> <bam> <pool_dir with pool.fa(.mmi)> [identity=0.98] [min_support=1] [threads=32]
set -uo pipefail
NAME=$1; CTG=$2; REF=$3; BAM=$4; POOL=$5; MI=${6:-0.98}; MS=${7:-1}; T=${8:-32}
OUT=$(dirname $BAM)/$NAME; mkdir -p $OUT
# NONCOMP=1: the one-genome mapping (DESIGN "One-genome non-competitive mapping", 2026-11-04; before, the NONCOMP mode of
# 2026-10-12): the reads of the input BAM slice (every alignment of the contig) are fetched from the pool and remapped
# with `finddel map` to the contig ALONE ($OUT/noncomp/genome.fa cut from --ref: no relative competes for the primaries,
# no secondary is recorded), and every stage runs on $OUT/$NAME.noncomp.bam. MI_ANALYSIS (default MI) is the analysis
# identity of signals / refine (0.995 in the mode; MI stays the BAM cutoff). Both unset = byte-for-byte the old behaviour.
MI_ANALYSIS=${MI_ANALYSIS:-$MI}
# POOL_LOW_MEM=1: bounded-memory pool for small machines (no whole-pool index; finddel extend/vcf --low-mem);
# the candidate subpool is shared between the extend and vcf stages via --workdir. Cluster default: unset.
LOWMEM=${POOL_LOW_MEM:+"--low-mem --workdir $OUT/lowmem.pool"}
# NO_VCF_POOL=1: the vcf stage runs without the pool, i.e. without the circle test (INFO CIRC_* only). With
# --low-mem every record's junction core streams the whole pool once (~25 min per record on a 36 GB soil pool);
# run `finddel circle --reads <fastq>` on all VCFs of the sample afterwards instead (one pass). Default: unset.
VCF_POOL=${NO_VCF_POOL:-}; [ -z "$VCF_POOL" ] && VCF_POOL="--reuse-pool $POOL ${LOWMEM:-}" || VCF_POOL=""
# cross-sample recruitment (finddel extend part C, 2026-10-09; default unset = byte-identical): POOL_SOURCES=<tsv
# sample<TAB>fastq> screens other samples' raw reads live against this run's tips, FOREIGN_HITS=<dir> loads a batch
# screen's <sample>.fa (bench/screen_sources.sh foreign_hits/); XS_SAMPLE (else SAMPLE) names this run's own sample,
# XS_ITERATIONS the screening passes (default 2). Their reads extend, never vote; the vcf stage's circle test keeps
# the own pool. extended.tsv gains `cross_sample`, the VCF INFO CROSS_SAMPLE.
XS_SAMPLE=${XS_SAMPLE:-${SAMPLE:-}}
XS=""
if [ -n "${POOL_SOURCES:-}${FOREIGN_HITS:-}" ]; then
  XS="${POOL_SOURCES:+--pool-sources $POOL_SOURCES} ${FOREIGN_HITS:+--foreign-hits $FOREIGN_HITS} ${XS_SAMPLE:+--sample $XS_SAMPLE} ${XS_ITERATIONS:+--cross-sample-iterations $XS_ITERATIONS}"
fi
source "${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}" && conda activate finddel
cd ${FINDDEL_ROOT:-/home/shuaiw/Finddel}      # the SLURM wrapper points this at a frozen copy of the committed code
# TRF preflight: refine and vcf annotate tandem repeats with Tandem Repeats Finder; fail now, not after extend
command -v ${FINDDEL_TRF:-trf} > /dev/null || { echo "TRF preflight: '${FINDDEL_TRF:-trf}' not on PATH (conda install -n finddel -c bioconda trf=4.09.1)"; exit 1; }
echo "$CTG" > $OUT/contig.txt
echo "start $(date) contig $CTG identity $MI min_support $MS threads $T${NONCOMP:+ NONCOMP analysis identity $MI_ANALYSIS}"
if [ -n "${NONCOMP:-}" ]; then
  NC=$OUT/noncomp; mkdir -p $NC
  if [ ! -s $OUT/$NAME.noncomp.bam.bai ]; then
    [ -s $POOL/pool.fa.fai ] || { echo "NONCOMP: $POOL/pool.fa.fai missing (the read names are filtered through it)"; exit 1; }
    ${TIME_BIN:-/usr/bin/time} -f "noncomp prep wall %e s, RSS %M KB" bash -c "
      samtools view -F 0x4 $BAM $CTG | cut -f1 | sort -u > $NC/names.all.txt &&
      awk 'NR==FNR{p[\$1]=1;next} (\$1 in p)' $POOL/pool.fa.fai $NC/names.all.txt > $NC/names.txt &&
      samtools faidx -r $NC/names.txt $POOL/pool.fa > $NC/reads.fa" 2>&1 | grep -E "wall|rror|ailed" || true
    [ -s $NC/reads.fa ] || { echo "NONCOMP: no read of $CTG found in $POOL/pool.fa"; exit 1; }
    [ -L $NC/genome.fa ] && { echo "NONCOMP: $NC/genome.fa is a link, refusing to write through it"; exit 1; }   # 2026-11-04: never write an output through an input link
    samtools faidx $REF $CTG > $NC/genome.fa && samtools faidx $NC/genome.fa || { echo "NONCOMP: cannot cut $CTG from $REF"; exit 1; }
    ${TIME_BIN:-/usr/bin/time} -f "noncomp map wall %e s, RSS %M KB" python -m finddel.cli map --ref $NC/genome.fa --reads $NC/reads.fa \
      -o $OUT/$NAME.noncomp.bam --threads $T --min-identity $MI 2> $NC/map.log
    grep -E "wall|map-filter\]" $NC/map.log
    [ -s $OUT/$NAME.noncomp.bam.bai ] || { echo "NONCOMP: finddel map FAILED, see $NC/map.log"; exit 1; }
    NCB=$OUT/$NAME.noncomp.bam        # NC1 prep.sh's summary columns
    N_ALL=$(wc -l < $NC/names.all.txt); N_KEEP=$(wc -l < $NC/names.txt); N_READS=$(grep -c '^>' $NC/reads.fa)
    PRIM=$(samtools view -c -F 0x900 $NCB); LT=$(samtools view -F 0x900 $NCB | awk '$5<20' | wc -l)
    SEC=$(samtools view -c -f 0x100 $NCB); SUP=$(samtools view -c -f 0x800 $NCB)
    DEP=$(samtools coverage -r $CTG $NCB | awk 'NR==2{print $7}')
    printf "contig\tnames_in_bam\tnames_in_pool\treads_extracted\tmapped_records_primary\tprimary_mapq_lt20\tsecondary\tsupplementary\tmean_depth\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
      "$CTG" "$N_ALL" "$N_KEEP" "$N_READS" "$PRIM" "$LT" "$SEC" "$SUP" "$DEP" > $NC/prep_summary.tsv
    cat $NC/prep_summary.tsv
  else
    echo "NONCOMP: reusing $OUT/$NAME.noncomp.bam"
  fi
  BAM=$OUT/$NAME.noncomp.bam
  [ -s $NC/genome.fa.fai ] || { samtools faidx $REF $CTG > $NC/genome.fa && samtools faidx $NC/genome.fa; } || { echo "NONCOMP: cannot cut $CTG from $REF"; exit 1; }
  REF=$NC/genome.fa                 # 2026-11-04: --ref is the genome at every stage
fi
# NM preflight: identity needs the NM tag or an =/X CIGAR (finddel derives NM = X+I+D from =/X);
# an M-form BAM without NM would pass every identity filter silently, so regenerate the tags once.
NONM=$( (samtools view $BAM $CTG 2>/dev/null || true) | head -1000 \
  | awk '{nm=0; for(i=12;i<=NF;i++) if($i~/^NM:i:/) nm=1; if(!nm && ($6!~/[=X]/ || $6~/M/)) c++} END{print c+0}' )
if [ "${NONM:-0}" -gt 0 ]; then
  if [ ! -s $OUT/$NAME.nm.bam.bai ]; then
    echo "NM preflight: $NONM sampled records lack NM and have M-form CIGARs -> samtools calmd"
    if ! samtools calmd -b -@ $T $BAM $REF > $OUT/$NAME.nm.bam.tmp 2> $OUT/calmd.log; then
      echo "NM preflight: samtools calmd FAILED, see $OUT/calmd.log"; exit 1
    fi
    mv $OUT/$NAME.nm.bam.tmp $OUT/$NAME.nm.bam
    samtools index -@ $T $OUT/$NAME.nm.bam || { echo "NM preflight: samtools index FAILED"; exit 1; }
  else
    echo "NM preflight: reusing $OUT/$NAME.nm.bam"
  fi
  BAM=$OUT/$NAME.nm.bam
fi
${TIME_BIN:-/usr/bin/time} -f "repeats wall %e s, RSS %M KB" python -m finddel.cli repeats $REF --contig $CTG --threads $T -o $OUT/$NAME.repeats.tsv 2>&1 | grep -E "wall|features|^\s"
${TIME_BIN:-/usr/bin/time} -f "signals wall %e s, RSS %M KB" python -m finddel.cli signals $BAM --contigs $OUT/contig.txt --seq --ref $REF --min-identity $MI_ANALYSIS -o $OUT/$NAME.signals.tsv 2>&1 | grep -E "wall|wrote"
cut -f4 $OUT/$NAME.signals.tsv | tail -n +2 | sort | uniq -c | sort -rn
${TIME_BIN:-/usr/bin/time} -f "big-events wall %e s, RSS %M KB" python -m finddel.cli big-events --threads $T $OUT/$NAME.signals.tsv --bam $BAM --ref $REF --min-size ${MINSIZE:-50} --min-support $MS --min-clip 300 --bridge --bridge-fasta $OUT/$NAME.ins.fa --reuse-pool $POOL ${LOWMEM:-} -o $OUT/$NAME.big1k.tsv 2> $OUT/bigevents.log
grep -E "wall|candidate rows" $OUT/bigevents.log
python -m finddel.cli vcf $OUT/$NAME.big1k.tsv --ref $REF --bam $BAM --ins-fasta $OUT/$NAME.ins.fa --sample $NAME --min-support $MS -o $OUT/$NAME.finddel.prelim.vcf 2>&1 | grep -E "wrote|dropped"
echo "interim VCF by type:"; grep -v '^#' $OUT/$NAME.finddel.prelim.vcf | awk -F'\t' '{match($8,/SVTYPE=[A-Z]+/); print substr($8,RSTART+7,RLENGTH-7)}' | sort | uniq -c
${TIME_BIN:-/usr/bin/time} -f "extend wall %e s, RSS %M KB" python -m finddel.cli extend $OUT/$NAME.big1k.tsv $OUT/$NAME.signals.tsv --seeds-fasta $OUT/$NAME.ins.fa --bam $BAM --ref $REF --reuse-pool $POOL ${LOWMEM:-} ${XS:-} --min-support $MS --threads $T --partner-fasta $OUT/$NAME.ins.fa.partner.fa --fasta $OUT/$NAME.extended.fa -o $OUT/$NAME.extended.tsv 2> $OUT/extend.log
grep -E "wall|pool:|extend total|cross-sample|foreign hits" $OUT/extend.log
${TIME_BIN:-/usr/bin/time} -f "refine wall %e s, RSS %M KB" python -m finddel.cli refine $OUT/$NAME.extended.tsv --bam $BAM --ref $REF --min-identity $MI_ANALYSIS --threads $T $([ -s $OUT/$NAME.ins.fa ] && echo --ins-fasta $OUT/$NAME.ins.fa) $([ -s $OUT/$NAME.extended.fa ] && echo --ins-fasta $OUT/$NAME.extended.fa) --min-support $MS --reuse-pool $POOL ${LOWMEM:-} -o $OUT/$NAME.refined.tsv 2>&1 | grep -E "wall|^refine:" | sed 's/ -> .*//'
python -m finddel.cli vcf $OUT/$NAME.refined.tsv --ref $REF --bam $BAM --ins-fasta $OUT/$NAME.ins.fa --ins-fasta $OUT/$NAME.extended.fa $([ -s $OUT/$NAME.ins.fa.partner.fa ] && echo --ins-fasta $OUT/$NAME.ins.fa.partner.fa) --sample $NAME --min-support $MS ${VCF_POOL:-} --threads $T -o $OUT/$NAME.finddel.vcf 2>&1 | grep -E "wrote|dropped|circle test"
echo "final VCF by type / filter:"; grep -v '^#' $OUT/$NAME.finddel.vcf | awk -F'\t' '{match($8,/SVTYPE=[A-Z]+/); print substr($8,RSTART+7,RLENGTH-7), $7}' | sort | uniq -c
echo "done $(date)"
