#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH -J findel_r2ctg
#SBATCH -t 16:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/run2_ctg_%A_%a.out
# The complete Finddel pipeline on ONE run2 contig per array task (shuai, 2026-09-22: "批量跑一下其他的metagenome ...
# 选取有phylum注释的contig"). Adapted from scripts/run_susan_circular_slurm.sh with one difference decided in chat:
# the BAM is the sample's EXISTING pbmm2 alignment (/home/shuaiw/borg/paper/run2/<s>/<s>.align.bam, competitive, no
# secondaries, read-only), not a `finddel map` remap. The task extracts its contig's alignments, passes them through
# `finddel map-filter --min-identity 0.98` (the BAM cutoff susan's nc.bam had, so SPANNING / AF count reads >= 0.98
# only), drops the PacBio kinetics / methylation tags Finddel never reads, subsamples to TARGET x if deeper
# (samtools view -s hashes the read name, so split reads stay complete), runs bench/run_contig.sh at identity 0.98
# and min support 2 with `--ref` = the whole assembly, and deletes the temporary BAM (shuai: "可以不保留过滤bam";
# KEEP_BAM=1 keeps it for a review folder). A contig whose final VCF exists is skipped, so a resubmitted array
# only redoes what is missing.
# Usage: sbatch [-p memory] --array=1-N%10 scripts/run_run2_contig_slurm.sh <sample> [target=300]
#   N = lines of <root>/<sample>/contigs.txt (bench/select_run2_contigs.py: short names, longest first); with more than
#   1000 lines the driver submits several arrays and exports OFFSET (line = task id + OFFSET).
#   SNAP (exported by scripts/run2_submit.sh) = the frozen code directory; without it a per-array snapshot is made.
#   POOL_SOURCES=<tsv> / FOREIGN_HITS=<dir> (exported): cross-sample recruitment in extend (bench/run_contig.sh); unset by default.
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
SAMPLE=${1:?run2 sample name}; TARGET=${2:-300}
RUN2=${RUN2:-/home/shuaiw/borg/paper/run2}
ROOT=${ROOT:-/groups/banfield/projects/multienv/findel/results/run2}
MI=0.98; MS=2
# PacBio per-base kinetics, methylation, barcode and ZMW tags (pbmm2 carries them through): none is read by Finddel.
DROP_TAGS=MM,ML,fi,fp,ri,rn,ip,pw,sn,ac,bx,ec,fn,ma,np,rp,rq,we,ws,zm,qs,qe,bc,bq,cx,bl,bt,ql,qt,ls

SNAP=${SNAP:-$ROOT/.code/job_${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-local}}}
mkdir -p $(dirname $SNAP)
flock $SNAP.lock bash -c "[ -s $SNAP/finddel/cli.py ] || { mkdir -p $SNAP && git -C /home/shuaiw/Finddel archive HEAD | tar -x -C $SNAP; }; bash /home/shuaiw/Finddel/bench/snapshot_analyses.sh $SNAP"
export FINDDEL_ROOT=$SNAP
cd $SNAP

REF=$RUN2/$SAMPLE/$SAMPLE.hifiasm.p_ctg.rename.fa
ALIGN=$RUN2/$SAMPLE/$SAMPLE.align.bam
POOL=$ROOT/$SAMPLE/pool
LIST=$ROOT/$SAMPLE/contigs.txt
OUT=$ROOT/$SAMPLE/phylum; mkdir -p $OUT
T=${THREADS:-${SLURM_CPUS_ON_NODE:-32}}   # THREADS: local runs (bench/run_isolates_local.sh)

IDX=$(( ${SLURM_ARRAY_TASK_ID:-1} + ${OFFSET:-0} ))   # OFFSET: scripts/run2_submit.sh chunks lists longer than the array index cap
C=$(sed -n "${IDX}p" "$LIST")
[ -n "$C" ] || { echo "no entry $IDX in $LIST"; exit 0; }
CTG=${SAMPLE}_$C; NAME=$C
echo "code: $(cat $SNAP/.sha 2>/dev/null || git -C /home/shuaiw/Finddel rev-parse --short HEAD) frozen in $SNAP"
echo "start $(date) host $(hostname) cpus $T sample $SAMPLE contig $CTG target ${TARGET}x out $OUT"
echo "  ref $REF"; echo "  align $ALIGN"; echo "  pool $POOL"
VCF=$(python -m finddel.naming vcf $OUT/$NAME/$NAME) || { echo "finddel.naming failed (no finddel package on this code path?)" >&2; exit 1; }
if [ -s "$VCF" ]; then echo "$C: final VCF exists, skipping"; exit 0; fi
if [ -e $OUT/$NAME/SKIP_LOWDEPTH ]; then echo "$C: SKIP_LOWDEPTH, skipping"; exit 0; fi
# POOL_LOW_MEM=1 (run locally under the user cgroup cap, 2026-10-08): pool.fa only, no whole-pool index;
# bench/run_contig.sh reads POOL_LOW_MEM / NO_VCF_POOL itself.
if [ -n "${POOL_LOW_MEM:-}" ]; then
  [ -s $POOL/pool.fa ] && [ -s $POOL/pool.fa.fai ] || { echo "no low-mem pool at $POOL (pool.fa + .fai)"; exit 1; }
else
  [ -s $POOL/pool.fa.mmi ] || { echo "no pool at $POOL (run scripts/run_run2_pool_slurm.sh $SAMPLE first)"; exit 1; }
fi
[ -s $REF.fai ] || { echo "no $REF.fai"; exit 1; }

# 1. the contig's alignments, identity-filtered, without the kinetics tags. map-filter groups records by read name
#    only to apply its secondary rule; this BAM has no secondaries, so coordinate order is fine and stays sorted.
BAM=$OUT/$NAME.bam
samtools view -h -@ $T $ALIGN $CTG \
  | python -m finddel.cli map-filter --min-identity $MI \
  | samtools view -b -@ $T -x $DROP_TAGS -o $BAM - \
  && samtools index -@ $T $BAM || { echo "$C: BAM extraction failed"; exit 1; }
echo "filtered BAM $(ls -la $BAM | awk '{printf "%.2f GB", $5/1e9}'), $(samtools view -c $BAM) alignments"

# 2. subsample to TARGET x if deeper (samtools coverage meandepth of the FILTERED BAM)
read -r LEN DEPTH <<< "$(samtools coverage -r $CTG $BAM | awk 'NR==2{printf "%d %.0f", $3-$2+1, $7}')"
USE=$BAM
if [ "$DEPTH" -gt "$TARGET" ]; then
  FRAC=$(awk -v t=$TARGET -v d=$DEPTH 'BEGIN{printf "%.4f", t/d}')
  USE=$OUT/$NAME.${TARGET}x.bam
  echo "subsampling $C from ${DEPTH}x to ${TARGET}x (fraction $FRAC)"
  samtools view -@ $T -b -s $FRAC $BAM > $USE && samtools index -@ $T $USE
else
  echo "$C mean depth ${DEPTH}x over ${LEN} bp, using the whole filtered BAM"
fi
USED=$(samtools coverage -r $CTG $USE | awk 'NR==2{printf "%.1f", $7}')
# MIN_DEPTH (default 0 = no gate; bench/run_isolates_local.sh sets 10, shuai 2026-10-08 "只看深度大于10的"): a contig
# whose filtered depth is not above it is not run; depth.tsv + SKIP_LOWDEPTH record why it has no VCF.
if awk -v d=$DEPTH -v m=${MIN_DEPTH:-0} 'BEGIN{exit !(d <= m && m > 0)}'; then
  mkdir -p $OUT/$NAME
  printf "contig\tlength\tdepth_full\tdepth_used\tsubsampled\n%s\t%s\t%s\t%s\tno\n" "$C" "$LEN" "$DEPTH" "$USED" > $OUT/$NAME/depth.tsv
  echo "filtered depth ${DEPTH}x <= ${MIN_DEPTH}x" > $OUT/$NAME/SKIP_LOWDEPTH
  rm -f $OUT/$NAME.bam $OUT/$NAME.bam.bai $OUT/$NAME.${TARGET}x.bam $OUT/$NAME.${TARGET}x.bam.bai
  echo "$C: filtered depth ${DEPTH}x <= MIN_DEPTH ${MIN_DEPTH}x, skipped"; exit 0
fi

# 3. the pipeline; run_contig.sh writes to $(dirname $USE)/$NAME = $OUT/$NAME
# cross-sample recruitment (default unset): POOL_SOURCES / FOREIGN_HITS / XS_ITERATIONS pass through to run_contig.sh's
# extend stage, the own sample named by this task's SAMPLE
XS_SAMPLE=$SAMPLE bash bench/run_contig.sh $NAME $CTG $REF $USE $POOL $MI $MS $T 2>&1 | sed "s/^/[$C] /"
mkdir -p $OUT/$NAME
printf "contig\tlength\tdepth_full\tdepth_used\tsubsampled\n%s\t%s\t%s\t%s\t%s\n" \
  "$C" "$LEN" "$DEPTH" "$USED" "$([ "$USE" = "$BAM" ] && echo no || echo yes)" > $OUT/$NAME/depth.tsv

# 4. the temporary BAMs
if [ "${KEEP_BAM:-0}" = "1" ]; then echo "keeping $BAM"; else rm -f $OUT/$NAME.bam $OUT/$NAME.bam.bai $OUT/$NAME.${TARGET}x.bam $OUT/$NAME.${TARGET}x.bam.bai; fi
VCF=$(python -m finddel.naming vcf $OUT/$NAME/$NAME) || { echo "finddel.naming failed (no finddel package on this code path?)" >&2; exit 1; }
[ -s "$VCF" ] && echo "done $(date): $(grep -vc '^#' $VCF) records" || { echo "done $(date): NO FINAL VCF"; exit 1; }
