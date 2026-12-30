#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH -J curated_findel
#SBATCH -t 16:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/curated_findel_%A_%a.out
# The complete Finddel pipeline on ONE (genome, sample) pair of the curated CPR round per array task (shuai 2026-11-06:
# six curated Saccharibacteria genomes as the references, the 30 RES metagenomes as the reads, identity 0.98 at the
# BAM AND at the analysis because the reads are other samples' strains of the population; long insertions from the
# own sample's pool first, then from the other samples' reads). One task = one row of $C/manifest.tsv
# (bench/curated_cpr_manifest.sh, the 11 batch columns). The pair's one-genome BAM ($C/bams/<gid>/<sample>/<gid>.nc.bam,
# scripts/run_batch_nc_map_slurm.sh: finddel map --secondary=no, identity 0.98, <= 300x) is linked into
# $RUN/<gid>/<sample>.nc.bam so bench/run_contig.sh writes its stage files to $RUN/<gid>/<sample>/ (NAME = the sample,
# so the VCF's sample column is the metagenome); --ref = the genome's own FASTA beside the BAM at every stage.
# Parameters: BAM identity 0.98, analysis identity 0.98 (MI_ANALYSIS; NOT the 0.995 of the batch run), min support 2,
# the sample's whole-read pool $C/pools/<sample>/pool (scripts/run_curated_pool_slurm.sh) for big-events / extend /
# refine / vcf. XS=<dir> (the cross-sample arm): FOREIGN_HITS=$XS/<gid>/foreign_hits, the batch screen of every
# sample's raw reads against the genome's tips (scripts/run_curated_xs_screen_slurm.sh); run_contig.sh passes
# --foreign-hits + --sample <sample> so the run skips its own sample's file; those reads extend, never vote (DESIGN
# "Cross-sample recruitment"); the VCF carries INFO CROSS_SAMPLE.
# A pair whose final VCF exists is skipped (a resubmitted array redoes only what is missing). The code is the run's
# frozen snapshot $RUN/.code (scripts/curated_submit.sh writes it once from the committed tree). No `timeout`
# anywhere; --mem from sbatch (128G: extend loads the pool index, <= 83 GB RSS measured on soil pools).
# Usage: sbatch --array=1-180%15 --qos standard_expand --mem 128G --export=ALL,RUN=<run dir>[,XS=<xs dir>] \
#          scripts/run_curated_finddel_slurm.sh [manifest.tsv]
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
C=${C:-/groups/banfield/projects/multienv/findel/curated_cpr}
MANIFEST=${1:-$C/manifest.tsv}
RUN=${RUN:?RUN=<run dir> ($C/runs/<tag>)}
POOLS=${POOLS:-$C/pools}
XS=${XS:-}
MI=0.98; MI_ANALYSIS=0.98; MS=${MS:-2}   # MS=1: every one-read junction kept (the source-sample VCFs of Sacchari/, shuai 2026-11-07)
T=${SLURM_CPUS_ON_NODE:-8}

SNAP=${SNAP:-$RUN/.code}
mkdir -p $(dirname $SNAP)
flock $SNAP.lock bash -c "[ -s $SNAP/finddel/cli.py ] || { mkdir -p $SNAP && git -C /home/shuaiw/Finddel archive HEAD | tar -x -C $SNAP && git -C /home/shuaiw/Finddel rev-parse --short HEAD > $SNAP/.sha; }; bash /home/shuaiw/Finddel/bench/snapshot_analyses.sh $SNAP"
export FINDDEL_ROOT=$SNAP
cd $SNAP

LINE=$(( ${SLURM_ARRAY_TASK_ID:-1} + 1 + ${OFFSET:-0} ))
ROW=$(sed -n "${LINE}p" "$MANIFEST")
[ -n "$ROW" ] || { echo "no row $LINE in $MANIFEST"; exit 0; }
IFS=$'\t' read -r CAT SAMPLE GID CTG LEN PHYLUM CLASS DEPTH_EST ASM READS GDIR <<< "$ROW"
REF=$GDIR/$GID.fa                 # the genome alone (written by the map wrapper), --ref of every stage
OUT=$RUN/$GID; mkdir -p $OUT
POOL=$POOLS/$SAMPLE/pool
FH=""; [ -n "$XS" ] && FH=$XS/$GID/foreign_hits
echo "code: $(cat $SNAP/.sha 2>/dev/null) frozen in $SNAP"
echo "start $(date) host $(hostname) cpus $T  $GID x $SAMPLE ($CTG, $LEN bp) identity $MI analysis $MI_ANALYSIS support $MS${FH:+ foreign hits $FH}"
echo "  ref  $REF"; echo "  bam  $GDIR/$GID.nc.bam"; echo "  pool $POOL"; echo "  out  $OUT/$SAMPLE"

# a run folder started before the rename holds <sample>.findel.vcf: either name means done
VCF=$(python -m finddel.naming vcf $OUT/$SAMPLE/$SAMPLE) || { echo "finddel.naming failed (no finddel package on this code path?)" >&2; exit 1; }
if [ -s "$VCF" ]; then echo "$GID x $SAMPLE: final VCF exists, skipping"; exit 0; fi
[ -s $GDIR/$GID.nc.bam.bai ] || { echo "ERROR: $GDIR/$GID.nc.bam(.bai) missing (scripts/run_batch_nc_map_slurm.sh on $MANIFEST first)"; exit 1; }
[ -s "$REF.fai" ] || { echo "ERROR: $REF.fai missing (the map wrapper writes the genome's FASTA beside the BAM)"; exit 1; }
[ -s $POOL/pool.fa.mmi ] || { echo "ERROR: no pool at $POOL (pool.fa.mmi; scripts/run_curated_pool_slurm.sh)"; exit 1; }
if [ -n "$FH" ]; then
  [ -d $FH ] && [ "$(ls $FH/*.fa 2>/dev/null | grep -vc "/$SAMPLE.fa$")" -gt 0 ] || { echo "ERROR: no foreign hits of other samples in $FH (scripts/run_curated_xs_screen_slurm.sh)"; exit 1; }
fi

# run_contig.sh writes to $(dirname $BAM)/$NAME: link the BAM as $RUN/<gid>/<sample>.nc.bam
BAM=$OUT/$SAMPLE.nc.bam
ln -sfn $GDIR/$GID.nc.bam $BAM && ln -sfn $GDIR/$GID.nc.bam.bai $BAM.bai
MI_ANALYSIS=$MI_ANALYSIS SAMPLE=$SAMPLE FOREIGN_HITS=${FH:-} bash bench/run_contig.sh $SAMPLE $CTG $REF $BAM $POOL $MI $MS $T 2>&1 | sed "s/^/[$GID x $SAMPLE] /"
rm -f $BAM $BAM.bai
mkdir -p $OUT/$SAMPLE
cp -f $GDIR/depth.tsv $OUT/$SAMPLE/depth.tsv 2>/dev/null
printf "genome_id\tsample\tcontig\tlength\tref_fa\tbam\tpool\tforeign_hits\tcode\tmin_identity\tanalysis_identity\tmin_support\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
  "$GID" "$SAMPLE" "$CTG" "$LEN" "$REF" "$GDIR/$GID.nc.bam" "$POOL" "${FH:--}" "$(cat $SNAP/.sha 2>/dev/null)" "$MI" "$MI_ANALYSIS" "$MS" > $OUT/$SAMPLE/run.tsv
VCF=$(python -m finddel.naming vcf $OUT/$SAMPLE/$SAMPLE) || { echo "finddel.naming failed (no finddel package on this code path?)" >&2; exit 1; }
if [ -s "$VCF" ]; then
  echo "done $(date): $(grep -vc '^#' $VCF) records"
else
  echo "done $(date): NO FINAL VCF for $GID x $SAMPLE"; exit 1
fi
