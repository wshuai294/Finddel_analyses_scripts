#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH -J findel_batchrun
#SBATCH -t 16:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/batchrun_%A_%a.out
# The complete Finddel pipeline on ONE genome of the batch dataset per array task (shuai, 2026-11-04: "在这些genome上
# 跑一下finddel，顺序CPR DPANN 然后human。结果文件夹加上今日的版本标签"). One task = one row of a category manifest
# (bench/batch_select_genomes.py). The stages are ONE `finddel run` (finddel/pipeline.py; since 2026-12-07, before:
# bench/run_contig.sh, one process per stage) on the genome's non-competitive BAM (scripts/run_batch_nc_map_slurm.sh:
# finddel map at identity 0.98, <= 300x; `--bam`, so no map stage and no raw reads) and the sample's whole-read pool
# $POOLS/<sample>/pool (scripts/run_run2_pool_slurm.sh with ROOT=$POOLS; kept across versions; `--pool`): the run loads
# the pool index ONCE and big-events, extend, refine and vcf are forks of the process that holds it (three index loads
# of 40-400 s each less per genome; DESIGN "Where the time goes, and the speed round"). The stage options are those
# of bench/run_contig.sh: --ref = the genome's own FASTA genomes/<genome_id>/<genome_id>.fa (DESIGN "One-genome
# non-competitive mapping", 2026-11-04; the manifest's ref_fa, the whole assembly, is the FASTA it was cut from; it
# holds the one contig of the manifest row, checked below, so signals needs no contig list), BAM identity 0.98,
# analysis identity 0.995, min support 2, min size 50 (MINSIZE). Around the run, as before: `finddel repeats` (Red,
# information only) and the interim VCF of big-events' own rows (.finddel.prelim.vcf, written after the run now).
# Files in $RUN/<category>/<genome_id>/: those of `finddel run` (README "Output files"), so big-events' table is
# <genome_id>.candidates.tsv (was .big1k.tsv) and the stage logs are logs/<stage>.log (were bigevents.log, extend.log,
# the rest in the SLURM log), each headed by the stage's exact command. A stage's workers write to its log, never to
# this script's pipe. The switches of bench/run_contig.sh that `finddel run` does not carry (NONCOMP, POOL_LOW_MEM,
# NO_VCF_POOL, POOL_SOURCES, FOREIGN_HITS) are refused, not ignored: such a run takes bench/run_contig.sh
# (scripts/run_curated_finddel_slurm.sh for the cross-sample arms).
# A genome whose final VCF exists is skipped, so a resubmitted array redoes only what is missing. The code is the run's
# frozen snapshot $RUN/.code (scripts/batch_submit.sh writes it once from the committed tree and tags the commit);
# without it a per-array snapshot is made. No `timeout` anywhere: SLURM owns the walltime; --mem comes from sbatch
# (the driver gives 128G where the pool is soil / CoronaMine scale, 64G for human: extend loads the pool index).
# Usage: sbatch --array=1-N%20 --qos standard_expand --mem <M> --export=ALL,RUN=<run dir>[,OFFSET=k] \
#          scripts/run_batch_finddel_slurm.sh <category>/manifest.tsv
#   N = data rows of the manifest (row = task id + 1 + OFFSET); RUN = /groups/.../finddel/batch/runs/<tag>.
#   Manifest columns: category sample genome_id contig length phylum classification depth_est ref_fa reads_fq out_dir
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
MANIFEST=${1:?manifest.tsv}
B=${BATCH:-/groups/banfield/projects/multienv/findel/batch}
RUN=${RUN:?RUN=<run dir> (batch/runs/<tag>)}
POOLS=${POOLS:-$B/pools}
MI=0.98; MI_ANALYSIS=0.995; MS=${MS:-2}     # MS=1 in the environment: single-read records too (manual review runs)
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
REF=$GDIR/$GID.fa                 # the genome alone (cut from $ASM by the map wrapper), --ref of every stage
OUT=$RUN/$CAT; mkdir -p $OUT
POOL=$POOLS/$SAMPLE/pool
echo "code: $(cat $SNAP/.sha 2>/dev/null) frozen in $SNAP"
echo "start $(date) host $(hostname) cpus $T  $CAT $SAMPLE $GID ($CTG, $LEN bp, $PHYLUM) identity $MI analysis $MI_ANALYSIS support $MS"
echo "  ref  $REF (cut from $ASM)"; echo "  bam  $GDIR/$GID.nc.bam"; echo "  pool $POOL"; echo "  out  $OUT/$GID"

# a run folder started before the rename holds <gid>.findel.vcf: either name means done
VCF=$(python -m finddel.naming vcf $OUT/$GID/$GID) || { echo "finddel.naming failed (no finddel package on this code path?)" >&2; exit 1; }
if [ -s "$VCF" ]; then echo "$GID: final VCF exists, skipping"; exit 0; fi
[ -s $GDIR/$GID.nc.bam.bai ] || { echo "ERROR: $GDIR/$GID.nc.bam(.bai) missing (run scripts/run_batch_nc_map_slurm.sh first)"; exit 1; }
[ -s "$REF.fai" ] || { echo "ERROR: $REF.fai missing (the map wrapper writes the genome's FASTA beside the BAM)"; exit 1; }
[ -s $POOL/pool.fa.mmi ] || { echo "ERROR: no pool at $POOL (pool.fa.mmi; scripts/run_run2_pool_slurm.sh with ROOT=$POOLS FQ=$READS)"; exit 1; }

for v in NONCOMP POOL_LOW_MEM NO_VCF_POOL POOL_SOURCES FOREIGN_HITS; do
  [ -z "${!v:-}" ] || { echo "ERROR: $v is set: a switch of bench/run_contig.sh that finddel run does not carry (header)"; exit 1; }
done
[ "$(cut -f1 $REF.fai)" = "$CTG" ] || { echo "ERROR: $REF does not hold exactly the contig $CTG of the manifest row"; exit 1; }
BAM=$GDIR/$GID.nc.bam
D=$OUT/$GID; mkdir -p $D
TIME=${TIME_BIN:-/usr/bin/time}
{
  $TIME -f "repeats wall %e s, RSS %M KB" python -m finddel.cli repeats $REF --contig $CTG --threads $T -o $D/$GID.repeats.tsv 2>&1 | grep -E "wall|features|^\s"
  $TIME -f "run wall %e s, RSS %M KB (the process that holds the pool index)" python -m finddel.cli run -r $REF -b $BAM -p $POOL -o $D -s $GID -t $T \
    --min-identity $MI --analysis-identity $MI_ANALYSIS --min-support $MS --min-size ${MINSIZE:-50} 2>&1
  echo "finddel run exit $?"
  # what the stage logs say of the pool, the walks and the records (the logs themselves: $D/logs)
  grep -hE "candidate rows" $D/logs/big-events.log 2>/dev/null
  grep -hE "pool:|extend total|cross-sample|foreign hits" $D/logs/extend.log 2>/dev/null
  grep -hE "^refine:" $D/logs/refine.log 2>/dev/null | sed 's/ -> .*//'
  grep -hE "wrote|dropped|circle test" $D/logs/vcf.log 2>/dev/null
  if [ -s $D/$GID.candidates.tsv ]; then      # the interim VCF: big-events' rows before any walk (also of a run that failed later)
    python -m finddel.cli vcf $D/$GID.candidates.tsv --ref $REF --bam $BAM --ins-fasta $D/$GID.ins.fa --sample $GID --min-support $MS -o $D/$GID.finddel.prelim.vcf 2>&1 | grep -E "wrote|dropped"
  fi
} | sed "s/^/[$GID] /"
cp -f $GDIR/depth.tsv $OUT/$GID/depth.tsv 2>/dev/null
printf "category\tsample\tgenome_id\tcontig\tlength\tphylum\tclassification\tref_fa\tassembly\tbam\tpool\tcode\tmin_identity\tanalysis_identity\tmin_support\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
  "$CAT" "$SAMPLE" "$GID" "$CTG" "$LEN" "$PHYLUM" "$CLASS" "$REF" "$ASM" "$GDIR/$GID.nc.bam" "$POOL" "$(cat $SNAP/.sha 2>/dev/null)" "$MI" "$MI_ANALYSIS" "$MS" > $OUT/$GID/run.tsv
VCF=$(python -m finddel.naming vcf $OUT/$GID/$GID) || { echo "finddel.naming failed (no finddel package on this code path?)" >&2; exit 1; }   # the pipeline has written the new name by now
if [ -s "$VCF" ]; then
  echo "done $(date): $(grep -vc '^#' $VCF) records"
else
  echo "done $(date): NO FINAL VCF for $GID"; exit 1
fi
