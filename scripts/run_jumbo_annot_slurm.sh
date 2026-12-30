#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 48G
#SBATCH -J jumbo_annot
#SBATCH -t 12:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/jumbo_annot_%A_%a.out
#SBATCH --exclude=node-48-256g-2,node-48-256g-3,node-48-256g-8,node-48-256g-9,node-48-256g-12,node-48-256g-13,node-48-256g-14,node-48-256g-18
# Annotate the InDel sequences >= 100 kb of ONE CPR / DPANN / Omnitrophota genome per array task: the jumbo-phage
# search (shuai 2026-11-23: "巨型噬菌体 x 超小宿主是个真正的空白，在我们的CPR DPANN Omnitrophota 中找是否有jumbo
# phage，在所有的大indel中找"). These records carry NO annotation from the batch runs: that scope was 10 kb to 100 kb
# (scripts/run_batch_annotate_slurm.sh maxlen=100000), and a jumbo phage (>= 200 kb) sits above it by definition.
#
# Input = the per-genome VCF that `bench/jumbo_phage_candidates.py build` writes (annot_in/<genome_id>/cand.vcf): one
# record per SEQUENCE of the candidate, with the assembled sequence inline in ALT, so `finddel annotate` reads it
# unchanged (it skips symbolic <INS> / <REP>, which is what the original VCFs hold for records this large). A removed
# segment is re-emitted as a DEL, cut from --ref by annotate itself. Nothing under batch/runs is written.
# No upper size cap here (that is the point); the 1.5 Mb "deletions" of a 3.5 Mb contig come along as their own rows
# and are expected to annotate as host genome (mechanism M192-M194), which is the control for the real candidates.
#
# The work directory is NODE-LOCAL (/tmp), not the data dir: on 2026-11-23 the first submission (job 127422) lost all
# 59 tasks because bakta died ~15 s in with "not enough values to unpack (expected 18, got 1)"
# (bakta/features/r_rna.py reading a cmscan --tblout line) while the SAME command on the login node finished, and the
# output directories created on /groups turned into directory entries whose inode was gone (`ls` lists them, `stat`
# says they do not exist, from the login node and from a compute node alike). bakta writes thousands of small files
# through its work and tmp dirs, so it is also several times faster on the local disk. Only the result tables and the
# small tool outputs are copied back; on a failure the tool logs are copied to <out>/failed_work/ for the next look.
# Code: the current repo (annotation is its own stage; the records come from runs 2026-11-05_a2a5675 /
# 2026-11-10_bcb4dd0 / 2026-11-13_3323e5a / 2026-11-21_55d7578, whose code differs only in the calling stages).
# Usage: sbatch --array=1-59%12 --qos standard_expand -c 24 scripts/run_jumbo_annot_slurm.sh [<jumbo dir>]
#   N = data rows of <jumbo dir>/manifest.tsv (row = task id + 1). A genome whose sv_annotation.profile.tsv exists
#   is skipped, so a resubmission of the same array finishes the rest.
#   Login node: SLURM_ARRAY_TASK_ID=<row> SLURM_CPUS_ON_NODE=4 bash scripts/run_jumbo_annot_slurm.sh [<dir>]
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
export PATH=/shared/software/bin:$PATH          # geNomad singularity wrapper
JD=${1:-/groups/banfield/projects/multienv/findel/jumbo_phage/2026-11-23}
MANIFEST=$JD/manifest.tsv
REPO=${FINDDEL_REPO:-/home/shuaiw/Finddel}; cd $REPO
T=${SLURM_CPUS_ON_NODE:-12}
LINE=$(( ${SLURM_ARRAY_TASK_ID:-1} + 1 ))
ROW=$(sed -n "${LINE}p" "$MANIFEST")
[ -n "$ROW" ] || { echo "no row $LINE in $MANIFEST"; exit 0; }
IFS=$'\t' read -r GID LINEAGE FORM SAMPLE NSEQ TOTBP VCF REF OUT <<< "$ROW"
echo "start $(date) host $(hostname) cpus $T  $GID ($LINEAGE $FORM, $NSEQ sequences, $TOTBP bp)"
[ -s "$VCF" ] || { echo "ERROR: no candidate VCF at $VCF"; exit 1; }
[ -s "$REF.fai" ] || { echo "ERROR: $REF.fai missing"; exit 1; }
if [ -s $OUT/sv_annotation.profile.tsv ]; then echo "$GID: annotation exists, skipping"; exit 0; fi

W=/tmp/jumbo_${SLURM_JOB_ID:-$$}_${SLURM_ARRAY_TASK_ID:-0}_$GID
trap 'rm -rf $W' EXIT
mkdir -p $W/work || { echo "ERROR: no node-local work dir $W"; exit 1; }
df -h /tmp | tail -1 | sed "s/^/[$GID] local disk /"

/usr/bin/time -f "$GID annotate wall %e s, RSS %M KB" \
  python -m finddel.cli annotate "$VCF" --ref $REF --workdir $W/work --threads $T \
    --genes-out $W/sv_genes.tsv -o $W/sv_annotation.tsv > $W/run.log 2>&1
RC=$?
grep -E "sequences to annotate|classes:|wall|rror" $W/run.log | sed "s/^/[$GID] /"

mkdir -p $OUT
cp -f $W/run.log $W/sv_annotation.tsv $W/sv_annotation.profile.tsv $W/sv_genes.tsv $OUT/ 2>/dev/null
mkdir -p $OUT/work
cp -f $W/work/sv_seqs.map.tsv $W/work/markers.domtbl $W/work/recombinases.tbl $OUT/work/ 2>/dev/null
STEM=$(python -m finddel.naming annot $W/work) || { echo "finddel.naming failed (no finddel package on this code path?)" >&2; exit 1; }   # the stem annotate gave this fresh folder (bakta / geNomad names derive from it)
for f in $W/work/bakta/$STEM.tsv $W/work/bakta/$STEM.gff3 $W/work/bakta/$STEM.faa \
         $W/work/genomad/${STEM}_summary/${STEM}_virus_summary.tsv \
         $W/work/genomad/${STEM}_summary/${STEM}_plasmid_summary.tsv \
         $W/work/genomad/${STEM}_find_proviruses/${STEM}_provirus.tsv; do
  [ -s "$f" ] && cp -f "$f" $OUT/work/ 2>/dev/null
done
if [ ! -s $OUT/sv_annotation.profile.tsv ]; then
  mkdir -p $OUT/failed_work                      # the tool logs that say WHY, kept for the next look
  cp -f $W/work/bakta/$STEM.log $OUT/failed_work/ 2>/dev/null
  find $W/work -maxdepth 3 -name "*.log" -o -maxdepth 3 -name "*.tblout" 2>/dev/null | head -20 | \
    while read f; do cp -f "$f" $OUT/failed_work/$(echo ${f#$W/work/} | tr '/' '_') 2>/dev/null; done
  echo "done $(date): NO PROFILE for $GID (rc $RC; logs in $OUT/failed_work)"; exit 1
fi
echo "done $(date)"
