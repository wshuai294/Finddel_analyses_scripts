#!/bin/bash
# Submit the run2 batch (shuai, 2026-09-22): for every sample with a non-empty contigs.txt (bench/select_run2_contigs.py:
# contigs with a GTDB phylum and >= 100 kb), one pool job, one contig array that depends on it, and one cleanup job that
# depends on the array. Login node: this script only reads small files and calls sbatch.
#   pool    scripts/run_run2_pool_slurm.sh <s>              (skipped when <root>/<s>/pool/pool.fa.mmi exists)
#   array   scripts/run_run2_contig_slurm.sh <s> [target]   --array=1-N%10
#   cleanup scripts/run_run2_cleanup_slurm.sh <s>           afterany:<array>
# No --qos flag and arrays throttled at %10 (shuai, 2026-09-23: submit under the default QOS, at most 10 running jobs).
# Samples whose QC'd reads exceed 6 GB gzipped (soils, ocean_1, cow_1, ...) go to the `memory` partition: their
# pool index is ~60 GB (susan's scale) and every array task loads it, which a 256 GB standard node cannot hold
# beside signals / refine. One frozen copy of the COMMITTED code per invocation (<root>/.code/<sha>) is shared by
# all jobs through SNAP; uncommitted changes under finddel/ are refused, because the jobs would not run them.
# Usage: [DRY=1] [TARGET=300] bash scripts/run2_submit.sh [sample ...]
set -uo pipefail
RUN2=${RUN2:-/home/shuaiw/borg/paper/run2}
ROOT=${ROOT:-/groups/banfield/projects/multienv/findel/results/run2}
TARGET=${TARGET:-300}; DRY=${DRY:-0}; CONC=${CONC:-10}
BIG_GZ=${BIG_GZ:-6000000000}; MAXARR=${MAXARR:-1000}
cd /home/shuaiw/Finddel
if [ -n "$(git status --short finddel/)" ]; then
  echo "uncommitted changes under finddel/ (the jobs run git archive HEAD, not the working tree): commit or stash first"; git status --short finddel/; exit 1
fi
SHA=$(git rev-parse --short HEAD)
SNAP=$ROOT/.code/$SHA
mkdir -p $(dirname $SNAP) /groups/banfield/projects/multienv/findel/logs
if [ "$DRY" != "1" ]; then
  flock $SNAP.lock bash -c "[ -s $SNAP/finddel/cli.py ] || { mkdir -p $SNAP && git archive HEAD | tar -x -C $SNAP && echo $SHA > $SNAP/.sha; }; bash /home/shuaiw/Finddel/bench/snapshot_analyses.sh $SNAP"
fi
export SNAP ROOT RUN2
echo "code $SHA frozen in $SNAP; target ${TARGET}x; $CONC concurrent tasks per array"

if [ $# -gt 0 ]; then SAMPLES="$*"; else SAMPLES=$(ls $ROOT | while read -r s; do [ -s $ROOT/$s/contigs.txt ] && echo $s; done); fi
JOBS=$ROOT/jobs.tsv
[ -s $JOBS ] || printf "date\tsha\tsample\tn_contigs\tpartition\tpool_job\tarray_job\tcleanup_job\n" > $JOBS
for s in $SAMPLES; do
  LIST=$ROOT/$s/contigs.txt
  # samples stopped on purpose (shuai, 2026-09-24: soil_2, asthma / infant trimmed to 10, cow_bioreactor_4/5) stay stopped
  [ -s $ROOT/stopped.tsv ] && awk -v s=$s 'NR>1 && $1==s{f=1} END{exit !f}' $ROOT/stopped.tsv && { echo "$s: listed in stopped.tsv, skipped"; continue; }
  [ -s $LIST ] || { echo "$s: no contigs.txt or empty, skipped"; continue; }
  N=$(grep -c . $LIST)
  MISSING=$(while read -r c; do [ -n "$c" ] && [ ! -s $ROOT/$s/phylum/$c/$c.finddel.vcf ] && [ ! -s $ROOT/$s/phylum/$c/$c.findel.vcf ] && echo $c; done < $LIST | wc -l)
  [ "$MISSING" -gt 0 ] || { echo "$s: all $N contigs have a final VCF, skipped"; continue; }
  FQ=$RUN2/$s/$s.hifi.qc.HR.fq.gz
  [ -s $FQ ] || { echo "$s: no reads at $FQ, skipped"; continue; }
  [ -s $RUN2/$s/$s.align.bam.bai ] || { echo "$s: no align.bam index, skipped"; continue; }
  GZ=$(stat -c %s $FQ)
  PART=standard; [ "$GZ" -gt "$BIG_GZ" ] && PART=memory
  if [ -s $ROOT/$s/pool/pool.fa.mmi ]; then
    POOLJ=existing; DEP=""
  else
    CMD="sbatch --parsable -p $PART --export=ALL,SNAP=$SNAP,ROOT=$ROOT,RUN2=$RUN2 scripts/run_run2_pool_slurm.sh $s"
    if [ "$DRY" = "1" ]; then echo "  $CMD"; POOLJ=DRY; else POOLJ=$(eval $CMD) || { echo "$s: pool sbatch failed"; continue; }; fi
    DEP="--dependency=afterok:$POOLJ"
  fi
  # SLURM caps the array INDEX at MaxArraySize - 1 (1000 here: soil_2 with 1,002 contigs was refused), so the list is
  # submitted in chunks of MAXARR tasks, each indexed 1..n with OFFSET = lines already covered (the contig wrapper adds
  # it to SLURM_ARRAY_TASK_ID); the cleanup job waits for every chunk.
  ARRJ=""; ok=1; lo=1
  while [ $lo -le $N ]; do
    hi=$((lo+MAXARR-1)); [ $hi -gt $N ] && hi=$N
    CMD="sbatch --parsable -p $PART --array=1-$((hi-lo+1))%$CONC $DEP --export=ALL,SNAP=$SNAP,ROOT=$ROOT,RUN2=$RUN2,OFFSET=$((lo-1)) scripts/run_run2_contig_slurm.sh $s $TARGET"
    if [ "$DRY" = "1" ]; then echo "  $CMD"; J=DRY; else J=$(eval $CMD) || { echo "$s: array sbatch failed for $lo-$hi"; ok=0; break; }; fi
    ARRJ=${ARRJ:+$ARRJ,}$J; lo=$((hi+1))
  done
  [ $ok -eq 1 ] || continue
  CMD="sbatch --parsable --dependency=afterany:${ARRJ//,/:} --export=ALL,ROOT=$ROOT scripts/run_run2_cleanup_slurm.sh $s"
  if [ "$DRY" = "1" ]; then echo "  $CMD"; CLJ=DRY; else CLJ=$(eval $CMD) || CLJ=failed; fi
  printf "%s\t%s\t%s\t%d\t%s\t%s\t%s\t%s\n" "$(date +%F_%T)" "$SHA" "$s" "$N" "$PART" "$POOLJ" "$ARRJ" "$CLJ" | tee -a $([ "$DRY" = "1" ] && echo /dev/null || echo $JOBS)
done
