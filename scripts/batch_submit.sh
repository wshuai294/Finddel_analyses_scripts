#!/bin/bash
# Submit one versioned Finddel run over the batch dataset (shuai, 2026-11-04: "在这些genome上跑一下finddel，顺序CPR DPANN
# 然后human。结果文件夹加上今日的版本标签，大概率finddel后面还需要迭代更新"). Login node: this script reads small
# files, makes symlinks and calls sbatch; the work is scripts/run_run2_pool_slurm.sh (one whole-read pool per sample,
# kept under batch/pools/<sample>/pool across versions) and scripts/run_batch_finddel_slurm.sh (one array task per
# genome). Results go to batch/runs/<tag>/<category>/<genome_id>/ with the code frozen once in batch/runs/<tag>/.code.
#   order   CPR array waits for its pools (afterok); DPANN waits for its pools and for the CPR array (afterany);
#           a category longer than CHUNK rows (human) is submitted in chunks (the QOS submit cap is 200 tasks per user;
#           the driver waits for room), all chunks after the DPANN array and side by side (the QOS caps running jobs
#           at 20 anyway); every array %20 --qos standard_expand.
#   pools   susan / susan2 reuse the existing pools (results/susan/extend_test/pool, results/susan2_nc/pool) by symlink;
#           every other sample gets a pool job (--mem 20x the fastq.gz size, min 32G; skipped when pool.fa.mmi exists).
#           No upper cap (the 400G cap OOM-killed humangut_1, 48 GB gz, peak 605 GB, 2026-11-16): peak / fastq.gz is
#           12-21.5x over the 40 pools > 5 GB gz (pool build = index build, 4.3-8.0x pool.fa); the standard partition
#           holds the 1.5 / 3 TB nodes and 12 CPUs may ask 3000G (MaxMemPerCPU 250G); above that the call stops (exit 1) before the category's arrays; pool jobs it already submitted keep running.
#   memory  arrays: 128G per task where the pools are soil / CoronaMine scale (CPR, DPANN: extend loads a ~60 GB
#           index, 89 GB RSS measured), 64G for human (pool index <= ~20 GB); ARRAY_MEM_<CAT> overrides. A category
#           whose largest pool needs more (pool_mem: 1.6x the index, estimated from the fastq.gz before the pool exists)
#           gets that instead: coral_1's 138 GB index (99 Gb of reads) was OOM-killed at 128G on 2026-11-14.
# Usage: [DRY=1] [POOLS_ONLY=1] [AFTER=<jobids>] [START=<rows>] [CHUNK=60] bash scripts/batch_submit.sh <tag> [category ...]   (default: CPR DPANN human)
#   START=<n> skips the first n rows of the (single) category named: resume after an interrupted driver (see jobs.tsv).
#   POOLS_ONLY=1 submits only the missing pool jobs (to start them early); the later call finds them queued and depends on them.
#   The tag names the results folder (e.g. 2026-11-04_<sha>); uncommitted changes under finddel/ or bench/ are refused
#   because the jobs run `git archive HEAD`. The driver then waits for every job and prints the counts; keep it in a
#   background shell and watch its log.
set -uo pipefail
TAG=${1:?tag (results folder name, e.g. 2026-11-04_<sha>)}; shift
CATS=${*:-"CPR DPANN human"}
B=${BATCH:-/groups/banfield/projects/multienv/findel/batch}
R=/groups/banfield/projects/multienv/findel/results
RUN=$B/runs/$TAG; POOLS=$B/pools; LOGS=/groups/banfield/projects/multienv/findel/logs
DRY=${DRY:-0}; CHUNK=${CHUNK:-60}; LIMIT=200; CONC=${CONC:-20}   # CONC=<n>: array throttle (a window keeps <= 15 jobs running)
QOS="--qos standard_expand"; EXCL="--exclude=node-48-256g-18"
cd "$(cd "$(dirname "$0")/.." && pwd)"          # the repo (or worktree) this script lives in: its HEAD is the run's code
if [ "$DRY" != "1" ] && [ -n "$(git status --short finddel/ bench/)" ]; then
  echo "uncommitted changes under finddel/ or bench/ (the jobs run git archive HEAD): commit or stash first"; git status --short finddel/ bench/; exit 1
fi
SHA=$(git rev-parse --short HEAD)
SNAP=$RUN/.code
mkdir -p $RUN $POOLS $LOGS
if [ "$DRY" != "1" ]; then
  TREES=$(git rev-parse HEAD:finddel HEAD:bench | paste -sd' ')     # the code the jobs run; scripts/ and docs/ commits do not change it
  flock $SNAP.lock bash -c "[ -s $SNAP/finddel/cli.py ] || { mkdir -p $SNAP && git archive HEAD | tar -x -C $SNAP && echo $SHA > $SNAP/.sha && echo '$TREES' > $SNAP/.trees; }; bash /home/shuaiw/Finddel/bench/snapshot_analyses.sh $SNAP"
  [ "$(cat $SNAP/.trees 2>/dev/null || echo none)" = "$TREES" ] || { echo "$SNAP holds code $(cat $SNAP/.sha) whose finddel/ + bench/ differ from HEAD $SHA: a run folder is one code version, use a new tag"; exit 1; }
fi
JOBS=$RUN/jobs.tsv
[ -s $JOBS ] || printf "date\tkind\tcategory\tsample_or_rows\tjob\ttasks\tmem\tdependency\n" > $JOBS
[ -s $RUN/README.md ] || cat > $RUN/README.md <<EOF
# Finddel batch run $TAG

Code: Finddel commit $SHA (frozen in .code/, git tag batch/${TAG%%_*}); submitted $(date '+%F %T') by scripts/batch_submit.sh.
Inputs: $B/<category>/manifest.tsv, genomes/<genome_id>/<genome_id>.nc.bam (identity 0.98, <= 300x), pools $POOLS/<sample>/pool.
Parameters: one \`finddel run\` per genome (scripts/run_batch_finddel_slurm.sh; bench/run_contig.sh's stage options) at
BAM identity 0.98, analysis identity 0.995, min support 2, --ref = the genome's own FASTA (one-genome mapping,
2026-11-04), big-events / extend / refine / vcf on the whole-pool index, loaded once per genome, vcf with the circle
test. Order CPR -> DPANN -> human.
Layout: <category>/<genome_id>/<genome_id>.finddel.vcf (final), .finddel.prelim.vcf, .signals.tsv, .candidates.tsv
(.big1k.tsv in runs before 2026-12-07), .extended.tsv, .refined.tsv, *.fa, logs/<stage>.log, depth.tsv (the BAM's
depth_full / depth_used), run.tsv (inputs + code).
Jobs: jobs.tsv; SLURM logs $LOGS/batchrun_<job>_<task>.out, run2_pool_<job>.out.
EOF
echo "run $RUN, code $SHA, categories: $CATS"

# existing pools by symlink (same read sets: susan pool 14,615,537 reads = the count the CPR map logs saw)
for s_p in susan:$R/susan/extend_test/pool susan2:$R/susan2_nc/pool; do
  s=${s_p%%:*}; p=${s_p##*:}
  if [ -s $p/pool.fa.mmi ] && [ ! -e $POOLS/$s/pool ]; then mkdir -p $POOLS/$s && ln -sfn $p $POOLS/$s/pool && echo "pool $s -> $p (link)"; fi
done

submitted() { squeue -u shuaiw -h -r $QOS | wc -l; }
declare -A POOLJOB            # sample -> pool job id (this invocation; a soil sample is shared by CPR and DPANN)
pool_job() {                  # pool_job <sample> <reads_fq>: submit the pool job once; PJ_OUT = its id ("" when the pool exists)
  local s=$1 fq=$2 gz mem j
  PJ_OUT=""
  [ -s $POOLS/$s/pool/pool.fa.mmi ] && return
  [ -n "${POOLJOB[$s]:-}" ] && { PJ_OUT=${POOLJOB[$s]}; return; }
  j=$(squeue -u shuaiw -h -n batchpool_$s -o %i | head -1)        # already queued (POOLS_ONLY=1 earlier, or a resubmission)
  [ -n "$j" ] && { POOLJOB[$s]=$j; PJ_OUT=$j; echo "pool $s: job $j already queued"; return; }
  gz=$(stat -L -c %s $fq); mem=$(( gz * 20 / 1000000000 )); [ $mem -lt 32 ] && mem=32
  [ $mem -gt 2900 ] && { echo "pool $s: ${mem}G (20x $(( gz / 1000000000 )) GB gz) exceeds the largest node (3 TB): build this pool by hand on -p high-memory first, nothing submitted"; exit 1; }
  if [ "$DRY" = "1" ]; then j=DRY_pool_$s; else
    # a refused pool sbatch (the 200-job submit cap) is retried: returning without a job let the array start with no
    # dependency on this pool and every task of the sample fail at "no pool" (sludge_wwtp slu2 / slu3, 2026-11-15)
    until j=$(sbatch --parsable -p standard -c 12 --mem ${mem}G $QOS $EXCL -J batchpool_$s \
          --export=ALL,SNAP=$SNAP,ROOT=$POOLS,FQ=$fq scripts/run_run2_pool_slurm.sh $s); do
      echo "$(date '+%T') pool sbatch refused for $s, retrying in 5 min"; sleep 300
    done
  fi
  POOLJOB[$s]=$j; PJ_OUT=$j
  printf "%s\tpool\t-\t%s\t%s\t1\t%sG\t-\n" "$(date '+%F_%T')" "$s" "$j" "$mem" >> $JOBS
  echo "$(date '+%T') pool $s ($(( gz / 1000000000 )) GB gz) -> job $j, ${mem}G"
}
pool_mem() {                  # pool_mem <sample> <reads_fq>: GB a Finddel task needs to hold this sample's pool index
  local s=$1 fq=$2 idx
  if [ -s $POOLS/$s/pool/pool.fa.mmi ]; then idx=$(stat -L -c %s $POOLS/$s/pool/pool.fa.mmi)
  else idx=$(( $(stat -L -c %s $fq) * 9 / 2 )); fi       # the index is 4.0-4.4x the reads' fastq.gz (11 pools, 2026-11-14)
  echo $(( idx * 8 / 5 / 1000000000 + 8 ))               # peak RSS (big-events, extend, refine) = 1.25-1.50x the index (16 pools)
}
held_ids() {                  # held_ids <id:id...> [ok]: the ids SLURM still holds. A job leaves slurmctld MinJobAge (300 s)
  local out="" i st           # after it ends, and sbatch then refuses any dependency on it ("Job dependency problem": the
  for i in ${1//:/ }; do      # Madison chunk 61-108 retried 64 times after its pools had ended, 2026-11-15). With ok, a job
    st=$(sacct -j $i -X -n -o State%24 2>/dev/null | awk '{print $1}' | sort -u | paste -sd' ')   # no longer held must have
    if [ -z "$st" ] || echo " $st " | grep -qE " (PENDING|RUNNING|REQUEUED|SUSPENDED|CONFIGURING|COMPLETING|RESIZING) "; then
      out=${out:+$out:}$i                                                                       # COMPLETED (afterok)
    elif [ "${2:-}" = ok ] && [ "$st" != COMPLETED ]; then echo "$i ended $st"; return 1; fi
  done
  echo "$out"
}

MINE=""                      # job ids of this call (pools + arrays); the final wait watches only these
PREV=${AFTER:-}               # the array(s) the first category waits for (AFTER=<jobid[:jobid]>: arrays of an earlier call of the
                              # same run, so a later call keeps the CPR -> DPANN -> human order); then the previous category's arrays
for CAT in $CATS; do
  MAN=$B/$CAT/manifest.tsv
  [ -s $MAN ] || { echo "$CAT: no manifest at $MAN, skipped"; continue; }
  N=$(( $(wc -l < $MAN) - 1 ))
  case $CAT in human) MEM=${ARRAY_MEM_human:-64G} ;; *) MEM=$(eval echo \${ARRAY_MEM_$CAT:-128G}) ;; esac
  # pools of this category's samples (one job per sample, shared by every genome of the sample)
  PJ=""; NEED=0
  while IFS=$'\t' read -r s fq; do
    pool_job $s $fq; [ -n "$PJ_OUT" ] && PJ=${PJ:+$PJ:}$PJ_OUT
    m=$(pool_mem $s $fq); [ $m -gt $NEED ] && NEED=$m
  done < <(awk -F'\t' 'NR>1{print $2"\t"$10}' $MAN | sort -u)
  # a task holds its sample's whole pool index: the largest pool of the category sets the array's memory (an
  # ARRAY_MEM_<CAT> given by hand wins)
  if [ -z "$(eval echo \${ARRAY_MEM_$CAT:-})" ] && [ $NEED -gt ${MEM%G} ]; then
    # no cap below the largest node: a capped task OOMs on the pool index (the pool job's 400G cap, 2026-11-16)
    [ $NEED -gt 2900 ] && { echo "$CAT: a task needs ${NEED}G (largest pool index x 1.6), more than the largest node: arrays not submitted"; exit 1; }
    MEM=${NEED}G; echo "$CAT: largest pool needs ${NEED}G per task"
  fi
  [ "${POOLS_ONLY:-0}" = "1" ] && continue      # POOLS_ONLY=1: submit the pools now, the arrays with a later call (same tag)
  # chunks of one category run side by side (the QOS caps running jobs at 20 anyway); the next category waits for all
  OFF=${START:-0}; CATJ=""          # START=<rows already submitted>: resume a category after an interrupted driver
  while [ $OFF -lt $N ]; do
    SIZE=$(( N - OFF < CHUNK ? N - OFF : CHUNK ))
    DEP=""; [ -n "$PJ" ] && DEP="afterok:$PJ"; [ -n "$PREV" ] && DEP="${DEP:+$DEP,}afterany:$PREV"
    if [ "$DRY" != "1" ]; then
      while [ $(( LIMIT - $(submitted) )) -lt $SIZE ]; do sleep 180; done
      # the wait for room can outlast the jobs this chunk depends on, and sbatch refuses a dependency on a job SLURM
      # has forgotten: keep only the ids still held, a pool that ended other than COMPLETED stops the category
      OK=$(held_ids "$PJ" ok) || { echo "$(date '+%T') $CAT rows $((OFF+1))-$((OFF+SIZE)) NOT submitted: pool job $OK"; break; }
      ANY=$(held_ids "$PREV")
      DEP=""; [ -n "$OK" ] && DEP="afterok:$OK"; [ -n "$ANY" ] && DEP="${DEP:+$DEP,}afterany:$ANY"
      J=$(sbatch --parsable --array=1-${SIZE}%$CONC $QOS $EXCL --mem $MEM -J batchrun_$CAT ${DEP:+--dependency=$DEP} \
            --export=ALL,RUN=$RUN,SNAP=$SNAP,OFFSET=$OFF,POOLS=$POOLS scripts/run_batch_finddel_slurm.sh $MAN) \
        || { echo "$(date '+%T') sbatch refused $CAT rows $((OFF+1))-$((OFF+SIZE)), retrying in 5 min"; sleep 300; continue; }
    else J=DRY_${CAT}_$OFF; fi
    echo "$(date '+%T') $CAT rows $((OFF+1))-$((OFF+SIZE)) -> job $J ($MEM, dependency ${DEP:-none})"
    printf "%s\tarray\t%s\t%s-%s\t%s\t%s\t%s\t%s\n" "$(date '+%F_%T')" "$CAT" "$((OFF+1))" "$((OFF+SIZE))" "$J" "$SIZE" "$MEM" "${DEP:-none}" >> $JOBS
    CATJ=${CATJ:+$CATJ:}$J; OFF=$((OFF+SIZE)); [ "$DRY" = "1" ] || sleep 20
  done
  MINE="$MINE ${CATJ//:/ }"
  [ -n "$CATJ" ] && PREV=$CATJ
done
[ "$DRY" = "1" ] && { echo "dry run, nothing submitted"; exit 0; }
[ "${POOLS_ONLY:-0}" = "1" ] && { echo "pools submitted; rerun without POOLS_ONLY for the arrays (queued pool jobs are reused as dependencies)"; exit 0; }

# Wait for THIS call's jobs only (its pool jobs and arrays, by id). Counting every batchpool / batchrun job of the
# user made concurrent calls wait for each other: the public chain runs one call per environment, and sludge's
# annotation stayed blocked behind the cheese_rind / lichen / pig_gut arrays after its own 28 tasks had finished.
MINE="$MINE ${POOLJOB[*]:-}"
echo "$(date '+%F %T') all arrays submitted; waiting for this call's jobs:$MINE"
while :; do
  Q=$(squeue -u shuaiw -h -o "%F %i %j %r") || { sleep 120; continue; }    # a failed squeue must not read as "no job"
  left=$(echo "$Q" | awk -v ids="$MINE" 'BEGIN{n=split(ids,a," "); for(i=1;i<=n;i++) m[a[i]]=1} ($1 in m)')
  [ -z "$left" ] && break
  echo "$left" | grep -q "DependencyNeverSatisfied" \
    && { echo "$(date '+%T') WARNING: a job will never start (a pool job failed?):"; echo "$left" | grep DependencyNeverSatisfied; }
  sleep 300
done
echo "$(date '+%F %T') all jobs finished"
for CAT in $CATS; do
  [ -s $B/$CAT/manifest.tsv ] || continue
  n=$(( $(wc -l < $B/$CAT/manifest.tsv) - 1 )); v=$(ls $RUN/$CAT/*/*.finddel.vcf $RUN/$CAT/*/*.findel.vcf 2>/dev/null | wc -l)
  echo "$CAT: $v / $n final VCFs, $(du -sh $RUN/$CAT 2>/dev/null | cut -f1)"
done
echo "failures (NO FINAL VCF / ERROR / Traceback):"
grep -l "NO FINAL VCF\|ERROR\|Traceback" $(awk -F'\t' '$2=="array"{print "'$LOGS'/batchrun_"$5"_*.out"}' $JOBS) 2>/dev/null | head -40
