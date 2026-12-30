#!/bin/bash
# Submit the curated CPR round (shuai 2026-11-06: six curated Saccharibacteria genomes x 30 RES metagenomes, one-genome
# mapping at 0.98, analysis identity 0.98, long insertions from the own pool and then from the other samples' reads).
# Any other genome x sample set runs the same way from its own folder: C=<dir> with genomes.tsv / samples.tsv /
# manifest.tsv from bench/curated_cpr_manifest.sh (GENOMES= / SAMPLES= / CATEGORY=; the Madison time series, 2026-11-15).
# Login node: reads small files, freezes the code once, calls sbatch; every stage is an array of at most 15 running
# tasks and each array waits for the previous one (afterany), so this window never runs more than 15 jobs:
#   map        scripts/run_batch_nc_map_slurm.sh on $C/manifest.tsv (180 pairs, 24G, 4 h; skips existing BAMs)
#   pools      scripts/run_curated_pool_slurm.sh (30 samples, 200G; skips existing pools)
#   own        scripts/run_curated_finddel_slurm.sh -> $C/runs/<tag>/<gid>/<sample>/ (128G, 16 h; skips existing VCFs)
#   xs_screen  scripts/run_curated_xs_screen_slurm.sh (6 genomes -> $C/xs/<gid>/foreign_hits/)
#   xs         scripts/run_curated_finddel_slurm.sh with XS=$C/xs -> $C/runs/<tag>_xs/<gid>/<sample>/
# The code is frozen once in $C/runs/<tag>/.code from the committed tree (uncommitted finddel/ or bench/ changes are
# refused: the jobs run git archive HEAD). The driver exits after the submissions; watch with squeue / the logs.
# Usage: [DRY=1] [AFTER=<jobid>] [CHUNK=60] bash scripts/curated_submit.sh <tag> [stage ...]   (default: map pools own xs_screen xs)
#   A stage of more than CHUNK rows is submitted as chunks chained one after the other (OFFSET). The QOS submit cap
#   (standard_expand MaxSubmitPU = 200 queued tasks per user, sacctmgr; the default QOS lane does not count) is shared
#   with the other windows: a chunk is cut to the room left (never below CONC tasks) and the driver waits when there is
#   less, so run it in the background and watch its log.
set -uo pipefail
TAG=${1:?tag (results folder name, e.g. 2026-11-06_<sha>)}; shift
STAGES=${*:-"map pools own xs_screen xs"}
C=${C:-/groups/banfield/projects/multienv/findel/curated_cpr}
LOGS=/groups/banfield/projects/multienv/findel/logs
RUN=$C/runs/$TAG; SNAP=$RUN/.code
DRY=${DRY:-0}; CONC=${CONC:-15}; CHUNK=${CHUNK:-60}
# LIMIT: the queued standard_expand tasks this driver fills up to (the QOS cap is 200 per user, all windows). This driver
# cuts a chunk down to any room >= CONC, while scripts/public_finddel_chain.sh waits for room for a whole chunk (40): at
# LIMIT=200 this driver takes every 15 free places first and the chain's annotation / map arrays never get in (2026-11-15:
# wastewater_bnr annotation waited 12 h behind 136 Madison map tasks). LIMIT=150 keeps 50 places for the chain.
LIMIT=${LIMIT:-200}
QOS="--qos standard_expand"; EXCL="--exclude=node-48-256g-18"
cd "$(cd "$(dirname "$0")/.." && pwd)"
if [ "$DRY" != "1" ] && [ -n "$(git status --short -uno finddel/ bench/)" ]; then   # untracked files (other windows) never enter git archive
  echo "uncommitted changes under finddel/ or bench/ (the jobs run git archive HEAD): commit or stash first"; git status --short -uno finddel/ bench/; exit 1
fi
SHA=$(git rev-parse --short HEAD)
for f in $C/manifest.tsv $C/samples.tsv $C/genomes.tsv; do [ -s $f ] || { echo "$f missing: bash bench/curated_cpr_manifest.sh first"; exit 1; }; done
NPAIR=$(( $(wc -l < $C/manifest.tsv) - 1 )); NSAMP=$(( $(wc -l < $C/samples.tsv) - 1 )); NGEN=$(( $(wc -l < $C/genomes.tsv) - 1 ))
mkdir -p $RUN ${RUN}_xs $LOGS
if [ "$DRY" != "1" ]; then
  TREES=$(git rev-parse HEAD:finddel HEAD:bench | paste -sd' ')
  flock $SNAP.lock bash -c "[ -s $SNAP/finddel/cli.py ] || { mkdir -p $SNAP && git archive HEAD | tar -x -C $SNAP && echo $SHA > $SNAP/.sha && echo '$TREES' > $SNAP/.trees; }; bash /home/shuaiw/Finddel/bench/snapshot_analyses.sh $SNAP"
  if [ "$(cat $SNAP/.trees 2>/dev/null || echo none)" != "$TREES" ]; then
    # FROZEN=1: resubmit a stage of an existing run on its frozen code although HEAD's finddel/ or bench/ moved on
    # (other windows commit into the same tree); the jobs run $SNAP either way, only the wrappers come from the live tree
    [ "${FROZEN:-0}" = "1" ] || { echo "$SNAP holds code $(cat $SNAP/.sha) whose finddel/ + bench/ differ from HEAD $SHA: a run folder is one code version, use a new tag (or FROZEN=1 to resubmit on the frozen code)"; exit 1; }
    echo "FROZEN=1: the jobs run the frozen code $(cat $SNAP/.sha) of $SNAP, not HEAD $SHA (wrappers from the live tree)"
  fi
fi
JOBS=$C/jobs.tsv
[ -s $JOBS ] || printf "date\tkind\tgenome_or_rows\tjob\ttasks\tmem\tdependency\n" > $JOBS
for R in $RUN ${RUN}_xs; do [ -s $R/README.md ] || cat > $R/README.md <<EOT
# Finddel genome x sample run $(basename $R) ($C)

Code: Finddel commit $SHA (frozen in $SNAP); submitted $(date '+%F %T') by scripts/curated_submit.sh.
Inputs: $C/manifest.tsv ($NPAIR genome x sample pairs: $NGEN genomes ($C/genomes.tsv), $NSAMP metagenomes ($C/samples.tsv)),
BAMs $C/bams/<gid>/<sample>/<gid>.nc.bam (finddel map --secondary=no, identity 0.98, <= 300x), pools $C/pools/<sample>/pool.
Parameters: bench/run_contig.sh at BAM identity 0.98, ANALYSIS identity 0.98 (MI_ANALYSIS; the reads are other
samples' strains of the population), min support 2, --ref = the genome's own FASTA, big-events / extend / refine /
vcf on the sample's whole-pool index, vcf with the circle test.
$( [ "$R" = "${RUN}_xs" ] && echo "This is the CROSS-SAMPLE arm: FOREIGN_HITS=$C/xs/<gid>/foreign_hits (scripts/run_curated_xs_screen_slurm.sh:
every sample's raw reads screened once against the tips of the own-pool run $RUN); other samples' reads extend,
never vote; INFO CROSS_SAMPLE names what they did. The own-pool arm is $RUN." || echo "This is the OWN-POOL arm (recruitment from the sample's own reads only); the cross-sample arm is ${RUN}_xs." )
Layout: <gid>/<sample>/<sample>.finddel.vcf (final), .finddel.prelim.vcf, .signals.tsv, .big1k.tsv, .extended.tsv,
.refined.tsv, *.fa, *.log, depth.tsv (the BAM's depth_full / depth_used), run.tsv (inputs + code).
Jobs: $C/jobs.tsv; SLURM logs $LOGS/batchmap_<job>_<task>.out, curated_pool_*, curated_findel_*, curated_xs_*.
EOT
done
echo "run $RUN, code $SHA, stages: $STAGES"
PREV=${AFTER:-}
submitted() { squeue -u shuaiw -h -r -q standard_expand | wc -l; }   # the cap is per QOS: only this lane counts
submit() {   # submit <kind> <what> <tasks> <mem> <sbatch args...>: the stage as chunks of CHUNK array tasks, each chunk
             # after the previous one (so at most CONC tasks of this window run) and after the previous stage; sbatch
             # waits for room under the QOS submit cap (LIMIT queued standard_expand tasks per user, all windows)
  local kind=$1 what=$2 tasks=$3 mem=$4; shift 4
  local off=0 size j dep room st
  while [ $off -lt $tasks ]; do
    size=$(( tasks - off < CHUNK ? tasks - off : CHUNK ))
    dep=""; [ -n "$PREV" ] && dep="--dependency=afterany:$PREV"
    if [ "$DRY" = "1" ]; then j=DRY_${kind}_$off; else
      room=$(( LIMIT - $(submitted) ))
      while [ $room -lt $size ] && [ $room -lt $CONC ]; do sleep 180; room=$(( LIMIT - $(submitted) )); done
      [ $room -lt $size ] && size=$room          # a smaller chunk now rather than waiting for the other windows' arrays
      # the wait for room can outlast the previous chunk; slurmctld forgets a job MinJobAge (300 s) after it ends and
      # sbatch refuses a dependency on a forgotten id for ever (batch_submit.sh, 2026-11-15): wait only on a job still held
      dep=""
      if [ -n "$PREV" ]; then
        st=$(sacct -j $PREV -X -n -o State%24 2>/dev/null | awk '{print $1}' | sort -u | paste -sd' ')
        { [ -z "$st" ] || echo " $st " | grep -qE " (PENDING|RUNNING|REQUEUED|SUSPENDED|CONFIGURING|COMPLETING|RESIZING) "; } \
          && dep="--dependency=afterany:$PREV"     # sacct silent: keep the dependency, sbatch decides
      fi
      j=$(sbatch --parsable $QOS $EXCL ${mem:+--mem $mem} $dep --array=1-${size}%$CONC --export=ALL,OFFSET=$off,$EXPORT "$@") \
        || { echo "$(date '+%T') sbatch refused $kind rows $((off+1))-$((off+size)), retrying in 5 min"; sleep 300; continue; }
    fi
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$(date '+%F_%T')" "$kind" "$what rows $((off+1))-$((off+size))" "$j" "$size" "${mem:-script}" "${PREV:-none}" >> $JOBS
    echo "$(date '+%T') $kind ($what rows $((off+1))-$((off+size)), ${mem:-script default}) -> job $j (after ${PREV:-nothing})"
    PREV=$j; off=$((off+size)); [ "$DRY" = "1" ] || sleep 10
  done
}
for S in $STAGES; do
  case $S in
    map)       EXPORT=ROOT=$C,SNAP=$SNAP            submit map "$NPAIR pairs" $NPAIR 24G -t 4:00:00 scripts/run_batch_nc_map_slurm.sh $C/manifest.tsv 300 ;;
    pools)     EXPORT=C=$C,SNAP=$SNAP               submit pools "$NSAMP samples" $NSAMP 200G scripts/run_curated_pool_slurm.sh $C/samples.tsv ;;
    own)       EXPORT=C=$C,RUN=$RUN,SNAP=$SNAP      submit own "$(basename $RUN)" $NPAIR 128G scripts/run_curated_finddel_slurm.sh $C/manifest.tsv ;;
    xs_screen) EXPORT=C=$C,RUN=$RUN,SNAP=$SNAP      submit xs_screen "$NGEN genomes" $NGEN "" scripts/run_curated_xs_screen_slurm.sh ;;
    xs)        EXPORT=C=$C,RUN=${RUN}_xs,SNAP=$SNAP,XS=$C/xs submit xs "$(basename $RUN)_xs" $NPAIR 128G scripts/run_curated_finddel_slurm.sh $C/manifest.tsv ;;
    *) echo "unknown stage $S"; exit 1 ;;
  esac
done
[ "$DRY" = "1" ] && echo "dry run, nothing submitted"
echo "watch: squeue -u shuaiw -o '%i %j %T %r' | grep -E 'batchmap|curated'; final VCFs: ls $RUN/*/*/*.finddel.vcf $RUN/*/*/*.findel.vcf 2>/dev/null | wc -l"
