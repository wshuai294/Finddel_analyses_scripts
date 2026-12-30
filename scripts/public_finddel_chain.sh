#!/bin/bash
# The chain after the public assemblies (shuai 2026-11-11: "跑完接着选择 circular complete 的 genome，跑 finddel 和
# 注释"): a login-node driver (it only polls, reads small files and calls sbatch) that, for every environment of
# bench/public_hifi/samples.tsv whose samples have all ended their assembly chain, without a stop
#   1. selects the circular complete genomes (bench/batch_select_genomes.py, category = the environment),
#   2. makes the per-genome non-competitive BAMs (scripts/run_batch_nc_map_slurm.sh, identity 0.98, <= 300x),
#   3. runs Finddel (scripts/batch_submit.sh <tag> <environment>: read pools + one array task per genome),
#   4. annotates the complete InDels (scripts/run_batch_annotate_slurm.sh).
# An environment starts when each of its samples has annotation.done or has no job left in the queue (a failed
# sample is named and left out); an environment with no complete circular genome is reported, not padded.
# Everything runs from WT, a clean worktree of ONE commit (batch_submit.sh freezes HEAD of the tree it lives in and
# refuses a dirty one), on --qos standard_expand. State: <run>/_chain/<environment>.{launched,none,failed}.
# Usage: [ENVS_ONLY=<env,...>] [ARRAY_MAX=<n>] nohup bash scripts/public_finddel_chain.sh <tag> <worktree> > <log> 2>&1 &
set -uo pipefail
TAG=${1:?tag of the run folder (batch/runs/<tag>)}; WT=${2:?clean worktree to run from}
B=/groups/banfield/projects/multienv/findel/batch
PUB=/groups/banfield/projects/multienv/findel/public
RUN=$B/runs/$TAG; ST=$RUN/_chain; LOGS=/groups/banfield/projects/multienv/findel/logs
QOS="--qos standard_expand"; LIMIT=200; CHUNK=40; POLL=${POLL:-600}
# ARRAY_MAX=<n>: throttle of every array this driver submits (map, Finddel via batch_submit.sh CONC, annotation); the
# environments run side by side, so a window that may hold 15 running jobs sets about 15 / (environments at once).
ARRAY_MAX=${ARRAY_MAX:-20}; export CONC=$ARRAY_MAX
PY=/home/shuaiw/miniconda3/envs/finddel/bin/python
SAMPLES=$WT/bench/public_hifi/samples.tsv
mkdir -p $ST
cd $WT || exit 1
[ -z "$(git status --short finddel/ bench/ scripts/)" ] || { echo "worktree $WT is not clean"; exit 1; }
echo "$(date '+%F %T') chain for run $TAG from $WT ($(git rev-parse --short HEAD))"
ENVS=$(awk -F'\t' '!/^#/ && $1!="sample" && $1!=""{print $2}' $SAMPLES | sort -u)
# ENVS_ONLY=<env,env,...>: chain only these environments (a second driver for environments added to samples.tsv after
# a first driver started: a new tag would otherwise launch every old environment again). Each must be in samples.tsv.
if [ -n "${ENVS_ONLY:-}" ]; then
  for e in ${ENVS_ONLY//,/ }; do echo "$ENVS" | grep -qx "$e" || { echo "ENVS_ONLY: no environment $e in $SAMPLES"; exit 1; }; done
  ENVS=$(echo ${ENVS_ONLY//,/ } | tr ' ' '\n' | sort -u)
fi
echo "environments: $(echo $ENVS)"
room() { echo $(( LIMIT - $(squeue -u shuaiw -h -r $QOS | wc -l) )); }

launch() {       # launch <environment>: steps 1-4, blocking (called in the background, one per environment)
  local env=$1 man=$B/$1/manifest.tsv n off size j mapj="" arr
  $PY bench/batch_select_genomes.py --root $B --categories $env || { echo "$env: selection failed"; touch $ST/$env.failed; return; }
  n=$(( $(wc -l < $man) - 1 ))
  if [ $n -le 0 ]; then echo "$(date '+%T') $env: NO complete circular genome"; touch $ST/$env.none; return; fi
  echo "$(date '+%T') $env: $n genomes ($(awk -F'\t' 'NR>1{c[$2]++} END{for(s in c) printf "%s %d  ", s, c[s]}' $man))"
  off=0
  while [ $off -lt $n ]; do
    size=$(( n - off < CHUNK ? n - off : CHUNK ))
    while [ $(room) -lt $size ]; do sleep 180; done
    j=$(sbatch --parsable --array=1-${size}%${ARRAY_MAX} $QOS -J pubmap_$env --export=ALL,OFFSET=$off scripts/run_batch_nc_map_slurm.sh $man 300) \
      || { echo "$env: map sbatch refused, retry in 5 min"; sleep 300; continue; }
    echo "$(date '+%T') $env: map rows $((off+1))-$((off+size)) -> job $j"
    mapj=${mapj:+$mapj:}$j; off=$((off+size))
  done
  # Finddel: pools + arrays, waits for the maps; the driver blocks until every batch job has left the queue
  AFTER=$mapj bash scripts/batch_submit.sh $TAG $env > $ST/$env.batch_submit.log 2>&1
  tail -4 $ST/$env.batch_submit.log
  # annotation of the complete InDels, one task per genome
  off=0
  while [ $off -lt $n ]; do
    size=$(( n - off < CHUNK ? n - off : CHUNK ))
    while [ $(room) -lt $size ]; do sleep 180; done
    j=$(sbatch --parsable --array=1-${size}%${ARRAY_MAX} $QOS -J pubannot_$env --export=ALL,RUN=$RUN,OFFSET=$off scripts/run_batch_annotate_slurm.sh $man) \
      || { echo "$env: annotate sbatch refused, retry in 5 min"; sleep 300; continue; }
    echo "$(date '+%T') $env: annotate rows $((off+1))-$((off+size)) -> job $j"
    off=$((off+size))
  done
  touch $ST/$env.finddel_done
}

while :; do
  open=0
  QUEUE=$(squeue -u shuaiw -h -o "%j") || { sleep 120; continue; }     # a failed squeue must not read as "no job"
  for env in $ENVS; do
    [ -e $ST/$env.launched ] || [ -e $ST/$env.none ] || [ -e $ST/$env.failed ] && continue
    pending=0; ok=0; dead=""
    for s in $(awk -F'\t' -v e=$env '$2==e{print $1}' $SAMPLES); do
      if [ -e $PUB/$env/$s/annotation.done ]; then ok=$((ok+1))
      elif echo "$QUEUE" | grep -q -x -E "(asm|dehost)_$s"; then pending=$((pending+1))   # its chain is still queued or running
      else dead="$dead $s"; fi
    done
    if [ $pending -gt 0 ]; then open=$((open+1)); continue; fi
    [ -n "$dead" ] && echo "$(date '+%T') $env: no result and no job for$dead (failed; left out)"
    if [ $ok -eq 0 ]; then touch $ST/$env.failed; continue; fi
    touch $ST/$env.launched
    launch $env &
    sleep 30
  done
  [ $open -eq 0 ] && break
  sleep $POLL
done
echo "$(date '+%F %T') every environment launched or closed; waiting for the launched ones"
wait
echo "$(date '+%F %T') chain finished"
for env in $ENVS; do
  m=$B/$env/manifest.tsv; n=0; [ -s $m ] && n=$(( $(wc -l < $m) - 1 ))
  echo "$env: genomes $n, VCFs $(ls $RUN/$env/*/*.finddel.vcf $RUN/$env/*/*.findel.vcf 2>/dev/null | wc -l), annotated $(ls $RUN/$env/*/annot/*profile.tsv 2>/dev/null | wc -l), state $(ls $ST | grep "^$env\." | sed "s/^$env\.//" | grep -v log | xargs)"
done
