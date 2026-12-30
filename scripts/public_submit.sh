#!/bin/bash
# Submit the public-HiFi chain (fetch -> host removal -> assembly + CheckM2 + GTDB-Tk) for samples of
# bench/public_hifi/samples.tsv, one job per stage and sample, chained with afterok. Rules of this round (shuai
# 2026-11-11): every job on --qos standard_expand (20 running at once for the user, the standard lane is left to
# the other windows), 24 CPUs at most. The code is frozen once per submission (git archive HEAD) and every job
# reads its tables from that copy; one job list per submission under <ROOT>/_submissions/.
# Usage: scripts/public_submit.sh [--hosts] <sample> [<sample> ...] | all
#   --hosts  also submit run_host_refs_slurm.sh and make every host-removal job wait for it
#   HOSTJOB=<jobid>  wait for an already submitted host-reference job instead
#   FETCHJOB=<jobid> (one sample) do not submit a fetch, wait for that one
# Stages whose .done file exists are not submitted again.
set -euo pipefail
REPO=/home/shuaiw/Finddel
ROOT=${ROOT:-/groups/banfield/projects/multienv/findel/public}
LOGS=/groups/banfield/projects/multienv/findel/logs/public
QOS="--qos standard_expand"
HOSTS=0; [ "${1:-}" = "--hosts" ] && { HOSTS=1; shift; }
[ $# -ge 1 ] || { echo "usage: $0 [--hosts] <sample>... | all"; exit 1; }
SHA=$(git -C $REPO rev-parse --short HEAD)
TAG=$(date +%Y-%m-%d_%H%M%S)_$SHA     # seconds: two submissions within one minute shared a tag and the second
SNAP=$ROOT/_code/$TAG                  # overwrote the first's job list (2026-11-13)
[ -e $ROOT/_submissions/$TAG.tsv ] && { echo "submission $TAG exists already"; exit 1; }
mkdir -p $SNAP $LOGS $ROOT/_submissions
AG=${FINDDEL_ANALYSES_GIT:-/home/shuaiw/Finddel_analyses_scripts/.git}    # scripts/ and bench/ are the analysis repository's since 68cba02
git --git-dir=$AG archive HEAD scripts | tar -x -C $SNAP && git --git-dir=$AG rev-parse HEAD > $SNAP/ANALYSES_COMMIT
mkdir -p $SNAP/bench && cp -rp $REPO/bench/public_hifi $SNAP/bench/      # the sample tables are in no repository: frozen by this copy
echo $SHA > $SNAP/.sha
export CODE=$SNAP
SAMPLES=$SNAP/bench/public_hifi/samples.tsv
if [ "$1" = all ]; then set -- $(awk -F'\t' '!/^#/ && $1!="sample" && $1!=""{print $1}' $SAMPLES); fi
LIST=$ROOT/_submissions/$TAG.tsv
# The QOS takes at most 200 submitted jobs per user (MaxSubmitPU). A sample needs up to 3 jobs; refuse up front
# instead of failing in the middle of a sample and leaving a fetch without its host removal (2026-11-13).
NEED=$(( 3 * $# + HOSTS )); ROOM=$(( 200 - $(squeue -u $USER -h -r $QOS | wc -l) ))
[ $NEED -le $ROOM ] || { echo "need up to $NEED job slots, the QOS has $ROOM free; nothing submitted"; rm -rf $SNAP; exit 1; }
printf "sample\tenvironment\tGb\tstage\tjobid\tmem\n" > $LIST
HOSTJOB=${HOSTJOB:-}
FETCH_LANES=${FETCH_LANES:-6}; NF=0
if [ $HOSTS -eq 1 ]; then
  HOSTJOB=$(sbatch --parsable $QOS --export=ALL $SNAP/scripts/run_host_refs_slurm.sh)
  printf -- "-\t-\t-\thost_refs\t%s\t32G\n" $HOSTJOB >> $LIST
fi
for S in "$@"; do
  row=$(awk -F'\t' -v s=$S '$1==s' $SAMPLES); [ -n "$row" ] || { echo "no sample $S"; continue; }
  ENV=$(echo "$row" | cut -f2); W=$ROOT/$ENV/$S
  # depth of the sample (Gb, summed over its runs) decides the assembly memory request
  GB=0
  for r in $(echo "$row" | cut -f3 | tr ';' ' '); do
    b=$(curl -sS --retry 5 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$r&result=read_run&fields=run_accession,base_count&format=tsv" | awk -F'\t' -v r=$r '$1==r{print $2}')
    GB=$(awk -v a=$GB -v b=${b:-0} 'BEGIN{printf "%.1f", a + b/1e9}')
  done
  SUB=$(echo "$row" | cut -f7)      # subsample_gb: the assembly sees at most this much
  [ -n "$SUB" ] && [ "$SUB" != "-" ] && GB=$(awk -v a=$GB -v b=$SUB 'BEGIN{print (a<b)?a:b}')
  MEM=$(awk -v g=$GB 'BEGIN{print (g<=30)?"200G":(g<=70)?"350G":(g<=140)?"700G":"1400G"}')
  dep=""
  # a fetch of this sample that is still queued or running (an earlier submission's): wait for it, do not fetch twice
  LIVE=""
  for j in $(awk -F'\t' -v s=$S '$1==s && $4=="fetch"{print $5}' $ROOT/_submissions/*.tsv 2>/dev/null); do
    squeue -h -j $j -o %i 2>/dev/null | grep -q . && LIVE=$j
  done
  if [ -n "${FETCHJOB:-$LIVE}" ]; then dep=${FETCHJOB:-$LIVE}
  elif [ ! -e $W/fetch.done ]; then
    lane=$((NF % FETCH_LANES)); NF=$((NF + 1))    # at most FETCH_LANES downloads at once: one singleton name per lane
    j=$(sbatch --parsable $QOS --export=ALL -J pubfetch_$lane --dependency=singleton $SNAP/scripts/run_public_fetch_slurm.sh $S)
    printf "%s\t%s\t%s\tfetch\t%s\t8G\n" $S $ENV $GB $j >> $LIST; dep=$j
  fi
  if [ ! -e $W/dehost.done ]; then
    d=$(echo "$dep $HOSTJOB" | xargs | tr ' ' ':')
    j=$(sbatch --parsable $QOS --export=ALL -J dehost_$S ${d:+--dependency=afterok:$d --kill-on-invalid-dep=yes} $SNAP/scripts/run_public_dehost_slurm.sh $S)
    printf "%s\t%s\t%s\tdehost\t%s\t96G\n" $S $ENV $GB $j >> $LIST; dep=$j
  else dep=""; fi
  if [ ! -e $W/annotation.done ]; then
    j=$(sbatch --parsable $QOS --export=ALL -J asm_$S --mem $MEM ${dep:+--dependency=afterok:$dep --kill-on-invalid-dep=yes} $SNAP/scripts/run_public_assemble_slurm.sh $S)
    printf "%s\t%s\t%s\tassemble\t%s\t%s\n" $S $ENV $GB $j $MEM >> $LIST
  fi
done
echo "code $SHA frozen in $SNAP"
echo "job list $LIST"
column -t -s$'\t' $LIST
