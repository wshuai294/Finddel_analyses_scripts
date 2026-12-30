#!/bin/bash
# Resource measurement of ONE command, as a drop-in for /usr/bin/time (the wrappers call ${TIME_BIN:-/usr/bin/time}):
#   TIME_BIN=<abs path>/resource_time.sh RESOURCE_TSV=<file or directory> <wrapper>
# Every argument goes to /usr/bin/time unchanged, so the wrapper's own timing line (its -f format, its -o file,
# stage_times.tsv) is what it was. Around it this script measures, and appends one row to $RESOURCE_TSV:
#   wall, user and system CPU time and the largest single process (GNU time %e %U %S %M: the CPU time holds every
#   descendant that was waited for; %M is ONE process, so forked workers and abpoa children are not summed in it);
#   the peak memory of the WHOLE process tree: the SLURM job cgroup's memory.stat, read every 0.05 s in the command's
#   first 20 s and every 0.2 s after them, peak of anon + shmem + pagetables (what an OOM kill counts once the page
#   cache is reclaimed; a forked worker copies the page tables of the index it shares), minus the same sum read just
#   before the command starts (the wrapper's shells, this script's sampler, files left in /dev/shm by an earlier
#   stage). One job = one case or one genome with its stages one after the other, so the peak inside a stage's
#   window is that stage's.
# A peak shorter than the sampling interval can be missed (a 0.3 s command that holds 100 MB for 50 ms: seen in the
# smoke test), so a reader takes max(tree_peak_bytes, max_rss_kb * 1024): one process is a lower bound of the tree.
# Outside a SLURM job (no job_* cgroup: the login node's cgroup is the user's, shared by every window) the memory
# columns are NA. Without RESOURCE_TSV nothing is written and this is /usr/bin/time.
# RESOURCE_TSV: a file, or a directory (then <dir>/<job>_<array task>.tsv, one file per job).
# label = <name> of an `-o <dir>/.time_<name>` (bench/run_strain_case.sh), else the first word of the -f format
# ("run wall %e s ..." -> run), else the command's basename.
set -u
REAL=/usr/bin/time
[ -n "${RESOURCE_TSV:-}" ] || exec $REAL "$@"

label=""; ofile=""; fmt=""; i=1
while [ $i -le $# ]; do
  a=${!i}
  case $a in
    -f) i=$((i+1)); fmt=${!i} ;;
    -o) i=$((i+1)); ofile=${!i} ;;
    -*) ;;
    *) break ;;
  esac
  i=$((i+1))
done
cmd=("${@:$i}")
case "$(basename "${ofile:-x}")" in .time_*) label=$(basename "$ofile"); label=${label#.time_} ;; esac
[ -n "$label" ] || { w=${fmt%% *}; case $w in ""|%*) ;; *) label=$w ;; esac; }
[ -n "$label" ] || label=$(basename "${cmd[0]:-cmd}")

OUT=$RESOURCE_TSV
[ -d "$OUT" ] && OUT=$OUT/${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-local}}_${SLURM_ARRAY_TASK_ID:-0}.tsv
HEAD="label\tstart_epoch\tend_epoch\texit\twall_s\tuser_s\tsys_s\tmax_rss_kb\ttree_peak_bytes\tpeak_anon\tpeak_shmem\tpeak_pagetables\tbase_bytes\tn_samples\thost\tcpus\tjob\tarray_job\tarray_task\ttime_file\tcommand\n"
[ -s "$OUT" ] || printf "$HEAD" > "$OUT"

# the job's cgroup = the parent of the step's (cgroup v2: .../<job>/step_batch/user/task_0; <job> was job_<id> until
# December 2026 and is an opaque id since, so the step is what is looked for)
CG=""
if [ -n "${SLURM_JOB_ID:-}" ]; then
  CG=/sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup | head -1)
  while [ "$CG" != /sys/fs/cgroup ] && [ "$CG" != / ] && [[ $(basename "$CG") != step_* ]]; do CG=$(dirname "$CG"); done
  if [[ $(basename "$CG") == step_* ]]; then CG=$(dirname "$CG"); else CG=""; fi
  [ -n "$CG" ] && [ -r "$CG/memory.stat" ] || CG=""
fi
mem_now() {   # sets A (anon) S (shmem) P (pagetables) from the job cgroup; builtins only, no fork
  local k v; A=0; S=0; P=0
  while read -r k v; do case $k in anon) A=$v ;; shmem) S=$v ;; pagetables) P=$v ;; esac; done < "$CG/memory.stat"
}
TMP=$(mktemp "${TMPDIR:-/tmp}/restime.XXXXXX")
MON=""; BASE=NA
if [ -n "$CG" ]; then
  (
    peak=-1; n=0
    trap 'echo "$peak $pa $ps $pp $n" > "$TMP.mem"; exit 0' TERM
    pa=0; ps=0; pp=0
    while :; do
      mem_now; n=$((n+1)); t=$((A+S+P))
      if [ $t -gt $peak ]; then peak=$t; pa=$A; ps=$S; pp=$P; fi
      if [ $n -lt 400 ]; then sleep 0.05; else sleep 0.2; fi
    done
  ) &
  MON=$!
  sleep 0.3; mem_now; BASE=$((A+S+P))   # read with the sampler alive, so its own shell is in the baseline
fi
t0=$(date +%s.%N)
$REAL -f "%e %U %S %M" -o "$TMP" $REAL "$@"
rc=$?
t1=$(date +%s.%N)
PEAK=NA; PA=NA; PS=NA; PP=NA; N=0
if [ -n "$MON" ]; then
  kill -TERM $MON 2>/dev/null; wait $MON 2>/dev/null
  if [ -s "$TMP.mem" ]; then
    read -r pk PA PS PP N < "$TMP.mem"
    PEAK=$((pk-BASE)); [ $PEAK -lt 0 ] && PEAK=0
  fi
fi
read -r W U Y M <<< "$(tail -1 "$TMP")"
c=$(printf '%s ' "${cmd[@]}" | tr '\t\n' '  ' | cut -c1-400)
printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
  "$label" "$t0" "$t1" "$rc" "${W:-NA}" "${U:-NA}" "${Y:-NA}" "${M:-NA}" "$PEAK" "$PA" "$PS" "$PP" "$BASE" "$N" \
  "$(hostname)" "${SLURM_CPUS_ON_NODE:-NA}" "${SLURM_JOB_ID:-NA}" "${SLURM_ARRAY_JOB_ID:-NA}" "${SLURM_ARRAY_TASK_ID:-NA}" \
  "${ofile:-NA}" "$c" >> "$OUT"
rm -f "$TMP" "$TMP.mem"
exit $rc
