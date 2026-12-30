#!/bin/bash
# The case tree of the resource measurement on the isolate pairs (shuai 2026-12-19): every case of <manifest> under
# <dst_root> with ONLY its inputs linked (reads.fq, ref.fa, contigs.txt, truth), so bench/run_pair_case.sh runs every
# Finddel stage from `map` on and the four competitor arms again, each timed by bench/resource_time.sh. It is
# bench/pair_rerun_tree.sh with first stage = map, minus the `tools` link that script makes for the scorer: here the
# competitors run, and they must write into the new tree, never through a link into the baseline's.
# Usage: bench/resources_pair_tree.sh <src_root> <dst_root> <manifest.tsv>
set -euo pipefail
HERE=$(cd "$(dirname "$(readlink -f "$0")")" && pwd)
SRC=${1:?src root}; DST=${2:?dst root}; MAN=${3:?manifest}
[ -e "$DST" ] && { echo "$DST exists"; exit 2; }
bash "$HERE/pair_rerun_tree.sh" "$SRC" "$DST" "$MAN" map
n=0
while IFS=$'\t' read -r -a f; do
  d=${f[9]}
  [ -L "$d/tools" ] && rm "$d/tools"          # the link, not its target
  rm -f "$d/TOOLS_STATUS" "$d/stage_times.tsv"
  left=$(ls -A "$d" | grep -E '^(\.done_|sim\.|tools$|STATUS$)' || true)
  [ -z "$left" ] || { echo "$d still holds outputs: $left"; exit 2; }
  [ -e "$d/reads.fq" ] && [ -e "$d/ref.fa" ] && [ -e "$d/contigs.txt" ] || { echo "$d: an input is missing"; exit 2; }
  n=$((n+1))
done < <(tail -n +2 "$DST/manifest.tsv")
cat > "$DST/README.md" <<EOT
Resource measurement tree built $(date '+%F %T') by bench/resources_pair_tree.sh from $SRC: inputs are links into the
baseline tree (read-only here), no stage output is reused, the competitors run in this tree. Run:
TIME_BIN=<frozen bench/resource_time.sh> RESOURCE_TSV=<dir> FINDDEL_REPO=<pinned worktree> sbatch -c 4 --qos
standard_expand --mem 64G --array=1-$n%20 scripts/run_pair_grid_slurm.sh $DST/manifest.tsv
EOT
echo "$n cases under $DST: inputs only, every stage and every competitor will run"
