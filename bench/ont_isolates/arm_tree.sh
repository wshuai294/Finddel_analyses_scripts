#!/bin/bash
# An ARM tree of the isolate-pair benchmark: every case of <src_root>/manifest.tsv mirrored under <dst_root> with the
# built inputs LINKED (reads.fq, ref.fa(.fai), contigs.txt, sources.tsv, truth*, zones.tsv, README.tsv) and NOTHING of any
# run (no .done_* marker, no sim.* output, no tools/ directory, no STATUS), so that bench/run_pair_case.sh, run through
# scripts/run_pair_grid_slurm.sh on <dst_root>/manifest.tsv, starts from the mapping and writes its outputs (and the
# competitors' tools/) only inside the arm tree. Unlike bench/pair_rerun_tree.sh, tools/ is never linked (a link would
# let cuteSV's `rm -rf tools/cutesv/work/*` and the other tools write into the source tree).
# <dst_root>/manifest.tsv = the source manifest with column 10 (case_dir) pointing into <dst_root>; <dst_root>/arm.env
# records the arm's settings (PLATFORM, MI, MI_ANALYSIS, MAP_PRESET), which are passed to sbatch as environment variables.
# Usage: bench/ont_isolates/arm_tree.sh <src_root> <dst_root> <arm> [PLATFORM=..] [MI=..] [MI_ANALYSIS=..] [MAP_PRESET=..]
set -euo pipefail
SRC=$(readlink -f "${1:?src root}"); DST=$(readlink -f -m "${2:?dst root}"); ARM=${3:?arm name}; shift 3
MAN=$SRC/manifest.tsv
[ -s "$MAN" ] || { echo "no $MAN"; exit 2; }
mkdir -p "$DST"
{ echo "# arm $ARM, tree built $(date '+%F %T') from $SRC"; for kv in "$@"; do echo "$kv"; done; } > "$DST/arm.env"
head -1 "$MAN" > "$DST/manifest.tsv"
tail -n +2 "$MAN" | while IFS=$'\t' read -r -a f; do
  cd=${f[9]}; rel=${cd#$SRC/}
  [ "$rel" != "$cd" ] || { echo "case $cd is not under $SRC"; exit 2; }
  d=$DST/$rel; mkdir -p "$d"
  for x in reads.fq ref.fa ref.fa.fai contigs.txt sources.tsv truth.tsv truth_events.fa truth_events.fa.fai zones.tsv README.tsv TRUTH_PLACEHOLDER; do
    [ -e "$cd/$x" ] && ln -sfn "$cd/$x" "$d/$x"
  done
  f[9]=$d; (IFS=$'\t'; echo "${f[*]}") >> "$DST/manifest.tsv"
done
cat > "$DST/README.md" <<EOT
Arm $ARM, built $(date '+%F %T') by bench/ont_isolates/arm_tree.sh from $SRC (inputs linked, nothing run).
Settings: $(grep -v '^#' "$DST/arm.env" | tr '\n' ' ')
Run: $(grep -v '^#' "$DST/arm.env" | tr '\n' ' ') sbatch --qos standard_expand -c 4 --mem 64G --array=1-N%K scripts/run_pair_grid_slurm.sh $DST/manifest.tsv
EOT
echo "$(($(wc -l < "$DST/manifest.tsv") - 1)) cases mirrored under $DST (arm $ARM)"
