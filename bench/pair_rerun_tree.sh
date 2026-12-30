#!/bin/bash
# A parallel case tree of the isolate-pair benchmark on which only the LATE Finddel stages are rerun (a placement or
# vcf change needs no new mapping, signals, big-events or extension): every case directory of <src_root> listed in
# <manifest> is mirrored under <dst_root> with its heavy inputs and finished stage outputs LINKED (reads.fq, ref.fa,
# genome.fa, sim.bam, sim.pool = read only after big-events, sim.signals.tsv, sim.big1k.tsv, sim.extended*.fa / .tsv,
# sim.bridged_ins.fa*, truth*, tools/ for the scorer), the small per-case files copied, the `.done_<stage>` markers
# of the stages before <first_stage> kept and those from <first_stage> on removed, so bench/run_pair_case.sh (via
# scripts/run_pair_grid_slurm.sh on the new manifest) reruns exactly those stages on the new code. The baseline tree
# is never written: run_strain_case.sh writes its outputs beside the (linked) inputs in the mirror.
# Usage: bench/pair_rerun_tree.sh <src_root> <dst_root> <manifest.tsv> <first_stage: signals|big-events|extend|refine|vcf>
#   writes <dst_root>/manifest.tsv (column 10 = the mirrored case dir) and <dst_root>/README.md
set -euo pipefail
SRC=$(readlink -f "${1:?src root}"); DST=$(readlink -f -m "${2:?dst root}"); MAN=$(readlink -f "${3:?manifest}"); FIRST=${4:?first stage}
ORDER="map signals big-events extend refine vcf"
keep=1; KEEP=""; DROP=""
for s in $ORDER; do [ "$s" = "$FIRST" ] && keep=0; if [ $keep = 1 ]; then KEEP="$KEEP $s"; else DROP="$DROP $s"; fi; done
[ -n "$DROP" ] || { echo "unknown stage $FIRST (one of: $ORDER)"; exit 2; }
mkdir -p "$DST"
head -1 "$MAN" > "$DST/manifest.tsv"
n=0
tail -n +2 "$MAN" | while IFS=$'\t' read -r -a f; do
  cd=${f[9]}; rel=${cd#$SRC/}
  [ "$rel" != "$cd" ] || { echo "case $cd is not under $SRC"; exit 2; }
  d=$DST/$rel; mkdir -p "$d"
  for x in genome.fa genome.fa.fai; do [ -e "$cd/$x" ] && cp -p "$cd/$x" "$d/$x"; done   # run_strain_case.sh rewrites it and refuses a link
  for x in reads.fq ref.fa ref.fa.fai contigs.txt sources.tsv truth.tsv truth_events.fa truth_events.fa.fai zones.tsv tools README.tsv TRUTH_PLACEHOLDER; do
    [ -e "$cd/$x" ] && ln -sfn "$cd/$x" "$d/$x"
  done
  # the outputs of the kept stages only: a rerun stage must never find (or write through) its own old output
  for s in $KEEP; do
    case $s in
      map) outs="sim.bam sim.bam.bai" ;;
      signals) outs="sim.signals.tsv" ;;
      big-events) outs="sim.big1k.tsv sim.bridged_ins.fa sim.bridged_ins.fa.fai sim.bridged_ins.fa.partner.fa sim.bridged_ins.fa.partner.fa.fai sim.pool" ;;
      extend) outs="sim.extended.tsv sim.extended_ins.fa sim.extended_ins.fa.fai sim.extended.recruited.fa sim.extended.recruited.tsv" ;;
      refine) outs="sim.final.tsv sim.final.tsv.ins.fa" ;;
      *) outs="" ;;
    esac
    for x in $outs; do [ -e "$cd/$x" ] && ln -sfn "$cd/$x" "$d/$x"; done
  done
  for s in $KEEP; do [ -e "$cd/.done_$s" ] && cp -p "$cd/.done_$s" "$d/.done_$s"; [ -e "$cd/$s.log" ] && cp -p "$cd/$s.log" "$d/$s.log"; done
  [ -e "$cd/stage_times.tsv" ] && grep -E "^($(echo $KEEP | tr ' ' '|'))\b" "$cd/stage_times.tsv" > "$d/stage_times.tsv" || true
  [ -e "$cd/TOOLS_STATUS" ] && cp -p "$cd/TOOLS_STATUS" "$d/TOOLS_STATUS"
  f[9]=$d; (IFS=$'\t'; echo "${f[*]}") >> "$DST/manifest.tsv"
done
cat > "$DST/README.md" <<EOT
Mirror of $SRC built $(date '+%F %T') by bench/pair_rerun_tree.sh: stages$DROP rerun on new code, stages$KEEP linked
from the baseline (inputs and finished outputs are symlinks into the baseline tree, which is read-only here).
Run: sbatch --qos standard_expand --array=1-N%20 --mem 64G scripts/run_pair_grid_slurm.sh $DST/manifest.tsv with
FINDDEL_REPO=<worktree of the new code> and SKIP_TOOLS=1 (tools/ is linked for the scorer).
EOT
echo "$(($(wc -l < "$DST/manifest.tsv") - 1)) cases mirrored under $DST (rerun:$DROP)"
