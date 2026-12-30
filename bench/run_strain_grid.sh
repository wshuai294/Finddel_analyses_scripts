#!/bin/bash
# The strain-diversity grid (strain_v1): plan the cases (bench/strain_grid.py), build every mixture serially
# (bench/build_strain_case.py; co-assemblies at 8 threads, one at a time), run every case not DONE through
# bench/run_strain_case.sh with xargs -d '\n' at PAR x THREADS (the 2026-09-18 quoting lesson: one case dir per line,
# passed as "$1"), then summarize (bench/summarize_strain.py) and plot (bench/plot_strain.py, env sv_bench).
#
# Usage: bench/run_strain_grid.sh <outroot> [PAR=3] [THREADS=4] [G1|G2|G3|G4|all|G1,G2] [--list]
#   --list   print the case counts per group and species and the case names; build / run nothing
# Env: SKIP_TOOLS=1 (Finddel only; passed to every case), BUILD_THREADS (8), FIG_DIR (default /groups/banfield/projects/multienv/findel/bench/figures/strain_v1),
#      CONDA_SH, FINDDEL_ROOT (code under test; default this repo), STOP_AFTER=build|run (stop after that phase).
# Resumable: build steps reuse their outputs, a DONE case is skipped, summarize / plot are cheap to redo.
# Since 2026-10-12 (G4, plan a-1-6-5-dreamy-lovelace Step 1c): mixtures.tsv's 10th column `af` is passed to
# build_strain_case.py --af (an AF != 0.3 mixture links the AF 0.3 mixture's AF-independent artifacts, so mixtures.tsv
# lists the AF 0.3 mixtures first); manifest.tsv's `mode` column (nc) exports NONCOMP=1 to run_strain_case.sh; a case
# named <case>_nc whose directory does not exist is made beside <case> from its inputs (the same reads, reference, truth).
set -uo pipefail
LIST=0; ARGS=()
for x in "$@"; do [ "$x" = "--list" ] && LIST=1 || ARGS+=("$x"); done
OUT=${ARGS[0]:?usage: run_strain_grid.sh <outroot> [PAR] [THREADS] [groups] [--list]}
PAR=${ARGS[1]:-3}; T=${ARGS[2]:-4}; GRP=${ARGS[3]:-all}
ROOT=${FINDDEL_ROOT:-$(cd $(dirname $(readlink -f $0))/.. && pwd)}
CONDA=${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}
BT=${BUILD_THREADS:-8}
source $CONDA && conda activate finddel
cd $ROOT
if [ $LIST = 1 ]; then python bench/strain_grid.py --outroot $OUT --groups $GRP --list; exit $?; fi
mkdir -p $OUT
python bench/strain_grid.py --outroot $OUT --groups $GRP || exit 1
echo "== $(date '+%F %T') build $(($(wc -l < $OUT/mixtures.tsv) - 1)) mixtures (serial, $BT threads)"
tail -n +2 $OUT/mixtures.tsv | while IFS=$'\t' read -r MIX SP BINS R BG SEED FORMS COASM ADIFF AF; do
  python bench/build_strain_case.py --species $SP --bins $BINS --r $R --bg $BG --seed $SEED --outroot $OUT --forms $FORMS \
    $([ "$COASM" = 1 ] && echo --coassemble) $([ "$ADIFF" = 1 ] && echo --asm-diff) --threads $BT --af ${AF:-0.3} \
    --cache-dir $OUT/_cache > $OUT/$MIX.build.log 2>&1 \
    && echo "  built $MIX" || echo "  BUILD FAILED $MIX (see $OUT/$MIX.build.log)"
done
[ "${STOP_AFTER:-}" = build ] && exit 0
python bench/strain_grid.py --outroot $OUT --groups $GRP > /dev/null
# one line per case to run: "<case_dir> <mode>" (mode comp | nc; a manifest written before the column existed reads comp)
TODO=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $h["status"]!="DONE"{print $h["case_dir"] " " (("mode" in h) ? $h["mode"] : "comp")}' $OUT/manifest.tsv)
echo "== $(date '+%F %T') run $(echo "$TODO" | grep -c .) cases at PAR $PAR x $T threads (SKIP_TOOLS=${SKIP_TOOLS:-})"
nc_sibling() {   # <case>_nc without a directory: the inputs of <case> (reads, reference, contigs, truth, sources, README)
  local d=$1 base=${1%_nc}
  [ -e "$d/ref.fa" ] && return 0
  [[ "$d" == *_nc ]] && [ -e "$base/ref.fa" ] || return 1
  mkdir -p "$d"
  for f in reads.fq ref.fa ref.fa.fai contigs.txt truth.tsv truth_lift.tsv sources.tsv README.tsv; do
    [ -e "$base/$f" ] && ln -sfn "$(readlink -f "$base/$f")" "$d/$f"
  done
  echo "  made $(basename "$d") beside $(basename "$base") (the nc sibling)"
}
export -f nc_sibling
echo "$TODO" | grep . | xargs -d '\n' -r -P $PAR -I{} bash -c 'd="${1%% *}"; m="${1##* }"; nc_sibling "$d" || true; [ -e "$d/ref.fa" ] || { echo "  no case dir $d (mixture build failed?)"; exit 0; }; [ "$m" = nc ] && export NONCOMP=1; bash bench/run_strain_case.sh "$d" '$T' > /dev/null 2>&1; echo "  $(basename "$d") [$m]: $(cat "$d/STATUS")"' _ {}
python bench/strain_grid.py --outroot $OUT --groups $GRP > /dev/null
[ "${STOP_AFTER:-}" = run ] && exit 0
echo "== $(date '+%F %T') summarize"
python bench/summarize_strain.py $OUT | tee $OUT/summary.txt
conda activate sv_bench
python bench/plot_strain.py $OUT --out ${FIG_DIR:-/groups/banfield/projects/multienv/findel/bench/figures/strain_v1}
