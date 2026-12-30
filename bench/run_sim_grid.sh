#!/bin/bash
# Simulation grid (shuai, 2026-09-18): Finddel vs sniffles2 / cuteSV / SVIM on the repeat-laden RHZ reference,
# 14 events per case (INS / DEL 100 bp - 30 kb, REP, INV), AF {1.0 0.5 0.3 0.2 0.1} x depth {10 20 30 50} x SEEDS,
# plus the long-event cases (50 / 100 kb INS and DEL). Every case runs bench/run_sim_case.sh (one plain minimap2 BAM
# shared by all callers), then bench/evaluate.py scores the whole grid (precision / recall / F1, strata, source data).
# Usage: bench/run_sim_grid.sh <outroot> [parallel_cases=4] [threads_per_case=4] [only=main|long|all] [redo=no|finddel]
#        [shared_ref=no|<ref.fa>:<repeats.tsv>]
#        env SEEDS="1 2 3" LONG_SEEDS="1 2" to run a smaller grid
#
# TEN SEEDS (shuai, 2026-09-19). A seed is one genome layout, so the number of seeds is the number of INDEPENDENT
# LOCI per event type: with three seeds the INV and REP columns of the whole grid rested on three loci each, and one
# awkward repeat context set them. The AF x depth cases of a seed are now independent read draws of those loci
# (bench/simulate.py, the `reads-` stream), which is a different axis: it makes each case an independent sample of
# the same locus, not of another locus.
# redo=finddel re-runs every case through run_sim_case.sh, whose stage checks skip the existing simulation, BAM and
# competitor VCFs: only the Finddel stages and the evaluation are recomputed (e.g. after a Finddel code change).
#
# ONE REPEAT LAYOUT PER SEED (shuai, 2026-09-18). bench/simulate.py places events from the seed alone, so the 20
# AF x depth cases of a seed share their loci; with one fixed reference all three seeds also shared one repeat
# layout, and every residual miss of the v1 grid sat inside the SAME 25 kb 2-copy feature. Each seed now gets its
# own reference built by bench/add_repeats.py --seed <seed> from the same specification, so a single repeat draw
# cannot decide the per-type numbers. Pass shared_ref=<ref.fa>:<repeats.tsv> to reproduce the old single-reference
# grid instead.
set -uo pipefail
ROOT=${1:?outroot}; PAR=${2:-4}; T=${3:-4}; ONLY=${4:-all}; REDO=${5:-no}; SHARED=${6:-no}
BASE_REF=/groups/banfield/projects/multienv/findel/results/geneious_example/ref.fa    # RHZ contig, 1,018,257 bp
# Specification of the injected repeats. EVERY AMBIGUOUS STRETCH IS SHORTER THAN THE READS (shuai, 2026-09-19):
# the interspersed unit, the whole tandem array and the inverted segment are all <= 4 kb against a read length
# distribution of median 7.6 kb (p10 5.2 kb, p90 11.7 kb, real_read_lengths.txt), so a read can always carry the
# repeat plus unique flank and the event inside it is placeable in principle. The previous grid used 15-25 kb
# identical features, longer than any read: an event with both breakpoints inside one of them cannot be located by
# ANY read-based method, and those loci (INS 131834 / 611312 / 722631, DEL 746409, INV 1300755) were most of what
# was still missing. Copy numbers were raised to keep the repeat load (~13 % of the contig, 53 features).
SPEC_INTER="4000x5:0.0,3500x4:0.0,3000x6:0.1,2500x8:0.15,2000x10:0.0,1500x12:0.03"
SPEC_TANDEM="1000x4:0.0,600x6:0.02,300x12:0.0,100x40:0.0,60x60:0.0"
SPEC_INV="4000:3000:0.0,2500:2000:0.0,1500:5000:0.01"
cd ${FINDDEL_ROOT:-/home/shuaiw/Finddel}
source bench/vcf_name.sh   # vcf_of: the VCF of a case under either spelling (cases from before the rename)
mkdir -p $ROOT $ROOT/refs
source "${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}" && conda activate finddel
seed_ref() {   # seed -> echoes "<ref.fa> <repeats.tsv>", building them once
  local seed=$1
  if [ "$SHARED" != no ]; then echo "${SHARED%%:*} ${SHARED##*:}"; return; fi
  local rf=$ROOT/refs/ref_s${seed}.fa rt=$ROOT/refs/repeats_s${seed}.tsv
  if [ ! -s $rf ] || [ ! -s $rt ]; then
    if ! python bench/add_repeats.py --ref $BASE_REF --out $rf --tsv $rt --seed $seed \
         --interspersed "$SPEC_INTER" --tandem "$SPEC_TANDEM" --inverted "$SPEC_INV" > $ROOT/refs/ref_s${seed}.log 2>&1; then
      echo "add_repeats failed for seed $seed, see $ROOT/refs/ref_s${seed}.log" >&2; exit 1
    fi
    samtools faidx $rf
  fi
  echo "$rf $rt"
}
EV_MAIN="INS:100,INS:300,INS:1000,INS:3000,INS:10000,INS:30000,DEL:100,DEL:300,DEL:1000,DEL:3000,DEL:10000,DEL:30000,REP:5000:3000,INV:8000"
EV_LONG="INS:50000,DEL:50000,INS:100000,DEL:100000"
MAN=$ROOT/manifest.tsv; JOBS=$ROOT/jobs.txt
printf "case_dir\tset\taf\tdepth\tseed\tevents\tref\trepeats\n" > $MAN; : > $JOBS
add() { # set af depth seed events extend_args
  local set=$1 af=$2 d=$3 seed=$4 ev=$5 ext=$6
  local name=${set}_af${af}_d${d}_s${seed}; local out=$ROOT/$name
  local REF RE; read -r REF RE <<< "$(seed_ref $seed)"
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" $out $set $af $d $seed "$ev" $REF $RE >> $MAN
  [ "$REDO" = no ] && [ -s "$(vcf_of $out/sim)" ] && [ -s $out/tools/svim/variants.vcf ] && return   # resumable
  # one job per line, executed by `bash -c` on the whole line (xargs -d '\n' keeps the quotes: with -I{} xargs stripped
  # them, '' vanished and 60000 became extend's argument, "--max-rounds 100 ..." fell apart; grid_v1 first run)
  echo "bash bench/run_sim_case.sh $REF $out $af $d $T '$ev' $seed '$ext' 60000 > $out.log 2>&1" >> $JOBS
}
SEEDS=${SEEDS:-"1 2 3 4 5 6 7 8 9 10"}
LONG_SEEDS=${LONG_SEEDS:-"1 2 3 4"}
if [ "$ONLY" != "long" ]; then
  for af in 1.0 0.5 0.3 0.2 0.1; do for d in 10 20 30 50; do for s in $SEEDS; do add main $af $d $s "$EV_MAIN" ""; done; done; done
fi
if [ "$ONLY" != "main" ]; then
  for af in 1.0 0.3; do for s in $LONG_SEEDS; do add long $af 30 $s "$EV_LONG" "--max-rounds 100 --max-len 500000"; done; done
fi
echo "grid: $(($(wc -l < $MAN) - 1)) cases in manifest, $(wc -l < $JOBS) to run, $PAR at a time x $T threads; start $(date)"
xargs -P $PAR -d '\n' -n 1 bash -c < $JOBS
echo "cases done $(date); evaluating"
python bench/evaluate.py --manifest $MAN --run "$(basename $ROOT)" --out-dir $ROOT   # repeats.tsv per case, from the manifest
echo "grid done $(date)"
