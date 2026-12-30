#!/bin/bash
# The spike-in grid: InDels spiked into REAL reads of one host contig (bench/simulate_spikein.py) at several allele
# fractions and seeds, plus the BACKGROUND arm (af 0: the unedited reads, the host's own real records), every case
# through bench/run_spikein_case.sh, scored by bench/evaluate.py and bench/summarize_spikein.py.
# Usage: bench/run_spikein_grid.sh <outroot> [parallel=2] [threads=4]
# Env (required): HOST_BAM HOST_CONTIG REF; DONOR_BAM DONORS EVENTS as run_spikein_case.sh; AFS (default
#      "0.5 0.3 0.2 0.1"), SEEDS (default "1 2 3"), DEPTH (label only; default from samtools coverage of the host),
#      RUN (evaluate.py run name, default mac_spikein), SIM_EXTRA, SVIM_EXTRA, SKIP_TOOLS, FINDDEL_ROOT, CONDA_SH.
set -euo pipefail
ROOT=$1; PAR=${2:-2}; T=${3:-4}
AFS=${AFS:-"0.5 0.3 0.2 0.1"}; SEEDS=${SEEDS:-"1 2 3"}; RUN=${RUN:-mac_spikein}
CONDA=${CONDA_SH:-$HOME/miniforge3/etc/profile.d/conda.sh}
: "${HOST_BAM:?}" "${HOST_CONTIG:?}" "${REF:?}"
cd ${FINDDEL_ROOT:-$HOME/findel}
mkdir -p $ROOT/cases $ROOT/jobs
source $CONDA && conda activate finddel
{ git rev-parse HEAD; git status --short | grep -E "^.M (finddel|bench)/" || true; } > $ROOT/CODE_HASH.txt
if [ -z "${DEPTH:-}" ]; then
  FULL=$(grep -m1 -E "\s|_${HOST_CONTIG}$|^${HOST_CONTIG}$" <(samtools idxstats $HOST_BAM | cut -f1) || true)
  DEPTH=$(samtools coverage -r "$FULL" $HOST_BAM 2>/dev/null | awk 'NR==2{printf "%.0f", $7}')
  DEPTH=${DEPTH:-0}
fi
MAN=$ROOT/manifest.tsv
printf "case_dir\tset\taf\tdepth\tseed\tevents\tref\trepeats\n" > $MAN
rm -f $ROOT/jobs/*.sh
EXPORTS="export CONDA_SH=$CONDA FINDDEL_ROOT=$PWD OBJC_DISABLE_INITIALIZE_FORK_SAFETY=YES HOST_BAM=$HOST_BAM HOST_CONTIG=$HOST_CONTIG REF=$REF ${DONOR_BAM:+DONOR_BAM=$DONOR_BAM} ${DONORS:+DONORS=$DONORS} ${EVENTS:+EVENTS=$EVENTS} ${SIM_EXTRA:+SIM_EXTRA=\"$SIM_EXTRA\"} ${SVIM_EXTRA:+SVIM_EXTRA=\"$SVIM_EXTRA\"} ${SKIP_TOOLS:+SKIP_TOOLS=1} ${MI:+MI=$MI} ${MS:+MS=$MS}"
# the background arm first (its records class the spike-in cases' non-truth records)
BG=$ROOT/cases/background
printf '#!/bin/bash\n%s\nbash bench/run_spikein_case.sh %s 0 0 %s > %s.log 2>&1\n' "$EXPORTS" "$BG" "$T" "$BG" > $ROOT/jobs/00_background.sh
for af in $AFS; do for seed in $SEEDS; do
  name=spk_af${af}_s${seed}; out=$ROOT/cases/$name
  printf "%s\tspikein\t%s\t%s\t%s\tspikein\t%s\t\n" "$out" "$af" "$DEPTH" "$seed" "$out/ref.fa" >> $MAN
  printf '#!/bin/bash\n%s\nbash bench/run_spikein_case.sh %s %s %s %s > %s.log 2>&1\n' "$EXPORTS" "$out" "$af" "$seed" "$T" "$out" > $ROOT/jobs/$name.sh
done; done
N=$(ls $ROOT/jobs/*.sh | wc -l | tr -d ' ')
echo "== $N cases (incl. background), $PAR in parallel, $T threads each, host depth $DEPTH"
ls $ROOT/jobs/*.sh | xargs -n1 -P $PAR bash
echo "== scoring"
python bench/evaluate.py --manifest $MAN --out-dir $ROOT --run $RUN
python bench/summarize_spikein.py $ROOT $RUN $MAN > $ROOT/summary_spikein.txt
# second scoring with Finddel's LOW_IDENTITY records kept (the susan / run2 reporting convention: the flag is information)
python bench/evaluate.py --manifest $MAN --out-dir $ROOT --run ${RUN}_lowid --keep-filter LOW_IDENTITY > $ROOT/evaluate_lowid.log
python bench/summarize_spikein.py $ROOT ${RUN}_lowid $MAN > $ROOT/summary_spikein_lowid.txt
cat $ROOT/summary_spikein.txt
echo "== with LOW_IDENTITY kept (Finddel only differs):"; grep -A7 "recall by caller x AF" $ROOT/summary_spikein_lowid.txt
