#!/bin/bash
# The tandem-repeat unit-size sweep (shuai 2026-09-29): how does a tandem array's unit size (10-1000 bp)
# affect Finddel? Grid = span {3 kb readable, 20 kb longer than the reads} x divergence {0 exact, 0.02
# approximate VNTR} x AF x seeds; each case's reference carries ALL seven units' arrays (contraction,
# expansion = tandem DUP, mid-array novel INS per unit) plus unique-sequence controls.
# Usage: bench/run_tandem_grid.sh [outroot=results/mac_tandem_v1] ["seeds"="1 2 3"] [parallel=3] [threads=4]
# Env: AFS="1.0 0.5 0.2", SPANS="3000 20000", DIVS="0 0.02", DEPTH=30, HOST_CONTIG=3190_C, SCAFFOLD (host
#      FASTA; default the local susan bundle), CONDA_SH, FINDDEL_ROOT, READ_LENS, SVIM_EXTRA (see run_tandem_case.sh).
# BSD xargs has no -d '\n', so each case becomes its own job script under $ROOT/jobs/.
set -euo pipefail
ROOT=${1:-results/mac_tandem_v1}
SEEDS=${2:-"1 2 3"}
PAR=${3:-3}
T=${4:-4}
AFS=${AFS:-"1.0 0.5 0.2"}
SPANS=${SPANS:-"3000 20000"}
DIVS=${DIVS:-"0 0.02"}
DEPTH=${DEPTH:-30}
HOST_CONTIG=${HOST_CONTIG:-3190_C}
CONDA=${CONDA_SH:-$HOME/miniforge3/etc/profile.d/conda.sh}
cd ${FINDDEL_ROOT:-$HOME/findel}
SCAFFOLD=${SCAFFOLD:-findel_data/susan/CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_scaffold.fa}
source $CONDA && conda activate finddel
mkdir -p $ROOT/jobs
HOST=$ROOT/$HOST_CONTIG.fa
if [ ! -s $HOST ]; then
  samtools faidx $SCAFFOLD CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_$HOST_CONTIG | sed "s/^>.*/>$HOST_CONTIG/" > $HOST && samtools faidx $HOST
fi
MAN=$ROOT/manifest.tsv
printf "case_dir\tset\taf\tdepth\tseed\tevents\tref\trepeats\n" > $MAN
rm -f $ROOT/jobs/*.sh
for span in $SPANS; do for div in $DIVS; do for af in $AFS; do for seed in $SEEDS; do
  out=$ROOT/tandem_sp${span}_d${div}_af${af}_s${seed}
  printf "%s\ttandem_sp%s_d%s\t%s\t%s\t%s\ttandem\t%s\t%s\n" "$out" "$span" "$div" "$af" "$DEPTH" "$seed" "$out/ref.fa" "$out/repeats.tsv" >> $MAN
  cat > $ROOT/jobs/$(basename $out).sh <<EOF
#!/bin/bash
export CONDA_SH=$CONDA FINDDEL_ROOT=$PWD ${READ_LENS:+READ_LENS=$READ_LENS} ${SVIM_EXTRA:+SVIM_EXTRA="$SVIM_EXTRA"}
bash bench/run_tandem_case.sh $HOST $out $span $div $af $DEPTH $T $seed > $out.log 2>&1
EOF
done; done; done; done
N=$(ls $ROOT/jobs/*.sh | wc -l | tr -d ' ')
echo "== $N cases, $PAR in parallel, $T threads each"
ls $ROOT/jobs/*.sh | xargs -n1 -P $PAR bash
echo "== scoring"
python bench/evaluate.py --manifest $MAN --out-dir $ROOT --run mac_tandem
python bench/summarize_tandem.py $ROOT mac_tandem > $ROOT/summary_tandem.txt
echo "== summary in $ROOT/summary_tandem.txt; figure (env sv_bench):"
echo "   python bench/plot_tandem.py --eval-dir $ROOT --run mac_tandem --out-dir /groups/banfield/projects/multienv/findel/bench/figures/tandem_unit"
