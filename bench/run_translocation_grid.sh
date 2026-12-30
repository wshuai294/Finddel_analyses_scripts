#!/bin/bash
# The translocation grid (shuai 2026-09-30): a contig segment cut (TRA) or copied (DDUP) and pasted elsewhere,
# forward / inverted, 1 / 4 / 15 kb, near (3-8 kb) / far (100-400 kb), plus an independent DEL and INS per case
# and (SIM_EXTRA) the M72 shape. Grid = AF x seeds at DEPTH on one host contig (bench/simulate_translocation.py).
# Two arms on the SAME simulations: the code under test (cases/<case>, with the competitors) and an optional
# baseline snapshot (BASELINE=<dir with a finddel/ tree>, Finddel only, in base/<case>, sharing BAM / signals input).
# Usage: bench/run_translocation_grid.sh [outroot=results/mac_translocation_v1] ["seeds"="1 2"] [parallel=3] [threads=4]
# Env: AFS="1.0 0.5 0.2", DEPTH=30, HOST_CONTIG=3190_C, SCAFFOLD, SIM_EXTRA="--m72 2", BASELINE, CONDA_SH,
#      FINDDEL_ROOT, READ_LENS, SVIM_EXTRA.
set -euo pipefail
ROOT=${1:-results/mac_translocation_v1}
SEEDS=${2:-"1 2"}
PAR=${3:-3}
T=${4:-4}
AFS=${AFS:-"1.0 0.5 0.2"}
DEPTH=${DEPTH:-30}
HOST_CONTIG=${HOST_CONTIG:-3190_C}
SIM_EXTRA=${SIM_EXTRA:---m72 2}
CONDA=${CONDA_SH:-$HOME/miniforge3/etc/profile.d/conda.sh}
cd ${FINDDEL_ROOT:-$HOME/findel}
SCAFFOLD=${SCAFFOLD:-findel_data/susan/CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_scaffold.fa}
source $CONDA && conda activate finddel
mkdir -p $ROOT/jobs $ROOT/cases
HOST=$ROOT/$HOST_CONTIG.fa
if [ ! -s $HOST ]; then
  samtools faidx $SCAFFOLD CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_$HOST_CONTIG | sed "s/^>.*/>$HOST_CONTIG/" > $HOST && samtools faidx $HOST
fi
MAN=$ROOT/manifest.tsv; MANB=$ROOT/manifest_base.tsv
printf "case_dir\tset\taf\tdepth\tseed\tevents\tref\trepeats\n" | tee $MAN > $MANB
rm -f $ROOT/jobs/*.sh
for af in $AFS; do for seed in $SEEDS; do
  name=tra_af${af}_s${seed}; out=$ROOT/cases/$name; base=$ROOT/base/$name
  printf "%s\ttra\t%s\t%s\t%s\ttranslocation\t%s\t\n" "$out" "$af" "$DEPTH" "$seed" "$out/ref.fa" >> $MAN
  printf "%s\ttra\t%s\t%s\t%s\ttranslocation\t%s\t\n" "$base" "$af" "$DEPTH" "$seed" "$out/ref.fa" >> $MANB
  cat > $ROOT/jobs/$name.sh <<EOF
#!/bin/bash
export CONDA_SH=$CONDA FINDDEL_ROOT=$PWD OBJC_DISABLE_INITIALIZE_FORK_SAFETY=YES SIM_EXTRA="$SIM_EXTRA" ${READ_LENS:+READ_LENS=$READ_LENS} ${SVIM_EXTRA:+SVIM_EXTRA="$SVIM_EXTRA"}
bash bench/run_translocation_case.sh $HOST $out $af $DEPTH $T $seed > $out.log 2>&1
if [ -n "${BASELINE:-}" ]; then
  mkdir -p $base && for f in ref.fa ref.fa.fai reads.fq sim.bam sim.bam.bai truth.tsv donor.fa tools; do ln -sfn $PWD/$out/\$f $base/\$f; done
  FINDDEL_ROOT=${BASELINE:-} SKIP_TOOLS=1 bash bench/run_translocation_case.sh $HOST $PWD/$base $af $DEPTH $T $seed > $base.log 2>&1
fi
EOF
done; done
N=$(ls $ROOT/jobs/*.sh | wc -l | tr -d ' ')
echo "== $N cases, $PAR in parallel, $T threads each"
ls $ROOT/jobs/*.sh | xargs -n1 -P $PAR bash
echo "== scoring"
python bench/evaluate.py --manifest $MAN --out-dir $ROOT --run mac_tra
python bench/summarize_translocation.py $ROOT mac_tra $MAN > $ROOT/summary_translocation.txt
if [ -n "${BASELINE:-}" ]; then
  python bench/evaluate.py --manifest $MANB --out-dir $ROOT --run mac_tra_base
  python bench/summarize_translocation.py $ROOT mac_tra_base $MANB > $ROOT/summary_translocation_base.txt
fi
echo "== summaries in $ROOT/summary_translocation*.txt"
