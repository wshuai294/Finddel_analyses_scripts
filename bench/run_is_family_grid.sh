#!/bin/bash
# The IS-family grid: seeds x fragments {1,4} x foreign_depth {0,20} x depth {10,30}, AF 0.5, one arm of code.
# Usage: bench/run_is_family_grid.sh <outroot> [parallel=4] [threads_per_case=8] [redo=no|finddel]
# redo=no: a case with every output (Finddel and the four competitor VCFs) is skipped, a case with only Finddel's
# output gets the competitors added (SKIP_FINDDEL=1); redo=finddel reruns the Finddel stages everywhere. Ends with
# bench/evaluate.py over the manifest for Finddel, sniffles2 (default / best-effort), cuteSV and SVIM.
set -uo pipefail
ROOT=${1:?outroot}; PAR=${2:-4}; T=${3:-8}; REDO=${4:-no}
BASE_REF=/groups/banfield/projects/multienv/findel/results/geneious_example/ref.fa    # RHZ contig, 1,018,257 bp
cd ${FINDDEL_ROOT:-/home/shuaiw/Finddel}
source bench/vcf_name.sh   # vcf_of: the VCF of a case under either spelling (cases from before the rename)
mkdir -p $ROOT
MAN=$ROOT/manifest.tsv; JOBS=$ROOT/jobs.txt
printf "case_dir\tset\taf\tdepth\tseed\tevents\tref\trepeats\tfragments\tforeign_depth\n" > $MAN; : > $JOBS
for seed in 1 2 3; do for frag in 1 4; do for fd in 0 20; do for d in 10 30; do
  name=isfam_f${frag}_fd${fd}_d${d}_s${seed}; out=$ROOT/$name
  printf "%s\tis_family\t0.5\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" $out $d $seed "IS_polymorphic_copies" $out/ref.fa $out/repeats.tsv $frag $fd >> $MAN
  [ "$REDO" = no ] && [ -s "$(vcf_of $out/sim)" ] && [ -s $out/tools/svim/variants.vcf ] && [ -s $out/tools/cutesv/cutesv.vcf ] && continue
  skip=$([ "$REDO" = no ] && echo 1 || echo 0)
  echo "SKIP_FINDDEL=$skip bash bench/run_is_family_case.sh $BASE_REF $out 0.5 $d $T $frag $seed $fd > $out.log 2>&1" >> $JOBS
done; done; done; done
echo "$(wc -l < $JOBS) cases to run, $PAR in parallel with $T threads each"
xargs -d '\n' -n 1 -P $PAR bash -c < $JOBS
source "${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}" && conda activate finddel
python bench/evaluate.py --manifest $MAN --out-dir $ROOT --run is_family 2>&1 | tail -40
