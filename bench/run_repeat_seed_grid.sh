#!/bin/bash
# The two round-14 mechanisms of DESIGN.md 2026-09-22 as simulations (bench/simulate_is_family.py extensions):
#   set "cargo"  (2256_C): the donor carries [IS-][cargo_true][IS+] (cargo 0 / 1 kb / 5 kb novel bp) at AF 0.1 / 0.3
#                in a host with the family (9 single + tandem + inverted); three foreign genomes carrying
#                [IS-][cargo 30-50 kb][IS+][1.5 kb][IS+] at 20x (or 0x = the control arm that prices the fix);
#                susan read lengths (median 2.4 kb) and the grid's (median 7.6 kb).
#   set "single" (4_C): the analysed fragment holds exactly ONE copy of the family, the donor inserts copies 10 / 30 /
#                100 kb downstream of it (optionally with the copy itself deleted), the other copies and three
#                foreign genomes at 20x elsewhere; reads mapped NON-competitively against the whole genome.fa
#                (MAP_GENOME=1) and analysed on the one fragment - the susan configuration.
# Usage: bench/run_repeat_seed_grid.sh <outroot> [parallel=4] [threads_per_case=8]
# Resumable like bench/run_is_family_grid.sh; ends with bench/evaluate.py over the manifest (run repeat_seed).
set -uo pipefail
ROOT=${1:?outroot}; PAR=${2:-4}; T=${3:-8}
BASE_REF=/groups/banfield/projects/multienv/findel/results/geneious_example/ref.fa    # RHZ contig, 1,018,257 bp
cd ${FINDDEL_ROOT:-/home/shuaiw/Finddel}
source bench/vcf_name.sh   # vcf_of: the VCF of a case under either spelling (cases from before the rename)
mkdir -p $ROOT
MAN=$ROOT/manifest.tsv; JOBS=$ROOT/jobs.txt
printf "case_dir\tset\taf\tdepth\tseed\tevents\tref\trepeats\tfragments\tforeign_depth\n" > $MAN; : > $JOBS
for lens in susan long; do
  RL=$([ $lens = susan ] && echo /groups/banfield/projects/multienv/findel/sim/susan_read_lengths.txt || echo none)
  for fd in 0 20; do for cargo in 0 1000 5000; do for af in 0.1 0.3; do
    name=cargo${cargo}_af${af}_fd${fd}_${lens}; out=$ROOT/$name
    printf "%s\tcargo\t%s\t30\t1\t%s\t%s\t%s\t1\t%s\n" $out $af "cargo_between_copies" $out/ref.fa $out/repeats.tsv $fd >> $MAN
    [ -s "$(vcf_of $out/sim)" ] && [ -s $out/tools/svim/variants.vcf ] && continue
    echo "READ_LENS=$RL bash bench/run_is_family_case.sh $BASE_REF $out $af 30 $T 1 1 $fd '--cargo-ins $cargo --cargo-foreign 3 --is-ins 1 --is-del 1' > $out.log 2>&1" >> $JOBS
  done; done; done
  for del in 0 1; do for af in 0.1 0.5; do for seed in 1 2; do
    name=single_af${af}_del${del}_${lens}_s${seed}; out=$ROOT/$name
    printf "%s\tsingle\t%s\t30\t%s\t%s\t%s\t%s\t4\t20\n" $out $af $seed "single_copy_fragment" $out/ref.fa $out/repeats.tsv >> $MAN
    [ -s "$(vcf_of $out/sim)" ] && [ -s $out/tools/svim/variants.vcf ] && continue
    D=$([ $del = 1 ] && echo "--del-single-copy" || echo "--is-del 0")
    echo "READ_LENS=$RL MAP_GENOME=1 bash bench/run_is_family_case.sh $BASE_REF $out $af 30 $T 4 $seed 20 '--analysed single --ins-near-copy 10000,30000,100000 --is-copies 4 --is-ins 0 $D' > $out.log 2>&1" >> $JOBS
  done; done; done
done
echo "$(wc -l < $JOBS) cases to run, $PAR in parallel with $T threads each"
xargs -d '\n' -n 1 -P $PAR bash -c < $JOBS
source "${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}" && conda activate finddel
python bench/evaluate.py --manifest $MAN --out-dir $ROOT --run repeat_seed 2>&1 | tail -40
