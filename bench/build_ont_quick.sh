#!/bin/bash
# Builds the `ont_quick` regression set (2026-12-13): the quick-set cases that bench/simulate.py ALONE can rebuild,
# re-simulated with the Nanopore R10.4.1 read model (`--read-model ontq:<profile>`: qualities coupled to the errors,
# read lengths from the profile, so NO --read-lengths) and mapped the way the Nanopore pipeline maps
# (`finddel map --platform ont`: minimap2 lr:hq, one genome, no secondaries, qualities kept in the BAM).
# The ladder (bench/run_ladder.sh set ont_quick) reruns only the Finddel stages on these files; it never re-simulates.
# Usage: bench/build_ont_quick.sh [<outroot>=$DATA/sim/ont_quick_v1] [threads=8]
# Every case = the command of its source case (bench/run_sim_grid.sh `add`, bench/run_mins_cases.sh `run`,
# bench/run_fp_case.sh with the events / seed of sim/round26/fp.log) with the read model swapped. Positions are drawn
# from the seed alone, so each case's truth.tsv must equal its source case's (columns contig .. af); a mismatch FAILS
# the case (the proof that the architecture is the source case's). Resumable: a case with sim.bam.bai is skipped.
# Output: <outroot>/<case>/{reads.fq, sim.bam(.bai), truth.tsv, donor.fa, simulate.log, map.log}, <outroot>/manifest.tsv
# (case_dir set af depth seed events ref repeats source_case extend_args; "-" = empty, bash `read` collapses empty tab fields: bench/run_ladder.sh list_set / write_manifest
# read it) and commands.tsv.
set -uo pipefail
DATA=/groups/banfield/projects/multienv/findel
OUT=${1:-$DATA/sim/ont_quick_v1}; T=${2:-8}
PROFILE=${ONTQ_PROFILE:-$DATA/sim/readmodel_ont/ontq_AF8.json}
S=$DATA/sim
RHZ=$DATA/results/geneious_example/ref.fa
FPREF=$S/fp_repeats_v2/ref_repeats.fa; FPREP=$S/fp_repeats_v2/repeats.tsv
cd ${FINDDEL_ROOT:-$(cd $(dirname $(readlink -f $0))/.. && pwd)}
source "${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}" && conda activate finddel
mkdir -p $OUT
EV_MAIN="INS:100,INS:300,INS:1000,INS:3000,INS:10000,INS:30000,DEL:100,DEL:300,DEL:1000,DEL:3000,DEL:10000,DEL:30000,REP:5000:3000,INV:8000"
EV_LONG="INS:50000,DEL:50000,INS:100000,DEL:100000"
LONGX="--max-rounds 100 --max-len 500000"   # bench/run_sim_grid.sh: the long set's extend arguments
MAN=$OUT/manifest.tsv
printf "case_dir\tset\taf\tdepth\tseed\tevents\tref\trepeats\tsource_case\textend_args\n" > $MAN
FAILED=""
# build <case> <source case dir> <ref> <repeats|-> <events> <af> <depth> <seed> <extend args|-> [simulate.py extra...]
build() {
  local name=$1 src=$2 ref=$3 rep=$4 ev=$5 af=$6 depth=$7 seed=$8 ext=$9; shift 9
  local cd=$OUT/$name
  printf "%s\tont_quick\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" $cd $af $depth $seed "$ev" $ref "${rep:--}" $src "${ext:--}" >> $MAN
  if [ -s $cd/sim.bam.bai ] && [ -s $cd/truth.tsv ]; then echo "skip $name (built)"; return; fi
  mkdir -p $cd
  echo "== $name: $(date '+%T')"
  # the exact commands (also in commands.tsv)
  local SIM="python bench/simulate.py --ref $ref --out $cd --events $ev --depth $depth --af $af --seed $seed --min-gap 60000 --read-model ontq:$PROFILE $*"
  local MAP="python -m finddel.cli map --platform ont --ref $ref --reads $cd/reads.fq -o $cd/sim.bam --threads $T"
  printf "%s\t%s\t%s\n" $name "$SIM" "$MAP" >> $OUT/commands.tsv
  $SIM > $cd/simulate.log 2>&1 || { echo "  simulate FAILED: $cd/simulate.log"; FAILED="$FAILED $name"; return; }
  $MAP 2> $cd/map.log || { echo "  map FAILED: $cd/map.log"; FAILED="$FAILED $name"; return; }
  [ -s $cd/sim.bam.bai ] || samtools index $cd/sim.bam
  # architecture check against the source case: same events at the same positions (the seed draws them)
  if ! diff <(cut -f1-7 $src/truth.tsv) <(cut -f1-7 $cd/truth.tsv) > $cd/truth_vs_source.diff; then
    echo "  truth differs from $src: $cd/truth_vs_source.diff"; FAILED="$FAILED $name(truth)"; return
  fi
  local nreads mapped
  nreads=$(( $(wc -l < $cd/reads.fq) / 4 ))
  mapped=$(samtools view -c -F 0x904 $cd/sim.bam)
  printf "%s\treads %s primary_mapped %s\n" $name $nreads $mapped >> $OUT/build_summary.tsv
}
: >> $OUT/commands.tsv; : >> $OUT/build_summary.tsv
G=$S/grid_v4
# grid_v4 cases (bench/run_sim_grid.sh): one repeat-laden reference per seed (grid_v4/refs/ref_s<seed>.fa)
grid() { # <grid case> <set main|long> <af> <depth> <seed>
  local c=$1 set=$2 af=$3 d=$4 s=$5 ev=$EV_MAIN ext=-
  [ $set = long ] && { ev=$EV_LONG; ext=$LONGX; }
  build grid_$c $G/$c $G/refs/ref_s$s.fa $G/refs/repeats_s$s.tsv $ev $af $d $s "$ext"
}
grid long_af1.0_d30_s1 long 1.0 30 1
grid main_af1.0_d30_s1 main 1.0 30 1
grid main_af0.5_d30_s1 main 0.5 30 1
grid main_af0.3_d30_s2 main 0.3 30 2
grid main_af0.2_d10_s2 main 0.2 10 2
grid main_af0.1_d20_s3 main 0.1 20 3
grid main_af1.0_d20_s6 main 1.0 20 6
# mins (bench/run_mins_cases.sh; run_sim_case.sh passes AF 1.0, seed from the call, SIM_EXTRA = --allele-af + extras)
M=$S/round26/mins
build mins_e_5k_8k_af4_1 $M/e_5k_8k_af4_1 $RHZ - MINS:5000:8000 1.0 30 15 - --allele-af 0.4,0.1
build mins_f_40k_45k $M/f_40k_45k $RHZ - MINS:40000:45000 1.0 30 16 - --allele-af 0.3,0.3
build mins_h_8k_8k_div2pct $M/h_8k_8k_div2pct $RHZ - MINS:8000:8000 1.0 30 18 - --allele-af 0.3,0.3 --allele-divergence 0.02
# fp (bench/run_fp_case.sh, events / seed 7 from sim/round26/fp.log): the repeat-laden reference without / with events
F=$S/round26/fp
build fp_d100_none $F/d100_none $FPREF $FPREP NONE 1.0 100 7 -
build fp_d30_events $F/d30_events $FPREF $FPREP INS:12000,REP:10000:8000,INS:3000,INV:5000,INS:35000,DEL:25000,DEL:5000 1.0 30 7 -
echo "built $(wc -l < $MAN) manifest rows (header included); failed:${FAILED:- none}"
[ -z "$FAILED" ]
