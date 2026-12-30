#!/bin/bash
# Multi-allelic insertion benchmark: six cases on the RHZ contig (bench/simulate.py MINS events).
# Usage: bench/run_mins_cases.sh <outroot> [threads]
set -uo pipefail
ROOT=${1:?}; T=${2:-16}
REF=/groups/banfield/projects/multienv/findel/results/geneious_example/ref.fa
cd ${FINDDEL_ROOT:-/home/shuaiw/Finddel}; mkdir -p $ROOT
run() { # name depth events allele_af seed [extra simulate args]
  local name=$1 depth=$2 events=$3 aaf=$4 seed=$5; shift 5
  echo "################ $name  depth=$depth events=$events allele_af=$aaf $*"
  SIM_EXTRA="--allele-af $aaf $*" bash bench/run_sim_case.sh $REF $ROOT/$name 1.0 $depth $T "$events" $seed 2>&1 | grep -v -E "^(Traceback|  File|    )" | sed -n '/^== /,$p'
}
run a_5k_8k          30 "MINS:5000:8000"            0.3,0.3      11
run b_12k_20k        30 "MINS:12000:20000"          0.25,0.25    12
run c_3k_6k_9k       30 "MINS:3000:6000:9000"       0.2,0.2,0.2  13
run d_15k_shared2k   30 "MINS:15000:15000"          0.3,0.3      14 --shared-prefix 2000
run e_5k_8k_af4_1    30 "MINS:5000:8000"            0.4,0.1      15
run f_40k_45k        30 "MINS:40000:45000"          0.3,0.3      16
run g_8k_8k_diffseq  30 "MINS:8000:8000"            0.3,0.3      17
run h_8k_8k_div2pct  30 "MINS:8000:8000"            0.3,0.3      18 --allele-divergence 0.02
# a multi-allelic REPLACEMENT: the one site shape that brings a REP_PAIR with two tail clusters into cmd_extend's
# allele branch (M62; susan 32_C 492620: a replaced interval whose two inserts are longer than the reads, so no
# tail pair bridges in big-events and each allele is closed by its own two walks re-entering at the partner)
run i_rep2800_25kx2  30 "MREP:2800:25000"           0.3,0.3      19
echo "all cases done $(date)"
