#!/bin/bash
# The stress test (shuai 2026-09-23: "try a 1M CPR genome, add 50 IS indel, and 20 normal indel. Loci are randomly
# set"; "the indel AF should be very low, like 0.1-0.3"; "the stress test should be added in the regression tests").
# Backbone: susan 3190_C (Patescibacteriota, Minisyncoccia, 1,024,817 bp, circular), copied to <outroot>/3190_C.fa
# from the susan assembly on first use. bench/simulate_is_family.py injects three IS families (1448 / 1030 / 2540 bp,
# 14 single copies + a tandem and an inverted pair each = 54 copies, >= 8 kb apart) and edits the donor: 25 copies
# absent (IS deletions), 25 copies present only in the donor (IS insertions), 10 novel insertions and 10 deletions of
# 100 bp - 20 kb (--normal-events); every locus fully random (shuai: no spacing; an event may touch another, sit inside
# a fixed IS copy or delete one, deletions may overlap). The population model (shuai: "不同的cell有不同的indel"): 10
# equal-frequency cell haplotypes, every event carried by 1-3 random cells (AF 0.1 / 0.2 / 0.3 per event), events
# overlap freely across cells and never within one; the population read at 100x with the susan read lengths (median
# 2.4 kb), three foreign genomes carrying the families at 20x; seeds 1-3 = 3 cases, 210 truth events. Finddel gets the
# host contig alone as --ref (as bench/run_is_family_case.sh does); MAP_GENOME=1 maps every read against the whole
# community instead (the susan configuration). The earlier design (one donor at AF {0.1, 0.2, 0.3, 0.5}, events >= 3 kb
# apart, 30x) is kept in sim/stress_cpr_gap3k.
# Usage: bench/run_stress_cpr.sh <outroot> ["seeds"=1 2 3] [parallel=3] [threads=16] [redo=no|finddel]
# Env: CELLS (10), CELL_AF (0.1,0.3), DEPTH (100); CIRCLES=1 makes the circle set, PROPHAGE=1 the prophage set, HOSTBLOCK=1 the host-block set (see below); NEAR_PAIRS / SINGLETONS / SHARED_FLANK make the "near" set
# (cases stress_near_cells<K>_d<depth>_s<seed>, simulate_is_family.py --near-pairs / --singletons / --foreign-shared-flank).
# redo=no skips a case whose Finddel and competitor VCFs exist (resumable); redo=finddel reruns the Finddel stages on the
# existing BAMs (the previous outputs are kept in <case>/pre_<tag>/ when PREV_TAG is set). Ends with bench/evaluate.py
# over every finished case of the listed AFs and bench/summarize_stress_cpr.py (IS polymorphisms vs ordinary indels).
set -uo pipefail
ROOT=${1:?outroot}; SEEDS=${2:-"1 2 3"}; PAR=${3:-3}; T=${4:-16}; REDO=${5:-no}
CELLS=${CELLS:-10}; CELL_AF=${CELL_AF:-0.1,0.3}; DEPTH=${DEPTH:-100}
# the "near" set (2026-09-24, the 2678_C inconsistent records): NEAR_PAIRS insertions re-placed 50-450 bp from another
# event, SINGLETONS one-read insertions in pairs, SHARED_FLANK=lo,hi bp of host flank on the foreign single copies
NEAR_PAIRS=${NEAR_PAIRS:-0}; SINGLETONS=${SINGLETONS:-0}; SHARED_FLANK=${SHARED_FLANK:-}
NAME=stress_cells; NEAR=""
if [ "$NEAR_PAIRS" != 0 ] || [ "$SINGLETONS" != 0 ] || [ -n "$SHARED_FLANK" ]; then
  NAME=stress_near_cells; NEAR="--near-pairs $NEAR_PAIRS --singletons $SINGLETONS"; [ -n "$SHARED_FLANK" ] && NEAR="$NEAR --foreign-shared-flank $SHARED_FLANK"
fi
# the compound set (2026-10-03, M78, susan 258_L): COMPOUND=K relative strains of the host lacking 2-4 short pieces
# within a few kb, read at COMPOUND_DEPTH; truth column `hap`, scored by bench/hap_link_report.py (are the records
# of one relative linked by INFO HAP?); cases stress_compound_cells<K>_d<depth>_s<seed>
COMPOUND=${COMPOUND:-0}
if [ "$COMPOUND" != 0 ]; then
  NAME=stress_compound_cells; NEAR="$NEAR --compound-relatives $COMPOUND --compound-depth ${COMPOUND_DEPTH:-3}"
fi
# the circle set (2026-09-25, shuai: prophages "是游离的，可以单独成环，replicate"): CIRCLES=1 adds PROPHAGES prophage-like
# elements (half insertions, half deletions of an element integrated in the reference, 10-50 kb, att core 10-50 bp)
# that also circulate at CIRCLE_CN x the host depth, CIRCLE_ONLY circulating elements never excised, IS_CIRCLES IS
# events that circulate and TANDEM_CONTROLS tandem-dimer insertions with no circle (cases
# stress_circle_cells<K>_d<depth>_s<seed>, simulate_is_family.py --prophages / --circle-only / --is-circles /
# --tandem-controls / --circle-cn); bench/summarize_stress_circle.py scores the CIRCULAR flag.
# Since 2026-09-26 the set also holds the structures behind the run2 false circles (shuai: "把这种复杂的情况加进模拟里面"):
# FOREIGN_DIMERS head-to-tail dimers of non-circulating elements in extra foreign genomes, PARTIAL_COPY deletions whose
# host flank after END repeats the element's start (M58), DUP_EVENTS tandem duplications, RELATED_CIRCLES insertions
# whose element circulates beside a variant sharing its end stretch (M57); CIRCLES_V1=1 makes the set of 2026-09-25.
CIRCLES=${CIRCLES:-0}
if [ "$CIRCLES" != 0 ]; then
  NAME=stress_circle_cells
  NEAR="$NEAR --prophages ${PROPHAGES:-12} --circle-only ${CIRCLE_ONLY:-2} --is-circles ${IS_CIRCLES:-4} --tandem-controls ${TANDEM_CONTROLS:-2} --circle-cn ${CIRCLE_CN:-0,0.2,1,3}"
  if [ "${CIRCLES_V1:-0}" = 0 ]; then
    NEAR="$NEAR --foreign-dimers ${FOREIGN_DIMERS:-4} --partial-copy ${PARTIAL_COPY:-2} --dup-events ${DUP_EVENTS:-3} --related-circles ${RELATED_CIRCLES:-2}"
  fi
fi
# the prophage set (2026-10-04, shuai: M55 / M56 "需要处理。在模拟数据添加这种情况，att core"): PROPHAGE=1 adds 24
# prophage-like INSERTIONS (10-30 kb, no deletions) whose att core length x circle copy number is a full cross,
# att 0 / 12 / 24 / 40 / 60 / 100 bp x cn 0 / 0.2 / 1 / 3 (one element per cell per seed): a core is a direct
# repeat O at both ends of the integrated element (the L junction lies |O| bp before the R junction), a circle is
# O + body read at cn x the host depth; cases stress_prophage_cells<K>_d<depth>_s<seed>, scored per att x cn cell
# by bench/summarize_stress_prophage.py. PROPHAGE_ATT / PROPHAGE_CN / PROPHAGE_LEN override the grid.
PROPHAGE=${PROPHAGE:-0}
if [ "$PROPHAGE" != 0 ]; then
  NAME=stress_prophage_cells
  NEAR="$NEAR --prophages ${PROPHAGES:-24} --prophage-kind ins --att-list ${PROPHAGE_ATT:-0,12,24,40,60,100} --circle-cn ${PROPHAGE_CN:-0,0.2,1,3} --prophage-len ${PROPHAGE_LEN:-10000,30000}"
fi
# the host-block set (2026-10-05, shuai: "插入片段带有宿主自身的片段，这个怎么系统解决？在模拟数据集加上这种模拟，并且放入回归集"):
# HOSTBLOCK=1 adds insertions whose insert carries a copy of host sequence, eight architectures (simulate_is_family.py
# --host-block-spec: copy_paste H1, novel_element_block H2 = M72S / 108_C, block_novel H3, element_adjacent_block H4
# = one-ended transposition, tandem_dup_extra H5 = 3751_L, two_copy_excision H6 = M76, deletion_plus_variant H7 =
# 2526_L's undecidable control, inverted H8), 28 events per seed, block shorter / longer than the reads alternating;
# cases stress_hostblock_cells<K>_d<depth>_s<seed>, scored per architecture by bench/summarize_stress_hostblock.py
# (FP_CATALOG M72 / M74-M77, DESIGN.md "Bounded blocks"). HOSTBLOCK_SPEC / HOSTBLOCK_LEN override the defaults.
HOSTBLOCK=${HOSTBLOCK:-0}
if [ "$HOSTBLOCK" != 0 ]; then
  NAME=stress_hostblock_cells
  NEAR="$NEAR --host-block $HOSTBLOCK"
  [ -n "${HOSTBLOCK_SPEC:-}" ] && NEAR="$NEAR --host-block-spec $HOSTBLOCK_SPEC"
  [ -n "${HOSTBLOCK_LEN:-}" ] && NEAR="$NEAR --host-block-len $HOSTBLOCK_LEN"
fi
cd ${FINDDEL_ROOT:-/home/shuaiw/Finddel}
source bench/vcf_name.sh   # vcf_of: the VCF of a case under either spelling (cases from before the rename)
mkdir -p $ROOT
SUSAN=/home/shuaiw/methylation/curation/data/susan/CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_scaffold.fa
if [ ! -s $ROOT/3190_C.fa ]; then
  source "${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}" && conda activate finddel
  samtools faidx $SUSAN CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_3190_C | sed 's/^>.*/>3190_C/' > $ROOT/3190_C.fa && samtools faidx $ROOT/3190_C.fa
fi
EXTRA="--is-len 1448,1030,2540 --is-copies 14 --copy-gap 8000 --keep-away 0 --is-del 25 --is-ins 25 --normal-events INS:100,INS:300,INS:500,INS:1000,INS:2000,INS:3000,INS:5000,INS:8000,INS:12000,INS:20000,DEL:100,DEL:300,DEL:500,DEL:1000,DEL:2000,DEL:3000,DEL:5000,DEL:8000,DEL:12000,DEL:20000 --cells $CELLS --cell-af $CELL_AF $NEAR"
JOBS=$ROOT/jobs.txt; : > $JOBS
for seed in $SEEDS; do
  out=$ROOT/${NAME}${CELLS}_d${DEPTH}_s$seed
  if [ "$REDO" = no ] && [ -s "$(vcf_of $out/sim)" ] && [ -s $out/tools/svim/variants.vcf ]; then continue; fi
  if [ -n "${PREV_TAG:-}" ] && [ -s "$(vcf_of $out/sim)" ]; then
    mkdir -p $out/pre_$PREV_TAG
    cp -p $out/sim.big1k.tsv $out/sim.ins.fa $out/sim.extended.tsv $out/sim.extended.fa $out/sim.refined.tsv "$(vcf_of $out/sim)" $out/bigevents.log $out/extend.log $out/refine.log $out/vcf.log $out/pre_$PREV_TAG/ 2>/dev/null
  fi
  # the AF argument (0.5) is ignored in cells mode (every event has its own AF = carrier cells / CELLS)
  echo "bash bench/run_is_family_case.sh $ROOT/3190_C.fa $out 0.5 $DEPTH $T 1 $seed 20 \"$EXTRA\" > $out.log 2>&1" >> $JOBS
done
echo "start $(date): $(wc -l < $JOBS) cases, $PAR in parallel, $T threads each, code $(pwd)"
xargs -d '\n' -n 1 -P $PAR bash -c < $JOBS
MAN=$ROOT/manifest.tsv
printf "case_dir\tset\taf\tdepth\tseed\tevents\tref\trepeats\tfragments\tforeign_depth\n" > $MAN
for seed in $SEEDS; do
  out=$ROOT/${NAME}${CELLS}_d${DEPTH}_s$seed
  [ -s "$(vcf_of $out/sim)" ] || continue
  printf "%s\tstress_cpr\tcells\t%s\t%s\t%s\t%s\t%s\t1\t20\n" $out $DEPTH $seed "50_IS_20_ordinary" $out/ref.fa $out/repeats.tsv >> $MAN
done
source "${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}" && conda activate finddel
python bench/evaluate.py --manifest $MAN --out-dir $ROOT --run stress_cpr 2>&1 | tail -60
python bench/summarize_stress_cpr.py $ROOT > $ROOT/summary_by_class.txt 2>&1; head -40 $ROOT/summary_by_class.txt
if [ "$PROPHAGE" != 0 ]; then
  python bench/summarize_stress_prophage.py $ROOT > $ROOT/summary_prophage.txt 2>&1; head -80 $ROOT/summary_prophage.txt
fi
if [ "$CIRCLES" != 0 ]; then
  python bench/summarize_stress_circle.py $ROOT > $ROOT/summary_circle.txt 2>&1; head -60 $ROOT/summary_circle.txt
fi
if [ "$HOSTBLOCK" != 0 ]; then
  python bench/summarize_stress_hostblock.py $ROOT > $ROOT/summary_hostblock.txt 2>&1; head -80 $ROOT/summary_hostblock.txt
fi
echo "done $(date)"
