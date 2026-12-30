#!/bin/bash
# A release that grew: compute only what is new, join it to the base (shuai 2026-11-16: "新的计算只集中在新的 genome 上，
# 已有的 genome 不要重复计算"). First run: base 2026-11-11 (2,167 genomes) + the public-environment runs -> 2026-11-16.
#
# Releases from 2026-11-20 on are built WITHOUT the excluded asthma cohort (shuai 2026-11-20; EXCLUDED_SAMPLE_PREFIXES of
# bench/release_complete_indels.py: `--drop-excluded <base> <new>`, and bench/release_ie_subset.py for the context folder,
# which keeps the record ids). The next increment takes 2026-11-20 as its base (BREL = BSIDES = 2026-11-20); a genome of
# an excluded sample is skipped by the build and listed in genomes_not_included.tsv.
# 2026-12-13: release 2026-12-13 = 2026-11-24 without the SR-VP second assemblies of run2 soil samples (the same
# `--drop-excluded`, EXCLUDED_ASSEMBLY_DIRS; context folder indel_mobility_gene_2026-12-13_sides by release_ie_subset.py).
# The next increment takes 2026-12-13 as its base.
#
# Usage (login node, ~25 min, <= 16 threads; no SLURM):
#   bash scripts/release_increment.sh <base release date> <base sides date> <base loot date> <base enrichment date> <new date>
#   bash scripts/release_increment.sh 2026-11-11 2026-11-13 2026-11-11 2026-11-13 2026-11-16
# Before it: add the new runs / datasets to SETS (and PUBLIC) of bench/release_complete_indels.py and their habitat
# labels to HAB_SHORT / HAB_COLORS of bench/release_stats.py; refresh the sample table (python bench/dataset_table.py).
# A genome of a PUBLIC set enters only with BOTH its final VCF and its annotation (genomes_not_included.tsv lists the
# others); the next run of this script takes the new release as the base and adds them.
#
# Per record / per genome (run on the delta only):   gene calling around the records, the three HMM searches,
#   tRNAscan-SE on the empty sites, the LOOT cmsearch on genomes and InDel sequences, gene calling and family
#   assignment of the new CPR proteins.
# On all records together (run on the joined folders): the sequence clusters (non-redundant elements), the release
#   statistics, the depth regression, the LSR tree, the LOOT loci / nulls, the enrichment tests.
# After it (SLURM, commands printed at the end): the annotation of the representatives of the NEW protein families.
set -euo pipefail
BREL=$1 BSIDES=$2 BLOOT=$3 BENR=$4 NEW=$5
F=/groups/banfield/projects/multienv/findel; R=$F/release
PY=/home/shuaiw/miniconda3/envs/finddel/bin/python; PLOT=/home/shuaiw/miniconda3/envs/sv_bench/bin/python
BAK=/home/shuaiw/miniconda3/envs/bakta_env/bin
export PATH=/home/shuaiw/miniconda3/envs/finddel/bin:$PATH
cd "$(dirname "$0")/.."
REL0=$R/complete_indels_$BREL; DELTA=$R/complete_indels_${NEW}_delta; REL=$R/complete_indels_$NEW
S0=$R/indel_mobility_gene_${BSIDES}_sides; SD=$R/indel_mobility_gene_${NEW}_delta_sides; S=$R/indel_mobility_gene_${NEW}_sides
FIG=$F/bench/figures/indel_landscape_$NEW
CM=$F/cpr_elements/2026-11-09/pattern/RF03000.cm

# 1. the release: delta, then base + delta
$PY bench/release_complete_indels.py --sets public --not-in $REL0 $DELTA      # the genomes the base does not hold
$PY bench/release_complete_indels.py --merge $REL0 $DELTA $REL
for f in complete_indels_ge500bp.tsv genomes.tsv excluded.tsv complete_indels_ge500bp.fna; do
    cmp -n "$(stat -c %s $REL0/$f)" $REL0/$f $REL/$f || { echo "$f: the base rows changed"; exit 1; }
done

# 2. element contexts of the delta (ids continue after the base's), HMM searches in 16 pieces (--cut_ga = bit-score
#    thresholds of each model, independent of the number of sequences searched), tRNAscan-SE
mkdir -p $SD/work/chunks
# the largest record id of the base, not its row count: a base filtered by bench/release_ie_subset.py (2026-11-20) keeps
# its ids, so they are no longer 1..n (27,174 rows, largest id R28249) and a row count would give ids the base holds
N0=$(awk -F'\t' 'NR>1{n=substr($1,2)+0; if(n>m) m=n} END{print m}' $S0/context_meta.tsv)
REC_OFFSET=$N0 REP_SIDES=both $PY bench/release_ie_context.py $DELTA $SD 500 12
cp $S0/work/mob.hmm $S0/work/carrier.hmm $S0/work/carrier_names.tsv $S0/work/carrier_acc.tsv $SD/work/
( cd $SD
  awk -v n=16 '/^>/{i=(c++)%n} {print > sprintf("work/chunks/p%02d.faa", i)}' context_proteins.faa
  for db in "promge $F/db/promge/hmm/subfamilies_all.hmm" "mob work/mob.hmm" "carrier work/carrier.hmm"; do
      set -- $db
      ls work/chunks/p*.faa | xargs -P 16 -I{} $BAK/hmmsearch -o /dev/null --domtblout {}.$1.domtbl --cut_ga --cpu 1 $2 {}
      cat work/chunks/p*.faa.$1.domtbl > $1.domtbl
  done )
PATH=$BAK:$PATH $PY bench/release_ie_trna.py $SD 16

# 3. the joined context folder; clusters, mobility gene table, site classes on all records
$PY bench/release_ie_merge.py $S0 $SD $S
$PY bench/indel_mobility_gene_data.py $REL $S --rep-sides both --threads 12 --check $S0/mobility_gene.tsv
$PY bench/release_ie_classify.py $REL $S > $S/classify.log

# 4. statistics of the release, the source data of Figure 2 (depth regression, ~15 min), the LSR tree
mkdir -p $REL/stats          # --merge writes the tables only
( cd bench && $PLOT release_stats.py --release $REL --build > $REL/stats/build.log )
mkdir -p $FIG
# the models of Figure 2 are fitted on one genome per strain cluster (2026-11-18), groups of >= 6 genomes (2026-11-20)
/home/shuaiw/miniconda3/envs/methy/bin/python bench/indel_landscape_derep.py cluster --fig-dir $FIG --release $REL --threads 8 > $FIG/cluster.log
OMP_NUM_THREADS=8 /home/shuaiw/miniconda3/envs/methy/bin/python bench/indel_landscape_data.py --release $REL --mobility $S/mobility_gene.tsv --out $FIG --clusters $FIG/genome_clusters.csv --min-genomes 6 > $FIG/data.log
# elements with >= 3 genes only (shuai 2026-12-28; bench/element_filter.py), here and in the fig3_cpr_data.py data step
$PLOT bench/fig3_lsr_tree.py $S $FIG/panel_b_events.csv $R/fig3_lsr_tree_$NEW --threads 6 --min-genes 3

# 5. LOOT: cmsearch on the genomes and the InDel sequences of the delta; the base's chunks are linked
L0=$F/loot_release/$BLOOT; LD=$F/loot_release/${NEW}_delta; L=$F/loot_release/$NEW
mkdir -p $L/chunks
$PY bench/loot_release_prep.py $DELTA $LD 4
for i in 0 1 2 3; do $BAK/cmsearch --cpu 4 --cut_ga --tblout $LD/chunks/chunk_$i.tbl -o /dev/null $CM $LD/chunks/chunk_$i.fna & done; wait
K0=$(ls $L0/chunks/chunk_*.fna | wc -l)
for f in $L0/chunks/chunk_*.fna $L0/chunks/chunk_*.tbl; do ln -sfn $f $L/chunks/$(basename $f); done
for i in 0 1 2 3; do for e in fna tbl; do ln -sfn $LD/chunks/chunk_$i.$e $L/chunks/chunk_$((i + K0)).$e; done; done
( cat $L0/genomes_scanned.tsv; awk -F'\t' -v k=$K0 'BEGIN{OFS="\t"} NR>1{$5=$5+k; print}' $LD/genomes_scanned.tsv ) > $L/genomes_scanned.tsv
cp $L0/orfs.faa $L0/orfs.mob.domtbl $L/                      # loot_release_stats.py calls genes on the new genomes only
$PY bench/loot_release_stats.py $REL $L $F/bench/figures/loot_slide_release_$NEW 6
I0=$(ls -d $R/loot_lsr_indels_* | grep -v "_$NEW$" | tail -1); I=$R/loot_lsr_indels_$NEW; mkdir -p $I
$BAK/cmsearch --cpu 8 --cut_ga --tblout $I/delta_indels_RF03000.tbl -o /dev/null $CM $DELTA/complete_indels_ge500bp.fna
cat $I0/release_indels_RF03000.tbl $I/delta_indels_RF03000.tbl > $I/release_indels_RF03000.tbl
$PLOT bench/loot_lsr_gbk.py $I/release_indels_RF03000.tbl $I 6 $REL     # ~70 segments, annotated again as a whole (7 min)

# 6. CPR enrichment: the new CPR genomes and events, families, the representatives to annotate
E0=$R/cpr_enrichment_$BENR; E=$R/cpr_enrichment_$NEW; mkdir -p $E/code
$PLOT bench/fig3_cpr_data.py --events-only $E/events.csv --fig2 $FIG --sides $S --release $REL
cp $E0/code/infant_enrich_test.py $E0/code/infant_enrich_test_go.py $E0/code/run_infant_enrich_slurm.sh $E0/code/run_cpr_foldseek_go_slurm.sh $E/code/
# KOfam tag: one per increment (new<date>_). The fixed tag "new" of the first two increments collided: the base's
# kofam_part_new*_of_4.tsv are linked into the new work folder, the search of 2026-11-24 (SLURM 132888) found them and
# wrote nothing; the 30,220 new families were searched again on 2026-11-25 as kofam_part_new2026-11-24_*.
cp bench/infant_enrich_data.py bench/enrich_delta.py $E/code/
$PY $E/code/enrich_delta.py $E0 $E $REL 12 4 16
# the run folder names its release: the tests read <out dir>/release.txt (their own path constant travels with the copied code)
echo $REL > $E/release.txt
cat <<EOF
Annotation of the new family representatives (SLURM; the array indices are the NEW chunks printed above):
  ENRICH_SCOPE=cpr ENRICH_KOFAM_FAA=$E/work/reps_new.faa ENRICH_KOFAM_TAG=new${NEW}_ sbatch -J cpr_kofam --array=0-3%1 --qos standard -c 12 --mem 32G -t 12:00:00 $E/code/run_infant_enrich_slurm.sh kofam $E/code/infant_enrich_data.py $E 4
  ENRICH_SCOPE=cpr EMAPPER_DBMEM=1 sbatch -J cpr_emap --array=<new chunks>%1 --qos standard -c 12 --mem 90G -t 12:00:00 $E/code/run_infant_enrich_slurm.sh emapper $E/code/infant_enrich_data.py $E
  ENRICH_SCOPE=cpr sbatch -J cpr_ipr --array=<new chunks>%1 --qos standard -c 12 --mem 64G -t 12:00:00 $E/code/run_infant_enrich_slurm.sh ipr $E/code/infant_enrich_data.py $E
  sbatch -J cpr_foldseek --array=<new foldseek chunks>%6 --qos standard $E/code/run_cpr_foldseek_go_slurm.sh search $E
then: bash $E/code/run_cpr_foldseek_go_slurm.sh go $E; the tests of $E0/go_all/COMMAND.txt; the figure scripts of
bench/figures/paper_final/*/COMMAND.txt with the folders of $NEW; fig3_cpr_data.py (data step, not --events-only)
with --min-genes 3.
EOF
