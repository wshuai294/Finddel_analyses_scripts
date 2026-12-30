#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 32G
#SBATCH -J findel_cpr_tree
#SBATCH -t 48:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/cpr_genome_tree_%j.out
# Species tree of the 95 circular CPR genomes of release 2026-11-11 (bench/cpr_genome_tree_data.py prep wrote
# W/genomes/*.fa and W/outgroup.faa): GTDB-Tk identify + align (bac120 markers, canonical mask, db r232, no reference
# genomes), the six outgroup sequences added (same mask, equal length asserted), columns present in under half of the
# sequences dropped (CPR genomes lack part of bac120), FastTree as the draft, IQ-TREE 3 (ModelFinder, UFBoot 1000,
# SH-aLRT 1000) as the tree of the figure.
# Usage: sbatch scripts/run_cpr_genome_tree_slurm.sh [work dir]
set -euo pipefail
export PATH=/shared/software/bin:$PATH
export GTDBTK_DATA_PATH=/shared/db/gtdbtk/r232
W=${1:-/groups/banfield/projects/multienv/findel/cpr_genome_tree/2026-11-11}
T=${SLURM_CPUS_ON_NODE:-12}
N=$(ls $W/genomes/*.fa | wc -l)
echo "start $(date) host $(hostname) cpus $T work $W genomes $N outgroup $(grep -c '>' $W/outgroup.faa)"
mkdir -p $W/tmp
gtdbtk identify --genome_dir $W/genomes -x fa --out_dir $W/gtdbtk --cpus $T --tmpdir $W/tmp
gtdbtk align --identify_dir $W/gtdbtk --out_dir $W/gtdbtk --skip_gtdb_refs --cpus $T --tmpdir $W/tmp
MSA=$W/gtdbtk/align/gtdbtk.bac120.user_msa.fasta.gz
[ "$(zcat $MSA | grep -c '>')" -eq "$N" ] || { echo "genomes missing from the bac120 alignment (see gtdbtk/align/*filtered.tsv)"; exit 1; }
{ zcat $MSA; cat $W/outgroup.faa; } > $W/cpr_genomes.faa
NL=$(awk '/^>/{if(n)print n; n=0; next}{n+=length($0)}END{print n}' $W/cpr_genomes.faa | sort -u | wc -l)
[ "$NL" -eq 1 ] || { echo "user alignment and outgroup differ in length"; exit 1; }
trimal -in $W/cpr_genomes.faa -out $W/cpr_genomes.trim.faa -gt 0.5
echo "alignment $(grep -c '>' $W/cpr_genomes.trim.faa) sequences, columns $(awk '/^>/{if(n){print n; exit} next}{n+=length($0)}' $W/cpr_genomes.trim.faa) $(date)"
OMP_NUM_THREADS=$T FastTreeMP -lg -gamma $W/cpr_genomes.trim.faa > $W/cpr_genomes.fasttree.nwk 2> $W/cpr_genomes.fasttree.log
echo "FastTree draft done $(date)"
iqtree -s $W/cpr_genomes.trim.faa -m MFP -mset LG,WAG,JTT,Q.pfam,VT -B 1000 -alrt 1000 -T $T --seed 1 -redo \
    --prefix $W/cpr_genomes.iqtree > $W/cpr_genomes.iqtree.stdout 2>&1
grep -E "Best-fit model|Log-likelihood of the tree" $W/cpr_genomes.iqtree.iqtree || true
echo "done $(date)"
