#!/bin/bash
#SBATCH -c 12
#SBATCH --mem 160G
#SBATCH -J kaiju_prot
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/kaiju_prot_%j.out
# Taxonomic placement of proteins with kaiju (protein input, NCBI nr + eukaryotes index, 121 GB in RAM).
# Usage: sbatch scripts/run_kaiju_proteins_slurm.sh <proteins.faa> <out.tsv>
set -euo pipefail
DB=/shared/db/kaiju/nr_euk/r2021-02-24
sed 's/\*$//; /^>/ s/ .*//' "$1" > "$2.in.faa"
/shared/software/bin/kaiju -p -t $DB/nodes.dmp -f $DB/kaiju_db_nr_euk.fmi -i "$2.in.faa" -z "$SLURM_CPUS_ON_NODE" -a greedy -e 5 -o "$2.raw"
/shared/software/bin/kaiju-addTaxonNames -t $DB/nodes.dmp -n $DB/names.dmp -i "$2.raw" -o "$2" -r superkingdom,phylum,class,order,genus
echo done
