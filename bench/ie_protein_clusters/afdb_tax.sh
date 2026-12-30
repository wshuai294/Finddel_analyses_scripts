#!/bin/bash
# Lineage of the full-AFDB foldseek hits (struct/fs/alphafold_uniprot.m8, prob >= 0.5) of the modelled superfamilies:
# AFDB accession -> UniProtKB 2025_01 mmseqs lookup / mapping -> NCBI taxid -> taxonkit lineage (ncbitax latest).
# -> struct/afdb_hits_lineage.tsv (one row per hit) and struct/afdb_taxonomy_summary.tsv (one row per SF), via afdb_tax.py.
# Login node, ~9 min (two awk passes over the 5.6 / 4.2 GB lookup / mapping files). usage: bash afdb_tax.sh
set -euo pipefail
U=/shared/db/uniprot/2025_01/mmseqs; T=struct/tax; mkdir -p $T
awk '$7>=0.5 {split($2,a,"-"); print a[2]}' struct/fs/alphafold_uniprot.m8 | sort -u > $T/acc.txt
awk 'NR==FNR{a[$1];next} ($2 in a){print $1"\t"$2}' $T/acc.txt $U/uniprot_kb.lookup > $T/id_acc.tsv
awk 'NR==FNR{a[$1]=$2;next} ($1 in a){print a[$1]"\t"$2}' $T/id_acc.tsv $U/uniprot_kb_mapping > $T/acc_taxid.tsv
cut -f2 $T/acc_taxid.tsv | sort -u | /shared/software/bin/taxonkit lineage --data-dir /shared/db/ncbitax/latest > $T/taxid_lineage.tsv
/home/shuaiw/miniconda3/envs/finddel/bin/python afdb_tax.py
