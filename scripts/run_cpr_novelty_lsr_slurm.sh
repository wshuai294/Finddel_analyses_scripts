#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 128G
#SBATCH -J cpr_novelty_lsr
#SBATCH -t 6:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/cpr_novelty_lsr_%j.out
# CPR element novelty, Q3: the 97 serine recombinases (Resolvase + Recombinase) of the catalogue's elements >= 5 kb
# (novelty/work/lsr_query.faa) vs UniProtKB 2025_01 with taxonomy (same call as the 62-LSR search of
# curated_cpr/.../recombinase_tree/outgroup/run_mmseqs_uniprot_slurm.sh) and vs the 1,181 reference LSRs of the outgroup tree
# (tree_refs.faa: Durrant 2023 tested + RefSeq cluster representatives, classical LSRs, TIGER t(m)RNA integrases).
set -uo pipefail
export PATH=/shared/software/bin:$PATH
N0=/groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09/novelty
O=/groups/banfield/projects/multienv/findel/curated_cpr/summary/2026-11-06_50c1fe7/recombinase_tree/outgroup
T=${SLURM_CPUS_ON_NODE:-12}; mkdir -p $N0/lsr/tmp; cd $N0/lsr
echo "start $(date) cpus $T"
[ -s lsr_vs_refs.tsv ] || { diamond makedb --in $O/tree_refs.faa -d refs > /dev/null 2>&1
  diamond blastp -d refs -q ../work/lsr_query.faa --very-sensitive -e 1e-5 -k 25 -f 6 qseqid sseqid pident length qlen slen evalue bitscore -o lsr_vs_refs.tsv --threads $T > /dev/null 2>&1; }
echo "refs $(date)"
[ -s lsr_vs_uniprot.m8 ] || mmseqs easy-search ../work/lsr_query.faa /shared/db/uniprot/2025_01/mmseqs/uniprot_kb lsr_vs_uniprot.m8 tmp \
  --threads $T -s 7.5 --max-seqs 3000 -e 1e-5 --split-memory-limit 100G \
  --format-output query,target,pident,alnlen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen,taxid,taxname,taxlineage
echo "uniprot done $(date)"
