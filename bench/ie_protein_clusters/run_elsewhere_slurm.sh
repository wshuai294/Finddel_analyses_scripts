#!/bin/bash
#SBATCH -J ie_elsewhere
#SBATCH -p standard
#SBATCH -c 24
#SBATCH --qos standard_expand
#SBATCH --mem 200G
#SBATCH -o elsewhere/slurm_%j.log
# Step 7 of the CPR IE protein-cluster annotation: are the element proteins / elements found elsewhere?
# proteins vs UniProtKB 2025_01 (mmseqs, lineage of hits), IMG/VR v5 MetaVR (diamond), IMG/PR (diamond), the DPANN /
# infant-gut IE ORFs; whole elements (minimap2 asm20) vs IMG/PR plasmids and the 66 run2 / CoronaMine assemblies.
set -euo pipefail
W=/groups/banfield/projects/multienv/findel/batch/runs/2026-11-05_a2a5675/CPR_IE_protein_clusters
O=$W/elsewhere; N=${SLURM_CPUS_ON_NODE:-4}; cd $W; mkdir -p $O/tmp
MM=/shared/software/bin/mmseqs; DM=/shared/software/bin/diamond; M2=/home/shuaiw/miniconda3/envs/finddel/bin/minimap2
UP=/shared/db/uniprot/2025_01/mmseqs/uniprot_kb
echo "[$(date +%T)] UniProtKB"
$MM createdb proteins.faa $O/q > /dev/null
[ -s $O/uniprot.m8 ] || { $MM search $O/q $UP $O/up_res $O/tmp/up -s 5.7 -e 1e-5 --max-seqs 300 --threads $N --split-memory-limit 150G > $O/up.log 2>&1
  $MM convertalis $O/q $UP $O/up_res $O/uniprot.m8 --format-output query,target,pident,alnlen,evalue,bits,qcov,tcov,taxid,taxname,taxlineage --threads $N >> $O/up.log 2>&1; }
echo "[$(date +%T)] IMG/VR v5"
[ -s $O/imgvr.m8 ] || $DM blastp -q proteins.faa -d /shared/db/imgvr/v5_IMG_VR_2026-11-05/METAVR.dmnd -o $O/imgvr.m8 --sensitive -e 1e-5 -k 100 -p $N -t $O/tmp --outfmt 6 qseqid sseqid pident length evalue bitscore qcovhsp scovhsp > $O/imgvr.log 2>&1
echo "[$(date +%T)] IMG/PR"
[ -s $O/imgpr.dmnd ] || $DM makedb --in /shared/db/imgpr/latest/IMGPR_prot.faa -d $O/imgpr -p $N > $O/imgpr.log 2>&1
[ -s $O/imgpr.m8 ] || $DM blastp -q proteins.faa -d $O/imgpr.dmnd -o $O/imgpr.m8 --sensitive -e 1e-5 -k 100 -p $N -t $O/tmp --outfmt 6 qseqid sseqid pident length evalue bitscore qcovhsp scovhsp >> $O/imgpr.log 2>&1
echo "[$(date +%T)] DPANN / infant-gut IE ORFs"
$DM makedb --in ../IE_recombinase_tree/element_orfs.faa -d $O/other_ie -p $N > /dev/null 2>&1
$DM blastp -q proteins.faa -d $O/other_ie.dmnd -o $O/other_ie.m8 --sensitive -e 1e-5 -k 100 -p $N --outfmt 6 qseqid sseqid pident length evalue bitscore qcovhsp scovhsp > /dev/null 2>&1
echo "[$(date +%T)] elements vs IMG/PR nucleotides"
[ -s $O/elem_imgpr.paf ] || $M2 -x asm20 -t $N --secondary=no -c elements.fna /shared/db/imgpr/latest/IMGPR_nucl.fna > $O/elem_imgpr.paf 2> $O/elem_imgpr.log
echo "[$(date +%T)] elements vs sample assemblies"
while IFS=$'\t' read s fa; do [ "$s" = sample ] && continue
  [ -s $O/asm/$s.paf ] && continue; mkdir -p $O/asm
  $M2 -x asm20 -t $N -c $fa elements.fna > $O/asm/$s.paf.tmp 2>/dev/null && mv $O/asm/$s.paf.tmp $O/asm/$s.paf
done < sample_assemblies.tsv
echo "[$(date +%T)] done"
