#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 64G
#SBATCH -J cpr_novelty_asm
#SBATCH -t 6:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/cpr_novelty_asmsearch_%A_%a.out
# CPR element novelty, step 4: signature proteins of the CPR integrative elements (SF001 / SF002 / SF004 / SF006 / SF017,
# the 103 member proteins) and the recombinase Pfam domains against the proteins of the soil + CoronaMine assemblies.
#   diamond blastp --very-sensitive (queries as the database, assembly proteins streamed), hmmsearch of the four
#   family HMMs (recombinase_tree/outgroup/SF*.hmm, E <= 1e-3) and of Pfam 36 Resolvase / Recombinase / Zn_ribbon_recom /
#   Phage_integrase (--cut_ga). Array: 1 soil_1, 2-7 soil_s1_1 .. soil_s4_2, 8 soil_2, 9 susan, 10 susan2.
# Usage: sbatch --array=1-10%3 scripts/run_cpr_novelty_asmsearch_slurm.sh
set -uo pipefail
export PATH=/shared/software/bin:/home/shuaiw/miniconda3/envs/bakta_env/bin:$PATH
N0=/groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09/novelty
S=(x soil_1 soil_s1_1 soil_s1_2 soil_s3_1 soil_s3_2 soil_s4_1 soil_s4_2 soil_2 susan susan2)
N=${S[${SLURM_ARRAY_TASK_ID:-1}]}; T=${SLURM_CPUS_ON_NODE:-12}
F=/home/shuaiw/borg/paper/run2/$N/prodigal/$N.faa; [ -s $F ] || F=$N0/asm_proteins/$N.faa
[ -s $F ] || { echo "no proteins for $N"; exit 1; }
O=$N0/asm_search; cd $O
echo "start $(date) $N $F cpus $T"
[ -s sig.dmnd ] || diamond makedb --in signature_queries.faa -d sig > /dev/null 2>&1
[ -s $N.diamond.tsv ] || diamond blastp --very-sensitive -d sig -q $F -e 1e-5 -k 100 --threads $T --tmpdir /tmp \
  -f 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore -o $N.diamond.tsv.tmp && mv $N.diamond.tsv.tmp $N.diamond.tsv
echo "diamond $(wc -l < $N.diamond.tsv) $(date)"
[ -s $N.sf.tbl ] || hmmsearch --cpu $T -E 1e-3 --tblout $N.sf.tbl -o /dev/null sf_sig.hmm $F
echo "sf hmm $(date)"
[ -s $N.pfam.tbl ] || hmmsearch --cpu $T --cut_ga --tblout $N.pfam.tbl -o /dev/null pfam_recomb.hmm $F
echo "pfam recomb $(date)"
