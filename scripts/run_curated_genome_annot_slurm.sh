#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 32G
#SBATCH -J curated_gannot
#SBATCH -t 4:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/curated_gannot_%A_%a.out
#SBATCH --exclude=node-48-256g-2,node-48-256g-3,node-48-256g-8,node-48-256g-9,node-48-256g-12,node-48-256g-13,node-48-256g-14,node-48-256g-18
# Gene annotation of ONE curated genome per array task (shuai 2026-11-07: the Sacchari/ GFF holds gene annotation only,
# with a short description per gene such as "[integrase] Pfam: Resolvase, Recombinase"): bakta (the same db and flags as
# finddel annotate, complete circular genome) + hmmsearch --cut_ga of every protein against the full Pfam 36 (not bakta's
# subset: shuai 2026-11-06). Output $C/annot_genomes/<gid>/: bakta/<gid>.{gff3,faa,tsv,...}, pfam36.domtbl.
# Usage: sbatch --array=1-6 --qos standard_expand scripts/run_curated_genome_annot_slurm.sh
# Another genome set: C=<dir with genomes.tsv (genome_id, contig, length, fasta)> sbatch --array=1-N ... (same script).
set -uo pipefail
C=${C:-/groups/banfield/projects/multienv/findel/curated_cpr}; T=${SLURM_CPUS_ON_NODE:-12}
LINE=$(( ${SLURM_ARRAY_TASK_ID:-1} + 1 )); IFS=$'\t' read -r GID CTG LEN FA REST <<< "$(sed -n "${LINE}p" $C/genomes.tsv)"
[ -n "${GID:-}" ] || { echo "no row $LINE"; exit 0; }
D=$C/annot_genomes/$GID; mkdir -p $D $D/tmp; echo "start $(date) $(hostname) $GID $FA"
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate bakta_env
LT=${GID^^}; [ ${#LT} -le 24 ] || LT=${LT:0:3}${LT: -21}   # bakta: a locus tag prefix has at most 24 characters
[ -s $D/bakta/$GID.gff3 ] || bakta --db /groups/banfield/projects/multienv/findel/db/bakta --output $D/bakta --prefix $GID --force \
  --keep-contig-headers --complete --locus-tag $LT --skip-plot --threads $T --tmp-dir $D/tmp $FA > $D/bakta.log 2>&1 || { tail -5 $D/bakta.log; exit 1; }
conda activate finddel; export PATH=/shared/software/bin:$PATH
[ -s $D/pfam36.domtbl ] || hmmsearch --cut_ga --cpu $T --domtblout $D/pfam36.domtbl /shared/db/pfam/36/Pfam-A.hmm $D/bakta/$GID.faa > /dev/null
echo "done $(date): $(grep -c -P '\tCDS\t' $D/bakta/$GID.gff3) CDS, $(grep -vc '^#' $D/pfam36.domtbl) Pfam domain hits"
