#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 48G
#SBATCH -J curated_annot
#SBATCH -t 8:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/curated_annot_%j.out
#SBATCH --exclude=node-48-256g-2,node-48-256g-3,node-48-256g-8,node-48-256g-9,node-48-256g-12,node-48-256g-13,node-48-256g-14,node-48-256g-18
# Annotate EVERY complete record (INS / DEL / REP, not LOWER_BOUND, DEL < MAXLEN) of one arm of the curated CPR round
# in ONE finddel annotate run (shuai 2026-11-07: "为什么是十条序列？而不是全部"): the six genomes concatenated as the
# reference (distinct contig names), the records of all 180 pairs in one VCF with ids <gid>_<sample>_<id>, then
# bakta + geNomad through finddel annotate (finddel/annotate.py: sv_class, mobility_edge, T4SS, payload) exactly as
# scripts/run_batch_annotate_slurm.sh does per genome. Output <summary>/annot_all_<arm>/ (input.vcf, ref.fa,
# sv_annotation.tsv, .profile.tsv, sv_genes.tsv, work/<stem>.fna = every annotated sequence).
# ALL=1 (shuai 2026-11-07, the single-sample run): every record is annotated, LOWER_BOUND inserts and BND tails included
# (--include-bnd), no size cut; MANIFEST=<file> picks the pairs (default $C/manifest.tsv); SNAP=<frozen code> if the run
# folder has none.
# Usage: [ALL=1] [MANIFEST=..] sbatch --qos standard_expand scripts/run_curated_annotate_slurm.sh <tag> [xs|own] [maxlen=100000]
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
export PATH=/shared/software/bin:$PATH
TAG=${1:?tag}; ARM=${2:-xs}; MAXLEN=${3:-100000}; ALL=${ALL:-0}
C=${C:-/groups/banfield/projects/multienv/findel/curated_cpr}; S=$C/summary/$TAG; W=$S/annot_all_$ARM
RUN=$C/runs/$TAG; SNAP=${SNAP:-$RUN/.code}; [ "$ARM" = xs ] && RUN=${RUN}_xs   # the frozen code lives in the own arm's folder only
export FINDDEL_ROOT=$SNAP; cd $SNAP || exit 1
T=${SLURM_CPUS_ON_NODE:-12}
echo "start $(date) host $(hostname) cpus $T arm $ARM run $RUN"
mkdir -p $W/work
cat $(tail -n +2 $C/genomes.tsv | cut -f4) > $W/ref.fa && samtools faidx $W/ref.fa
first=1; n=0
tail -n +2 ${MANIFEST:-$C/manifest.tsv} | while IFS=$'\t' read -r CAT SMP GID rest; do
  v=$RUN/$GID/$SMP/$SMP.finddel.vcf; [ -s $v ] || v=$RUN/$GID/$SMP/$SMP.findel.vcf; [ -s $v ] || { echo "missing $v"; continue; }
  [ $first = 1 ] && { grep "^#" $v; first=0; }
  awk -F'\t' -v m=$MAXLEN -v all=$ALL -v p=${GID}_${SMP%%_MG_PACBIO}_ 'BEGIN{OFS="\t"} !/^#/ { if($5 ~ /^</) next;
    if(all!=1){ if($7 ~ /LOWER_BOUND/) next; if($8 !~ /SVTYPE=(INS|DEL|REP)/) next }
    if($8 ~ /SVTYPE=DEL/){match($8,/END=[0-9]+/); e=substr($8,RSTART+4,RLENGTH-4); if(e-$2>=m) next}
    $3=p $3; print }' $v
done > $W/input.vcf
echo "records in input.vcf: $(grep -vc '^#' $W/input.vcf)"
/usr/bin/time -f "annotate wall %e s, RSS %M KB" \
  python -m finddel.cli annotate $W/input.vcf --ref $W/ref.fa --workdir $W/work --threads $T $( [ "$ALL" = 1 ] && echo --include-bnd ) \
    --genes-out $W/sv_genes.tsv -o $W/sv_annotation.tsv > $W/run.log 2>&1
grep -E "sequences to annotate|classes:|wall|rror" $W/run.log
[ -s $W/sv_annotation.profile.tsv ] && echo "done $(date)" || { echo "done $(date): NO PROFILE"; exit 1; }
