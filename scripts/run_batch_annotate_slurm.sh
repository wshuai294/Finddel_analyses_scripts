#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 32G
#SBATCH -J findel_batchannot
#SBATCH -t 6:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/batchannot_%A_%a.out
#SBATCH --exclude=node-48-256g-2,node-48-256g-3,node-48-256g-8,node-48-256g-9,node-48-256g-12,node-48-256g-13,node-48-256g-14,node-48-256g-18
# Annotate the complete InDels of ONE genome of a batch run per array task (shuai, 2026-11-05: "准备好注释这些CPR的long
# indels，看看是否有 mobility genes at ends, and check if they contain t4ss"). The procedure of
# scripts/run_annotate_circular_slurm.sh (bakta + geNomad through `finddel annotate`, finddel/annotate.py: sv_class,
# mobility_edge = an integrase / transposase / recombinase at a terminus of the element with its distance, n_t4ss and
# geNomad's CONJscan genes for the type IV secretion system, relaxase, oriT), pointed at a run folder of
# scripts/batch_submit.sh: the genome's final VCF $RUN/<category>/<genome_id>/<genome_id>.finddel.vcf, --ref = the
# genome's own FASTA (run.tsv ref_fa; the deleted segments are cut from it), output in <genome_id>/annot/
# (sv_annotation.tsv, .profile.tsv, sv_genes.tsv, work/). Input = the complete records only: FILTER LOWER_BOUND dropped
# (the ALT is only the assembled part) and every record of size max(|SVLEN|, INSLEN) >= MAXLEN dropped, whatever its type
# (shuai 2026-11-10 "只注释小于100kb的"; before, only DEL >= MAXLEN: a "deletion" of most of a circular genome is a
# mis-assembly or a repeat placement, and annotating it annotates the host genome again, 2026-09-17; the giant REP / INV
# of the batch runs, M192-M194, do the same). A genome whose
# profile.tsv exists is skipped. The AVX2 exclude list is pilercr's (see run_annotate_circular_slurm.sh).
# Usage: sbatch --array=1-N%20 --qos standard_expand --export=ALL,RUN=<run dir> scripts/run_batch_annotate_slurm.sh <category>/manifest.tsv [maxlen=100000]
#   N = data rows of the manifest (row = task id + 1 + OFFSET). MINLEN=<bp> keeps only records of that size and above.
#   ANNOT=<dir> writes to <genome_id>/<dir>/ instead of annot/ (a second annotation scope beside an existing one); SNAP=<code dir> annotates with other code than the run's .code.
#   Login node (shuai 2026-11-05, "很少，可以在terminal跑"): SLURM_ARRAY_TASK_ID=<row> SLURM_CPUS_ON_NODE=4 RUN=<run> MINLEN=10000
#   bash scripts/run_batch_annotate_slurm.sh <manifest>, a few in parallel (bakta ~20 GB each; the cgroup holds 400 GiB).
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
export PATH=/shared/software/bin:$PATH          # geNomad singularity wrapper
MANIFEST=${1:?manifest.tsv}; MAXLEN=${2:-100000}; MINLEN=${MINLEN:-0}   # MINLEN=10000: only the long InDels (shuai 2026-11-05)
ANNOT=${ANNOT:-annot}       # output folder in <genome_id>/; ANNOT=annot_ge1kb: the human >= 1 kb pass beside the >= 10 kb annot/ (shuai 2026-11-09)
RUN=${RUN:?RUN=<run dir> (batch/runs/<tag>)}
SNAP=${SNAP:-$RUN/.code}; export FINDDEL_ROOT=$SNAP; cd $SNAP
T=${SLURM_CPUS_ON_NODE:-12}
LINE=$(( ${SLURM_ARRAY_TASK_ID:-1} + 1 + ${OFFSET:-0} ))
ROW=$(sed -n "${LINE}p" "$MANIFEST")
[ -n "$ROW" ] || { echo "no row $LINE in $MANIFEST"; exit 0; }
IFS=$'\t' read -r CAT SAMPLE GID CTG LEN PHYLUM CLASS DEPTH_EST ASM READS GDIR <<< "$ROW"
D=$RUN/$CAT/$GID; VCF=$(python -m finddel.naming vcf $D/$GID) || { echo "finddel.naming failed (no finddel package on this code path?)" >&2; exit 1; }
REF=$(awk -F'\t' 'NR==2{print $8}' $D/run.tsv 2>/dev/null); REF=${REF:-$GDIR/$GID.fa}
echo "start $(date) host $(hostname) cpus $T  $CAT $GID ($PHYLUM) ref $REF"
[ -s "$VCF" ] || { echo "$GID: no final VCF at $VCF, skipping"; exit 0; }
[ -s "$REF.fai" ] || { echo "ERROR: $REF.fai missing"; exit 1; }
if [ -s $D/$ANNOT/sv_annotation.profile.tsv ]; then echo "$GID: annotation exists, skipping"; exit 0; fi
mkdir -p $D/$ANNOT
IN=$D/$ANNOT/input.vcf
awk -F'\t' -v m=$MAXLEN -v n=$MINLEN 'BEGIN{OFS="\t"} /^#/{print; next} {keep=1; if($8 ~ /SVTYPE=DEL/){match($8,/END=[0-9]+/); e=substr($8,RSTART+4,RLENGTH-4); if(e-$2>=m) keep=0} if($7 ~ /LOWER_BOUND/) keep=0;
  sz=0; if(match($8,/SVLEN=-?[0-9]+/)){sz=substr($8,RSTART+6,RLENGTH-6); sub(/^-/,"",sz); sz=sz+0} if(match($8,/INSLEN=[0-9]+/)){il=substr($8,RSTART+7,RLENGTH-7)+0; if(il>sz) sz=il} if(sz<n || sz>=m) keep=0; if(keep) print}' "$VCF" > "$IN"
echo "  records $(grep -vc '^#' $VCF) -> $(grep -vc '^#' $IN) complete records (size >= $MAXLEN bp of any type and LOWER_BOUND dropped${MINLEN:+, size < $MINLEN bp dropped})"
echo "maxlen=$MAXLEN (all types) minlen=$MINLEN" > $D/$ANNOT/scope.txt
/usr/bin/time -f "$GID annotate wall %e s, RSS %M KB" \
  python -m finddel.cli annotate "$IN" --ref $REF --workdir $D/$ANNOT/work --threads $T \
    --genes-out $D/$ANNOT/sv_genes.tsv -o $D/$ANNOT/sv_annotation.tsv > $D/$ANNOT/run.log 2>&1
grep -E "sequences to annotate|classes:|wall|rror" $D/$ANNOT/run.log | sed "s/^/[$GID] /"
[ -s $D/$ANNOT/sv_annotation.profile.tsv ] && echo "done $(date)" || { echo "done $(date): NO PROFILE for $GID"; exit 1; }
