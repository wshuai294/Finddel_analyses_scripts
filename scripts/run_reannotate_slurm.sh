#!/bin/bash
#SBATCH -p standard
#SBATCH -c 4
#SBATCH --mem 8G
#SBATCH -J findel_reannot
#SBATCH -t 4:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/reannot_%A_%a.out
# Re-classify finished `finddel annotate` folders with the current code WITHOUT re-running bakta / geNomad (their
# output in <annot>/work is parsed; the satellite-marker step runs on the existing proteins, resumable): the
# verification of a rule change (2026-11-09, the phage_satellite class, docs/DESIGN.md). One array task = one chunk
# of a list file with rows `<label> <TAB> <annot dir> <TAB> <vcf> <TAB> <ref fasta> [<TAB> include_bnd]`; output
# <out>/<label>/sv_annotation.tsv (+ .profile.tsv, sv_genes.tsv) and the list of classes that changed is left to
# bench/compare_annotations.py. The annot folders' work/ gains markers.domtbl (nothing else is written there).
# Usage: sbatch --array=1-N%10 scripts/run_reannotate_slurm.sh <list.tsv> <out dir> [chunk=25]
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
LIST=${1:?list.tsv}; OUT=${2:?out dir}; CHUNK=${3:-25}
REPO=${FINDDEL_REPO:-/home/shuaiw/Finddel}; cd $REPO
T=${SLURM_CPUS_ON_NODE:-4}; N=${SLURM_ARRAY_TASK_ID:-1}
FROM=$(( (N - 1) * CHUNK + 1 )); TO=$(( N * CHUNK ))
echo "start $(date) host $(hostname) rows $FROM-$TO of $LIST, code $(git -C $REPO rev-parse --short HEAD)"
sed -n "${FROM},${TO}p" $LIST | while IFS=$'\t' read -r LABEL ANNOT VCF REF BND; do
  [ -n "$LABEL" ] || continue
  O=$OUT/$LABEL; mkdir -p $O
  if [ -s $O/sv_annotation.tsv ]; then echo "$LABEL exists"; continue; fi
  [ -s "$VCF" ] && [ -s "$REF" ] || { echo "$LABEL: missing vcf or ref ($VCF, $REF)"; continue; }
  python -m finddel.cli annotate "$VCF" --ref "$REF" --workdir $ANNOT/work --skip-bakta --skip-genomad --threads $T \
      ${BND:+--include-bnd} --genes-out $O/sv_genes.tsv -o $O/sv_annotation.tsv > $O/run.log 2>&1 \
      && echo "$LABEL: $(grep 'classes:' $O/run.log | sed 's/.*classes: //')" || echo "$LABEL: FAILED (see $O/run.log)"
done
echo "done $(date)"
