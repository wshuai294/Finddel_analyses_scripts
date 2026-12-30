#!/bin/bash
# The manifest of a genome x sample round: every sample's reads mapped to every genome ALONE. First written for the
# curated CPR round (shuai 2026-11-06: six manually curated Saccharibacteria genomes as the references, the 30 RES
# PacBio metagenomes as the reads); since 2026-11-15 also any other set (the Madison activated-sludge time series:
# bench/madison_ts_derep.py representatives x the 15 time points). Login node: small files only. Writes under $C
# (default /groups/banfield/projects/multienv/findel/curated_cpr):
#   genomes.tsv   genome_id  contig  length  fasta  [... phylum  classification ...: optional, found by header name]
#                 curated round: from $C/genomes/*.fasta (genome_id = Sacchari_<n> from the file name);
#                 GENOMES=<tsv>: that table (same columns) is taken as it is
#   samples.tsv   sample  fastq
#                 curated round: the RES PacBio qc reads (= the sources list of bench/screen_sources.sh);
#                 SAMPLES=<tsv>: that table is taken as it is
#   manifest.tsv  the 11 columns of the batch wrappers (scripts/run_batch_nc_map_slurm.sh reads it unchanged):
#                 category sample genome_id contig length phylum classification depth_est ref_fa reads_fq out_dir
#                 with category = $CATEGORY (default curated_cpr), phylum / classification from genomes.tsv when given
#                 (else Patescibacteria / Saccharibacteria), out_dir = $C/bams/<genome_id>/<sample>; sample-major so
#                 neighbouring array tasks read different fastq files.
# Usage: [GENOMES=<tsv>] [SAMPLES=<tsv>] [CATEGORY=<name>] bash bench/curated_cpr_manifest.sh [C]
set -euo pipefail
C=${1:-/groups/banfield/projects/multienv/findel/curated_cpr}
SEQ=${SEQ:-/groups/banfield/sequences/2026}
CAT=${CATEGORY:-curated_cpr}
source "${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}" && conda activate finddel
if [ -n "${GENOMES:-}" ]; then
  [ "$(realpath $GENOMES)" = "$(realpath -m $C/genomes.tsv)" ] || cp $GENOMES $C/genomes.tsv
  tail -n +2 $C/genomes.tsv | while IFS=$'\t' read -r g ctg len f rest; do
    [ -s $f.fai ] || samtools faidx $f
    [ "$(wc -l < $f.fai)" = 1 ] || { echo "$f: not one contig"; exit 1; }
    [ "$(cut -f1,2 $f.fai)" = "$ctg	$len" ] || { echo "$f: contig / length differ from genomes.tsv ($ctg $len)"; exit 1; }
  done
else
  printf "genome_id\tcontig\tlength\tfasta\n" > $C/genomes.tsv
  for f in $C/genomes/*.fasta; do
    [ -s $f.fai ] || samtools faidx $f
    [ "$(wc -l < $f.fai)" = 1 ] || { echo "$f: not one contig"; exit 1; }
    # Complete_PB_Saccharibacteria-3-RHA_A145__s577.ctg000583c.fasta -> Sacchari_3; ...-B-RHA_... -> Sacchari_B
    gid=$(basename $f .fasta | sed -E 's/^Complete_(PB|B-type)_Saccharibacteria-([0-9A-Z]+)-RHA.*/Sacchari_\2/')
    [[ $gid =~ ^Sacchari_[0-9A-Z]+$ ]] || { echo "$f: cannot name the genome ($gid)"; exit 1; }
    awk -v g=$gid -v f=$f 'BEGIN{OFS="\t"} {print g, $1, $2, f}' $f.fai >> $C/genomes.tsv
  done
fi
if [ -n "${SAMPLES:-}" ]; then
  [ "$(realpath $SAMPLES)" = "$(realpath -m $C/samples.tsv)" ] || cp $SAMPLES $C/samples.tsv
  tail -n +2 $C/samples.tsv | while IFS=$'\t' read -r s fq; do [ -s $fq ] || { echo "$s: no reads at $fq"; exit 1; }; done
else
  printf "sample\tfastq\n" > $C/samples.tsv
  for fq in $SEQ/RES_*_MG_PACBIO/raw.d/*.pb-hifi.qc.fq.gz; do
    s=$(basename $fq .pb-hifi.qc.fq.gz); printf "%s\t%s\n" "$s" "$fq" >> $C/samples.tsv
  done
fi
printf "category\tsample\tgenome_id\tcontig\tlength\tphylum\tclassification\tdepth_est\tref_fa\treads_fq\tout_dir\n" > $C/manifest.tsv
# phylum / classification by header name (the curated genomes.tsv carries other columns after fasta)
GEN=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next}
  {p=("phylum" in h)?$h["phylum"]:"Patescibacteria"; c=("classification" in h)?$h["classification"]:"Saccharibacteria";
   print $1"\t"$2"\t"$3"\t"$4"\t"p"\t"c}' $C/genomes.tsv)
tail -n +2 $C/samples.tsv | while IFS=$'\t' read -r s fq; do
  echo "$GEN" | while IFS=$'\t' read -r g ctg len fa phy cls; do
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\tNA\t%s\t%s\t%s\n" "$CAT" "$s" "$g" "$ctg" "$len" "$phy" "$cls" "$fa" "$fq" \
      "$C/bams/$g/$s" >> $C/manifest.tsv
  done
done
echo "genomes $(( $(wc -l < $C/genomes.tsv) - 1 )), samples $(( $(wc -l < $C/samples.tsv) - 1 )), manifest rows $(( $(wc -l < $C/manifest.tsv) - 1 ))"
cut -f1-3 $C/genomes.tsv | head -20
