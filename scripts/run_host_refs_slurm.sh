#!/bin/bash
#SBATCH -p standard
#SBATCH -c 4
#SBATCH --mem 32G
#SBATCH -J findel_hostrefs
#SBATCH -t 24:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/public/host_refs_%j.out
# The host reference library for read removal, rebuilt wider than MODIFI's five species (shuai 2026-11-11).
# One FASTA per host of bench/public_hifi/hosts.tsv: an existing file of /home/shuaiw/borg/paper/host_refs is
# copied (that folder is left alone, MODIFI uses it), a new one is downloaded by accession through the NCBI Datasets
# API and checked against the md5sum.txt of its package. Sequence names get the host key as a prefix (<key>|<name>)
# so a read's host is readable from the alignment. Then: manifest.tsv, the combined all_hosts_v2.fa (+ .fai), and
# one FASTA per host SET that a sample of bench/public_hifi/samples.tsv needs (human + its own hosts),
# sets/<keys joined by +>.fa, the target of the remove_host step. Idempotent per file.
# Usage: sbatch scripts/run_host_refs_slurm.sh      (CODE = the frozen code directory, default the live tree)
set -uo pipefail
export PATH=/shared/software/bin:$PATH
CODE=${CODE:-/home/shuaiw/Finddel}
HOSTS=$CODE/bench/public_hifi/hosts.tsv
SAMPLES=$CODE/bench/public_hifi/samples.tsv
OUT=${OUT:-/groups/banfield/projects/multienv/findel/host_refs}
mkdir -p $OUT/genomes $OUT/sets $OUT/download
echo "start $(date) host $(hostname) out $OUT"
fail=0
while IFS=$'\t' read -r key species acc asm src used; do
  case "$key" in \#*|key|"") continue;; esac
  fa=$OUT/genomes/$key.fa
  if [ -s $fa.fai ]; then echo "$key: present"; continue; fi
  if [ "$src" = ncbi ]; then
    zip=$OUT/download/$acc.zip; dir=$OUT/download/$acc
    rm -rf $dir; mkdir -p $dir
    curl -sS -L --retry 5 --retry-delay 30 -o $zip \
      "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/$acc/download?include_annotation_type=GENOME_FASTA" \
      && unzip -q -o $zip -d $dir || { echo "$key: DOWNLOAD FAILED ($acc)"; fail=1; continue; }
    ( cd $dir && md5sum -c --quiet md5sum.txt ) || { echo "$key: MD5 MISMATCH ($acc)"; fail=1; continue; }
    fna=$(ls $dir/ncbi_dataset/data/$acc/*_genomic.fna | head -1)
    [ -s "$fna" ] || { echo "$key: no genomic.fna in the package ($acc)"; fail=1; continue; }
    awk -v k=$key '/^>/{print ">" k "|" substr($1,2); next} {print}' $fna > $fa.tmp
    rm -rf $dir $zip
  else
    [ -s "$src" ] || { echo "$key: source missing $src"; fail=1; continue; }
    zcat $src | awk -v k=$key '/^>/{print ">" k "|" substr($1,2); next} {print}' > $fa.tmp
  fi
  mv $fa.tmp $fa && samtools faidx $fa
  echo "$key: $species $acc $(awk '{n++; s+=$2} END{print n" sequences "s" bp"}' $fa.fai)"
done < $HOSTS
[ $fail -eq 0 ] || { echo "host genomes incomplete, stopping before the sets"; exit 1; }

# manifest: one row per host with what was actually built
{ printf "key\tspecies\taccession\tassembly\tsequences\tbp\tused_by\tfasta\n"
  while IFS=$'\t' read -r key species acc asm src used; do
    case "$key" in \#*|key|"") continue;; esac
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$key" "$species" "$acc" "$asm" \
      "$(awk '{n++; s+=$2} END{print n"\t"s}' $OUT/genomes/$key.fa.fai)" "$used" "$OUT/genomes/$key.fa"
  done < $HOSTS; } > $OUT/manifest.tsv

# the combined library
if [ ! -s $OUT/all_hosts_v2.fa.fai ]; then
  awk -F'\t' '!/^#/ && $1!="key" && $1!=""{print $1}' $HOSTS | while read -r k; do cat $OUT/genomes/$k.fa; done > $OUT/all_hosts_v2.fa.tmp
  mv $OUT/all_hosts_v2.fa.tmp $OUT/all_hosts_v2.fa && samtools faidx $OUT/all_hosts_v2.fa
fi
echo "all_hosts_v2.fa: $(awk '{n++; s+=$2} END{print n" sequences "s" bp"}' $OUT/all_hosts_v2.fa.fai)"

# one FASTA per host set (human + the sample's own hosts)
awk -F'\t' '!/^#/ && $1!="sample" && $1!=""{h=$4; if(h=="-"||h=="") print "human"; else {gsub(";","+",h); print "human+" h}}' $SAMPLES | sort -u | while read -r set; do
  sf=$OUT/sets/$set.fa
  if [ -s $sf.fai ]; then echo "set $set: present"; continue; fi
  for k in $(echo $set | tr '+' ' '); do cat $OUT/genomes/$k.fa; done > $sf.tmp
  mv $sf.tmp $sf && samtools faidx $sf
  echo "set $set: $(awk '{n++; s+=$2} END{print n" sequences "s" bp"}' $sf.fai)"
done
rmdir $OUT/download 2>/dev/null
echo "done $(date)"
