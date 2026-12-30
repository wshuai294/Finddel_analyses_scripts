#!/bin/bash
# Fetch the Aspo Hard Rock Laboratory deep-groundwater set PRJNA1023754 (Dopson et al. 2024, ISME Communications) for the
# LSR boundary RNA read-out (bench/lsr_rna_boundary_*.py; shuai 2026-11-22): the 3 metatranscriptomes (SRR26275506-08,
# 225.5 Gb, NovaSeq paired, cDNA random priming) and every assembly (MAG) of the BioProject (823 at the time of writing,
# many Patescibacteria). Login node, network only. Layout as scripts/run_lsr_rna_boundary_slurm.sh expects:
# <root>/reads/<run>/<run>_{1,2}.fastq.gz + fetch.done (after the md5 check); <root>/genomes/<GCA.version>.fna.gz + assemblies.tsv.
# Usage: bash scripts/fetch_lsr_rna_aspo.sh [root] [genomes|reads|all]
set -uo pipefail
ROOT=${1:-/groups/banfield/projects/multienv/findel/lsr_rna_boundary/2026-11-22_aspo}
WHAT=${2:-all}
API=https://www.ebi.ac.uk/ena/portal/api
mkdir -p $ROOT/genomes $ROOT/reads $ROOT/logs
if [ "$WHAT" != reads ]; then
  curl -s -A curl "$API/search?result=assembly&query=study_accession%3D%22PRJNA1023754%22&fields=accession,version,assembly_name,scientific_name,assembly_level,base_count&format=tsv&limit=0" > $ROOT/genomes/assemblies.tsv
  echo "assemblies listed: $(($(wc -l < $ROOT/genomes/assemblies.tsv) - 1))"
  tail -n +2 $ROOT/genomes/assemblies.tsv | while IFS=$'\t' read -r acc ver rest; do
    f=$ROOT/genomes/$acc.$ver.fna.gz
    [ -s $f ] && gzip -t $f 2> /dev/null && continue
    for try in 1 2 3; do
      curl -s -A curl -o $f.part "https://www.ebi.ac.uk/ena/browser/api/fasta/$acc.$ver?download=true&gzip=true" && gzip -t $f.part 2> /dev/null && { mv $f.part $f; break; }
      sleep 20
    done
    [ -s $f ] || echo "FAILED $acc.$ver"
    sleep 0.5
  done
  echo "genomes on disk: $(ls $ROOT/genomes/*.fna.gz 2> /dev/null | wc -l)"
fi
if [ "$WHAT" != genomes ]; then
  curl -s -A curl "$API/filereport?accession=PRJNA1023754&result=read_run&fields=run_accession,library_source,fastq_ftp,fastq_md5" \
    | awk -F'\t' '$2 == "METATRANSCRIPTOMIC"' > $ROOT/reads/runs.tsv
  cut -f1 $ROOT/reads/runs.tsv > $ROOT/reads/runs.txt
  while IFS=$'\t' read -r run src ftp md5; do
    d=$ROOT/reads/$run; mkdir -p $d
    [ -e $d/fetch.done ] && continue
    ok=1
    for i in 1 2; do
      url=$(echo $ftp | cut -d';' -f$i); m=$(echo $md5 | cut -d';' -f$i)
      aria2c -q -c -x 8 -s 8 --retry-wait=30 -m 20 -d $d -o $(basename $url) "https://$url" || ok=0
      [ "$(md5sum $d/$(basename $url) | cut -d' ' -f1)" == "$m" ] || { echo "md5 mismatch $(basename $url)"; ok=0; }
    done
    [ $ok -eq 1 ] && touch $d/fetch.done && echo "fetched $run $(date)"
  done < $ROOT/reads/runs.tsv
fi
echo "done $(date)"
