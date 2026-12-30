#!/bin/bash
#SBATCH -p memory
#SBATCH -c 12
#SBATCH -J findel_riceqc
#SBATCH -t 24:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/riceqc_%j.out
# CheckM2 + GTDB-Tk of the circular contigs of Jack's five RES samples that yielded the curated Saccharibacteria
# genomes (shuai 2026-11-09: "jack的只跑五个产生sacharri的source sample"). Same convention as run2: one contig = one
# "genome" (user_genome / Name = contig name). Input: batch/rice/qc/bins/<contig>.fa (written on the login node from
# batch/rice/assemblies/<sample>.circular.fa, the `_C` contigs copied out of Jack's hifiasm_meta scaffold FASTAs, which
# stay untouched). CheckM2 runs on every circle; GTDB-Tk (2.7.2, db r232) only on the circles that can enter the batch
# (CheckM2 >= 90 / <= 5, or >= 500 kb for the CPR / DPANN rule of bench/batch_select_genomes.py).
# Usage: sbatch scripts/run_rice_genome_qc_slurm.sh [qc dir = batch/rice/qc]
set -uo pipefail
QC=${1:-/groups/banfield/projects/multienv/findel/batch/rice/qc}
T=${SLURM_CPUS_ON_NODE:-1}
export PATH=/shared/software/bin:$PATH
echo "start $(date) host $(hostname) cpus $T qc $QC bins $(ls $QC/bins/*.fa | wc -l)"
if [ ! -s $QC/checkm2/quality_report.tsv ]; then
  checkm2 predict --input $QC/bins -x fa --output-directory $QC/checkm2 --threads $T --force
fi
[ -s $QC/checkm2/quality_report.tsv ] || { echo "ERROR: CheckM2 wrote no quality_report.tsv"; exit 1; }
echo "checkm2 rows $(( $(wc -l < $QC/checkm2/quality_report.tsv) - 1 ))"
mkdir -p $QC/gtdb_in
cat $QC/../assemblies/*.circular.fa.fai | awk -F'\t' '$2>=500000{print $1}' > $QC/gtdb_in.list
awk -F'\t' 'NR>1 && $2>=90 && $3<=5{print $1}' $QC/checkm2/quality_report.tsv >> $QC/gtdb_in.list
# only the circles of THIS qc dir (a qc dir per added sample, e.g. qc_RHA_A58, shares ../assemblies with the others)
sort -u $QC/gtdb_in.list | while read -r c; do [ -s $QC/bins/$c.fa ] && ln -sfn $QC/bins/$c.fa $QC/gtdb_in/$c.fa; done
echo "gtdb input $(ls $QC/gtdb_in | wc -l) circles (HQ or >= 500 kb)"
export GTDBTK_DATA_PATH=/shared/db/gtdbtk/latest
gtdbtk classify_wf --genome_dir $QC/gtdb_in --extension fa --out_dir $QC/gtdb --cpus $T --pplacer_cpus 1
echo "gtdbtk exit $? $(date)"
{ head -1 $QC/gtdb/gtdbtk.bac120.summary.tsv 2>/dev/null || head -1 $QC/gtdb/gtdbtk.ar53.summary.tsv; \
  for f in $QC/gtdb/gtdbtk.bac120.summary.tsv $QC/gtdb/gtdbtk.ar53.summary.tsv; do [ -s "$f" ] && tail -n +2 "$f"; done; } > $QC/gtdb/gtdbtk.all.summary.tsv
echo "classified $(tail -n +2 $QC/gtdb/gtdbtk.all.summary.tsv | wc -l) contigs"
echo "done $(date)"
