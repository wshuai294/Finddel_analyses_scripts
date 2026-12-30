#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 48G
#SBATCH -J cpr_novelty_genes
#SBATCH -t 3:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/cpr_novelty_genes_%j.out
# CPR element novelty, step 2c: uniform gene calling + domain / tycheposon-HMM / geNomad screen of the catalogue's
# elements >= 5 kb (representative sequences; novelty/work/elements_ge5kb.fna, 180 sequences, 2.9 Mb).
#   pyrodigal -p meta -> proteins; hmmsearch --cut_ga vs full Pfam 36; hmmsearch vs the Hackl 2023 irve-v6 HMMs
#   (as in results/run2/ocean_1/tycheposon_2026-09-26/run_scan_assembly_slurm.sh); geNomad end-to-end (also gives CONJscan).
# Usage: sbatch scripts/run_cpr_novelty_genes_slurm.sh
set -uo pipefail
export PATH=/shared/software/bin:/home/shuaiw/miniconda3/envs/bakta_env/bin:$PATH
CAT=/groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09
W=$CAT/novelty/work; T=${SLURM_CPUS_ON_NODE:-12}
IRVE=/groups/banfield/projects/multienv/findel/results/run2/ocean_1/tycheposon_2026-09-26/irve_data/irve-v6.hmm
cd $W
echo "start $(date) $(hostname) cpus $T"
[ -s prot.faa ] || pyrodigal -p meta -j $T -i elements_ge5kb.fna -a prot.faa -d genes.fna -o genes.gff -f gff
echo "genes $(grep -c '>' prot.faa) $(date)"
[ -s pfam36.domtbl ] || hmmsearch --cpu $T --cut_ga --domtblout pfam36.domtbl -o /dev/null /shared/db/pfam/36/Pfam-A.hmm prot.faa
echo "pfam $(date)"
[ -s irve.tbl ] || hmmsearch --cpu $T --tblout irve.tbl -o /dev/null $IRVE prot.faa
echo "irve $(date)"
if [ ! -s genomad/elements_ge5kb_summary/elements_ge5kb_virus_summary.tsv ]; then
  SINGULARITYENV_PREPEND_PATH=/opt/conda/bin APPTAINERENV_PREPEND_PATH=/opt/conda/bin genomad end-to-end --cleanup --threads $T elements_ge5kb.fna genomad /shared/db/genomad/latest/db > genomad.log 2>&1
fi
echo "genomad done $(date) exit $?"
