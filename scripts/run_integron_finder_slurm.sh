#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 48G
#SBATCH -J integron_finder
#SBATCH -t 24:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/integron_finder_%A_%a.out
# IntegronFinder 2 (--local-max --circ) on the circular genomes of a release, for bench/integron_shuffling.py: which
# InDels are cassettes of an integron. One array task = one chunk of the genome list; task 0 = cmsearch of the attC
# model over the InDel sequences themselves (an inserted cassette is not in the reference genome, so the genome scan
# cannot see its attC site).
# Usage: sbatch -c 24 --qos standard_expand --array=0-N%6 scripts/run_integron_finder_slurm.sh <work dir>
#   work dir  holds chunks/chunk_<k>.tsv (genome_id <tab> genome FASTA; written by `integron_shuffling.py list`) and
#             indel_seqs.fna (a link to the release's complete_indels_ge500bp.fna)
# A genome whose result folder holds a .summary file is skipped, so a resubmission continues.
set -euo pipefail
W=$1
K=${SLURM_ARRAY_TASK_ID}
T=${SLURM_CPUS_ON_NODE:-12}
E=/groups/banfield/projects/multienv/findel/envs/integron_finder
export PATH=$E/bin:$PATH
echo "start $(date) host $(hostname) cpus $T task $K"

if [ "$K" -eq 0 ]; then
    CM=$E/lib/python3.15/site-packages/integron_finder/data/Models/attc_4.cm
    # -Z 6: the E-value of a hit as in a 3 Mb replicon (both strands), the scale IntegronFinder judges a genome hit on
    cmsearch --cpu $T -Z 6 -E 1 --tblout $W/indel_attc.tbl.tmp $CM $W/indel_seqs.fna > /dev/null
    mv $W/indel_attc.tbl.tmp $W/indel_attc.tbl
    echo "attC hits in InDel sequences: $(grep -vc '^#' $W/indel_attc.tbl || true)"
else
    mkdir -p $W/genomes
    J=$(( T / 3 ))
    run_one() {
        g=$1; fa=$2; out=$3
        if ls $out/Results_Integron_Finder_$g/*.summary > /dev/null 2>&1; then return 0; fi
        integron_finder --local-max --circ --cpu 3 --outdir $out --mute "$fa" > $out/$g.log 2>&1 || echo "FAILED $g"
    }
    export -f run_one
    cut -f1,2 $W/chunks/chunk_$K.tsv | xargs -P $J -n 2 bash -c 'run_one "$0" "$1" '"$W/genomes"
    echo "chunk $K: $(wc -l < $W/chunks/chunk_$K.tsv) genomes"
fi
echo "done $(date)"
