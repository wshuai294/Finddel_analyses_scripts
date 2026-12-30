#!/bin/bash
#SBATCH -p standard
#SBATCH --qos standard_expand
#SBATCH -c 24
#SBATCH --mem 64G
#SBATCH -J indel_targets
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/indel_targets_%x_%j.out
# Stages of bench/indel_target_genes_data.py (the host gene an InDel interrupts). <code> = the copy of the script
# frozen at submission (<out dir>/code/), never the live tree.
#   sbatch -J it_prepare scripts/run_indel_target_genes_slurm.sh prepare <code> <out dir>      targets + proteins + families
#   sbatch -J it_pfam    scripts/run_indel_target_genes_slurm.sh pfam    <code> <out dir>
#   sbatch -J it_kofam   scripts/run_indel_target_genes_slurm.sh kofam   <code> <out dir>
#   sbatch -J it_emap --mem 96G scripts/run_indel_target_genes_slurm.sh emapper <code> <out dir> dbmem
#     (4th argument dbmem: eggnog.db, 41 GB, is loaded into memory; a positional argument, not --export, which on
#      biotite removes the user's IPC on the node)
set -euo pipefail
STAGE=$1 CODE=$2 OUT=$3
N=$SLURM_CPUS_ON_NODE
PY=/home/shuaiw/miniconda3/envs/finddel/bin/python
echo "start $(date) $(hostname) stage=$STAGE cpus=$N"
if [ "$STAGE" = prepare ]; then
    $PY "$CODE" "$OUT" prepare "$N"
    $PY "$CODE" "$OUT" cluster "$N"
elif [ "$STAGE" = pfam ] || [ "$STAGE" = kofam ]; then
    $PY "$CODE" "$OUT" "$STAGE" "$N"
elif [ "$STAGE" = emapper ]; then
    # eggNOG-mapper 2.1.15 on eggNOG 5.0.2 (/shared/db/eggnog is 7.0.0, which this emapper cannot read), diamond search
    export PATH=/home/shuaiw/miniconda3/envs/eggnog/bin:$PATH
    W=$OUT/work
    TMP=$(mktemp -d -p "${TMPDIR:-/tmp}" emap_XXXXXX)
    DBMEM=""
    [ "${4:-}" = dbmem ] && DBMEM="--dbmem"
    emapper.py -i "$OUT/target_proteins.faa" -o emapper --output_dir "$W" --data_dir /groups/diamond/databases/eggnog --cpu "$N" \
        -m diamond --temp_dir "$TMP" --scratch_dir "$TMP" --override $DBMEM
    rm -rf "$TMP"
else
    echo "unknown stage $STAGE"; exit 1
fi
echo "done $(date)"
