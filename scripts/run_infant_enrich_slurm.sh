#!/bin/bash
#SBATCH -p standard
#SBATCH --qos standard_expand
#SBATCH -c 24
#SBATCH --mem 64G
#SBATCH -J infant_enrich
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/infant_enrich_%x_%A_%a.out
# Annotation stages of the infant gut KEGG / GO enrichment (bench/infant_enrich_data.py). <code> = the copy of
# bench/infant_enrich_data.py frozen at submission (<out dir>/code/), never the live tree.
#   sbatch -J ie_prepare            scripts/run_infant_enrich_slurm.sh prepare <code> <out dir> <n emapper chunks>
#   sbatch -J ie_kofam --array=0-9%5 scripts/run_infant_enrich_slurm.sh kofam   <code> <out dir> 10
#   sbatch -J ie_emap  --array=0-9%5 scripts/run_infant_enrich_slurm.sh emapper <code> <out dir>
#     (EMAPPER_DBMEM=1 in the environment: eggnog.db, 41 GB, is loaded into memory, --mem 90G; without it the annotation
#      step does 2.5-3 queries / s from the sqlite file on NFS = 2.5 h per 31,500 proteins)
#   sbatch -J ie_ipr   --array=0-9%5 scripts/run_infant_enrich_slurm.sh ipr     <code> <out dir>
# standard_expand full: add `--qos standard -c 12` (the default lane, 10 running jobs).
set -euo pipefail
STAGE=$1 CODE=$2 OUT=$3
N=$SLURM_CPUS_ON_NODE
T=${SLURM_ARRAY_TASK_ID:-0}
PY=/home/shuaiw/miniconda3/envs/finddel/bin/python
echo "start $(date) $(hostname) stage=$STAGE task=$T cpus=$N"
if [ "$STAGE" = prepare ]; then
    $PY "$CODE" "$OUT" prepare "$N" "$4"
elif [ "$STAGE" = kofam ]; then
    $PY "$CODE" "$OUT" kofam "$N" "$T" "$4"
elif [ "$STAGE" = emapper ]; then
    # eggNOG-mapper 2.1.15, diamond search, GO terms from orthologs with non-electronic evidence (the default).
    # Database: eggNOG 5.0.2 of /groups/diamond/databases/eggnog; /shared/db/eggnog is eggNOG 7.0.0, whose sqlite schema
    # emapper 2.1.15 cannot read (the annotation step fails with "no such column: name", tested 2026-11-13).
    export PATH=/home/shuaiw/miniconda3/envs/eggnog/bin:$PATH
    W=$OUT/work
    if [ ! -s "$W/emapper_$T.emapper.annotations.done" ]; then
        TMP=$(mktemp -d -p "${TMPDIR:-/tmp}" emap_XXXXXX)
        emapper.py -i "$W/reps_$T.faa" -o "emapper_$T" --output_dir "$W" --data_dir /groups/diamond/databases/eggnog --cpu "$N" -m diamond \
            --temp_dir "$TMP" --scratch_dir "$TMP" --override ${EMAPPER_DBMEM:+--dbmem}
        rm -rf "$TMP"
        date > "$W/emapper_$T.emapper.annotations.done"
    fi
elif [ "$STAGE" = ipr ]; then
    # InterProScan 5.69-101.0, HMM member databases only, GO terms by InterPro2GO (--goterms); -dp = no lookup service.
    # eggNOG-mapper leaves most mobile-element genes without a GO term (integrases, DNA methylases); InterPro2GO has them.
    W=$OUT/work
    if [ ! -s "$W/ipr_$T.tsv.done" ]; then
        TMP=$(mktemp -d -p "${TMPDIR:-/tmp}" ipr_XXXXXX)
        /shared/software/bin/interproscan.sh -i "$W/reps_$T.faa" -f tsv -appl Pfam,NCBIfam,Hamap,PIRSF --goterms -dp -cpu "$N" \
            -o "$W/ipr_$T.tsv" -T "$TMP"
        rm -rf "$TMP"
        date > "$W/ipr_$T.tsv.done"
    fi
else
    echo "unknown stage $STAGE"; exit 1
fi
echo "done $(date)"
