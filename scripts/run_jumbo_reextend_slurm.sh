#!/bin/bash
#SBATCH -p standard
#SBATCH -c 24
#SBATCH --mem 128G
#SBATCH -J jumbo_reext
#SBATCH -t 24:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/jumbo_reextend_%A_%a.out
# Re-extend the jumbo-phage candidate sites of ONE genome per array task with a budget that cannot be the answer
# (shuai 2026-11-23: 提交，跑重延伸). The screen (ladder/reports/jumbo_phage_screen_2026-11-23.md) found four InDel
# records whose novel sequence geNomad calls a Caudoviricetes virus, and three of them stopped at `finddel extend`'s
# ROUND limit (max_rounds, 50) while sitting at 139 to 195 kb, so their true length is unknown and >= what we have.
# A jumbo phage is >= 200 kb: the question cannot be answered until the walk stops for a reason that is not a limit
# of ours. --max-rounds 500, --max-len / --max-len-one-sided 1,000,000.
#   susan2_40_L   findel_INS_38  >= 195,047 bp  max_rounds after 50 rounds
#   susan2_550_L  findel_INS_112 >= 171,849 bp  max_rounds after 50 rounds
#   susan2_1904_L findel_INS_22  >= 139,140 bp  max_rounds after 50 rounds
#   susan2_1713_L findel_INS_2      150,009 bp  "no growth after 43 rounds": NOT a budget, the walk ran out of reads.
#     Re-extended anyway as the control: with 10x the rounds and 5x the length it must still stop at the same place.
# The whole genome's candidate set is walked, not only these rows: a walk may close by meeting ANOTHER site's walk
# (the pairing logic), and filtering the candidates would remove exactly that possibility.
# Reads: the sample's prebuilt pool (batch/pools/<sample>/pool, 10.2 M reads for susan2, ~80 GB index in RSS -- hence
# --mem 128G, as the linear round's driver gave). The linear run folder is read ONLY; everything is written under
# <jumbo dir>/reextend/<genome_id>/, so run 2026-11-21_55d7578 stays as it is for the other windows.
# Stage command: the extend line of bench/run_contig.sh, same inputs and identities (from the genome's run.tsv).
# Usage: sbatch --array=1-4 --qos standard_expand scripts/run_jumbo_reextend_slurm.sh [<jumbo dir>]
#   manifest: <jumbo dir>/reextend/manifest.tsv (genome_id, sample, record_ids, reported_bp, stop_reason), row = task + 1
#   Login node: SLURM_ARRAY_TASK_ID=<row> SLURM_CPUS_ON_NODE=8 bash scripts/run_jumbo_reextend_slurm.sh
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
JD=${1:-/groups/banfield/projects/multienv/findel/jumbo_phage/2026-11-23}
LINRUN=${LINRUN:-/groups/banfield/projects/multienv/findel/batch/runs/2026-11-21_55d7578/linear}
POOLS=${POOLS:-/groups/banfield/projects/multienv/findel/batch/pools}
MAXROUNDS=${MAXROUNDS:-500}; MAXLEN=${MAXLEN:-1000000}
REPO=${FINDDEL_REPO:-/home/shuaiw/Finddel}; cd $REPO
T=${SLURM_CPUS_ON_NODE:-24}
LINE=$(( ${SLURM_ARRAY_TASK_ID:-1} + 1 ))
ROW=$(sed -n "${LINE}p" "$JD/reextend/manifest.tsv")
[ -n "$ROW" ] || { echo "no row $LINE in $JD/reextend/manifest.tsv"; exit 0; }
IFS=$'\t' read -r GID SAMPLE RECORDS REPORTED STOP <<< "$ROW"
IN=$LINRUN/$GID
OUT=$JD/reextend/$GID
echo "start $(date) host $(hostname) cpus $T  $GID ($SAMPLE) records $RECORDS reported $REPORTED stop_reason $STOP"
echo "  budgets: --max-rounds $MAXROUNDS --max-len $MAXLEN --max-len-one-sided $MAXLEN"

REF=$(awk -F'\t' 'NR==2{print $8}' $IN/run.tsv)
BAM=$(awk -F'\t' 'NR==2{print $10}' $IN/run.tsv)
POOL=$(awk -F'\t' 'NR==2{print $11}' $IN/run.tsv); POOL=${POOL:-$POOLS/$SAMPLE/pool}
MS=$(awk -F'\t' 'NR==2{print $15}' $IN/run.tsv); MS=${MS:-2}
CAND=$IN/$GID.candidates.tsv; [ -s $CAND ] || CAND=$IN/$GID.big1k.tsv     # big-events' table: `finddel run`'s name since 2026-12-07, bench/run_contig.sh's before
for f in "$CAND" "$IN/$GID.signals.tsv" "$REF" "$BAM" "$POOL/pool.fa.mmi"; do
  [ -s "$f" ] || { echo "ERROR: missing input $f"; exit 1; }
done
mkdir -p $OUT
NAME=$GID
/usr/bin/time -f "$GID re-extend wall %e s, RSS %M KB" \
  python -m finddel.cli extend $CAND $IN/$NAME.signals.tsv --seeds-fasta $IN/$NAME.ins.fa \
    --bam $BAM --ref $REF --reuse-pool $POOL --min-support $MS --threads $T \
    --max-rounds $MAXROUNDS --max-len $MAXLEN --max-len-one-sided $MAXLEN \
    --partner-fasta $IN/$NAME.ins.fa.partner.fa --fasta $OUT/$NAME.extended.fa \
    --recruited $OUT/$NAME.recruited -o $OUT/$NAME.extended.tsv 2> $OUT/extend.log
RC=$?
grep -E "wall|pool:|extend total" $OUT/extend.log | sed "s/^/[$GID] /"
[ -s $OUT/$NAME.extended.tsv ] || { echo "done $(date): NO OUTPUT for $GID (rc $RC, see $OUT/extend.log)"; exit 1; }
# what the sites do now, against what they did with the old budgets
python - "$OUT/$NAME.extended.tsv" "$GID" <<'PY'
import csv, sys
path, gid = sys.argv[1], sys.argv[2]


def num(v):
    try:
        return abs(int(v or 0))
    except ValueError:
        return 0


rows = list(csv.DictReader(open(path), delimiter="\t"))
big = [r for r in rows if max(num(r.get("ins_size")), num(r.get("size"))) >= 100_000]
print(f"[{gid}] rows >= 100 kb after the re-extension: {len(big)} of {len(rows)}")
for r in sorted(big, key=lambda r: -max(num(r.get("ins_size")), num(r.get("size"))))[:12]:
    print(f"[{gid}]   {r.get('contig','')}:{r.get('start','')}-{r.get('end','')} {r.get('type','')} "
          f"ins_size={r.get('ins_size','')} size={r.get('size','')} support={r.get('support','')} "
          f"status={(r.get('status') or '')[:130]}")
PY
echo "done $(date)"
