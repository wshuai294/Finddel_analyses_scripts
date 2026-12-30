#!/bin/bash
#SBATCH -p standard
#SBATCH -c 24
#SBATCH --mem 96G
#SBATCH -J jumbo_genomad
#SBATCH -t 24:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/jumbo_genomad_%j.out
# The fast screen of the jumbo-phage search (shuai 2026-11-23: "为什么这么慢，只是对大于100kb的indel跑genomad"):
# ONE geNomad run over ALL candidate sequences >= 100 kb of the CPR / DPANN / Omnitrophota genomes, then one pyhmmer
# search of the virion / satellite marker HMM set over geNomad's own proteins. Per-genome `finddel annotate` (job
# 127422 / this folder's annot/) pays bakta per genome -- a full genome annotation each time, 10-16 min per 100 kb --
# and geNomad's database load and mmseqs start-up 59 times over. bakta is only needed to put a flagged sequence in
# the project's prophage class, so it runs afterwards on the few sequences this screen flags.
# Input:  <jumbo dir>/screen/findel_sv.fna (bench/jumbo_phage_candidates.py fasta; the name is fixed, geNomad's
#         prefix IS the file stem and finddel/annotate.py parses that name).
# Output: <jumbo dir>/screen/genomad/ (the tables finddel/annotate.py reads), screen/markers.domtbl,
#         then <jumbo dir>/screen_results.tsv (bench/jumbo_phage_candidates.py screen).
# The work directory is NODE-LOCAL: output directories created under /groups on 2026-11-23 turned into directory
# entries whose inode was gone and bakta died 15 s in on every compute node (see scripts/run_jumbo_annot_slurm.sh).
# Usage: sbatch --qos standard_expand scripts/run_jumbo_genomad_slurm.sh [<jumbo dir>]
#   Login node: SLURM_CPUS_ON_NODE=8 bash scripts/run_jumbo_genomad_slurm.sh [<dir>]
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
export PATH=/shared/software/bin:$PATH          # geNomad singularity wrapper
JD=${1:-/groups/banfield/projects/multienv/findel/jumbo_phage/2026-11-23}
REPO=${FINDDEL_REPO:-/home/shuaiw/Finddel}; cd $REPO
T=${SLURM_CPUS_ON_NODE:-24}
STEM=$(python -m finddel.naming annot $JD/screen) || { echo "finddel.naming failed (no finddel package on this code path?)" >&2; exit 1; }   # findel_sv for a screen folder from before the rename, else finddel_sv
FNA=$JD/screen/$STEM.fna
[ -s "$FNA" ] || { echo "ERROR: no screen FASTA at $FNA (run `bench/jumbo_phage_candidates.py fasta` first)"; exit 1; }
echo "start $(date) host $(hostname) cpus $T  $(grep -c '>' $FNA) sequences, $(stat -c %s $FNA) bytes"

W=/tmp/jumbo_genomad_${SLURM_JOB_ID:-$$}
trap 'rm -rf $W' EXIT
mkdir -p $W || { echo "ERROR: no node-local work dir $W"; exit 1; }
cp $FNA $W/$STEM.fna
df -h /tmp | tail -1 | sed 's/^/local disk /'

/usr/bin/time -f "geNomad wall %e s, RSS %M KB" python - "$W" "$T" "$STEM" <<'PY'
import sys, subprocess
sys.path.insert(0, ".")
from finddel import annotate as fan
w, threads, stem = sys.argv[1], int(sys.argv[2]), sys.argv[3]
cmd = fan.genomad_command(f"{w}/{stem}.fna", f"{w}/genomad", threads=threads)
print("[jumbo] " + cmd, flush=True)
subprocess.run(cmd, shell=True, check=True)   # no timeout: SLURM owns the walltime (CLAUDE.md)
PY
RC=$?
echo "geNomad rc $RC $(date)"

# the virion / satellite marker HMMs over geNomad's proteins (pyrodigal-gv called them; no bakta needed here)
FAA=$W/genomad/${STEM}_annotate/${STEM}_proteins.faa
if [ -s "$FAA" ]; then
  # log= takes a CALLABLE (finddel/annotate.py _say calls it); log=sys.stdout raised TypeError after the table was
  # already written (job 127578), so the domtbl was complete and only the summary line was lost.
  /usr/bin/time -f "markers wall %e s, RSS %M KB" python - "$FAA" "$W/markers.domtbl" "$T" <<'PY'
import sys
sys.path.insert(0, ".")
from finddel import annotate as fan
fan.run_markers(sys.argv[1], sys.argv[2], threads=int(sys.argv[3]), log=lambda m: print(m, flush=True))
PY
else
  echo "WARNING: no geNomad proteins at $FAA, marker search skipped"
fi

mkdir -p $JD/screen/genomad
for d in ${STEM}_aggregated_classification ${STEM}_annotate ${STEM}_find_proviruses \
         ${STEM}_marker_classification ${STEM}_nn_classification ${STEM}_summary; do
  [ -d $W/genomad/$d ] && cp -r $W/genomad/$d $JD/screen/genomad/ 2>/dev/null
done
cp -f $W/genomad/*.log $JD/screen/genomad/ 2>/dev/null
cp -f $W/markers.domtbl $JD/screen/ 2>/dev/null
AGG=$JD/screen/genomad/${STEM}_aggregated_classification/${STEM}_aggregated_classification.tsv
[ -s "$AGG" ] || { echo "done $(date): NO geNomad CLASSIFICATION (rc $RC)"; exit 1; }
echo "copied back: $(wc -l < $AGG) classification rows"
# The same wrapper serves the re-extension round (JD=<jumbo dir>/reextend, whose screen/<stem>.fna holds the new
# walks): that folder has no records_ge100kb.tsv, so the joining step is the one for whatever index is there.
if [ -s $JD/records_ge100kb.tsv ]; then
  python bench/jumbo_phage_candidates.py screen --out $JD
elif [ -s $JD/screen/fasta_index.tsv ]; then
  python bench/jumbo_phage_candidates.py reextend-screen --out $(dirname $JD)
fi
echo "done $(date)"
