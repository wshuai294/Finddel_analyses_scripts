#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 24G
#SBATCH -J findel_satscreen
#SBATCH -t 12:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/satscreen_%j.out
# Phage-satellite screen, steps 3-4 on the element proteins of bench/satellite_screen/collect_elements.py (plan
# 2026-11-09): (a) hmmsearch of every element protein against the full Pfam 36 (project rule: the full Pfam, the
# bakta subset lacks Phage_integrase) and against the 143 SatelliteFinder profiles (Sid / Ash / PLE markers have no
# Pfam family; copied out of the container, db/satellite_finder/models/satellite_profiles.hmm); (b) SatelliteFinder
# 0.9.1 (the published MacSyFinder models P4 / PICI / cfPICI / PLE, container db/satellite_finder/
# satellite_finder_0.9.1.sif) in gembase mode, one element = one replicon, linear topology, the paper's thresholds
# (i-evalue 0.01, profile coverage 0.4, no GA cut-offs are the wrapper's defaults). SatelliteFinder is POSITIVE
# evidence only (it misses elements above ~20 kb; Rossignol et al. 2026 report it missed their 72 kb PICJI): the
# call is bench/satellite_screen/call_satellites.py over the hmmsearch tables.
# Usage: sbatch scripts/run_satellite_screen_slurm.sh [elements dir] [hmm out dir] [satellitefinder out dir]
#   a second universe (the phage set at any size): R=$S/phage_all_sizes; sbatch ... $R/elements $R/hmm $R/satellitefinder
#   Login node for the quick parts: SLURM_CPUS_ON_NODE=8 bash scripts/run_satellite_screen_slurm.sh (the Pfam search
#   is the long part, ~60k proteins x 20k profiles).
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
export PATH=/shared/software/bin:$PATH
S=/groups/banfield/projects/multienv/findel/satellites/2026-11-09
E=${1:-$S/elements}; O=${2:-$S/hmm}; SF=${3:-$S/satellitefinder}
DB=/groups/banfield/projects/multienv/findel/db/satellite_finder
PFAM=/shared/db/pfam/36/Pfam-A.hmm
T=${SLURM_CPUS_ON_NODE:-12}
mkdir -p $O $SF
echo "start $(date) host $(hostname) cpus $T proteins $(grep -c '>' $E/proteins.faa)"

# (a) satellite profiles (fast) then Pfam 36 (long); domtblout, GA cut-offs for Pfam, E 1e-3 for the custom profiles
# (SatelliteFinder itself filters at i-evalue 0.01 and 40 % profile coverage; the call script applies those)
[ -s $O/satprofiles.domtbl ] || hmmsearch --cpu $T -E 1e-3 --domE 1e-3 --domtblout $O/satprofiles.domtbl \
    -o /dev/null $DB/models/satellite_profiles.hmm $E/proteins.faa
echo "satellite profiles done $(date): $(grep -vc '^#' $O/satprofiles.domtbl) domain hits"
[ -s $O/pfam36.domtbl ] || hmmsearch --cpu $T --cut_ga --domtblout $O/pfam36.domtbl -o /dev/null $PFAM $E/proteins.faa
echo "Pfam 36 done $(date): $(grep -vc '^#' $O/pfam36.domtbl) domain hits"

# (b) SatelliteFinder, the four models, gembase mode (header E00001_0001: replicon_gene at the last underscore)
for M in P4 PICI cfPICI PLE; do
  if [ -s $SF/$M/best_solution.tsv ]; then echo "$M exists"; continue; fi
  rm -rf $SF/$M
  apptainer run -c --no-home -B /groups/banfield/projects/multienv/findel:/groups/banfield/projects/multienv/findel \
      $DB/satellite_finder_0.9.1.sif --models $M --sequence-db $E/proteins.faa --db-type gembase \
      --replicon-topology linear -w $T -o $SF/$M > $SF/$M.log 2>&1
  echo "$M done $(date): $(grep -vc '^#' $SF/$M/best_solution.tsv 2>/dev/null) rows in best_solution.tsv"
done
echo "done $(date)"
