#!/bin/bash
#SBATCH -p memory
#SBATCH -c 24
#SBATCH --mem 200G
#SBATCH -J findel_gtdbtk
#SBATCH -t 24:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/gtdbtk_%j.out
# GTDB-Tk (2.7.2, db r232) on a folder of one-contig "genomes" (<dir>/bins/<contig>.fa), the run2 convention
# (user_genome = contig name). Written for the linear CPR / DPANN / Omnitrophota round (shuai 2026-11-21: "对于注释成
# DPANN CPR 和 omnitrophota 的 contig，即使不是 circular，我们也跑下 finddel"): the rice assemblies had GTDB only on
# their circles (scripts/run_rice_genome_qc_slurm.sh), so their linear contigs >= 500 kb get classified here.
# Output: <dir>/gtdb/gtdbtk.{bac120,ar53}.summary.tsv and gtdbtk.all.summary.tsv (both tables, one header).
# Usage: sbatch --qos standard_expand scripts/run_gtdbtk_contigs_slurm.sh <dir>
set -uo pipefail
D=${1:?dir with bins/}
T=${SLURM_CPUS_ON_NODE:-1}
export PATH=/shared/software/bin:$PATH
export GTDBTK_DATA_PATH=/shared/db/gtdbtk/latest
echo "start $(date) host $(hostname) cpus $T dir $D bins $(ls $D/bins/*.fa | wc -l)"
gtdbtk classify_wf --genome_dir $D/bins --extension fa --out_dir $D/gtdb --cpus $T --pplacer_cpus 1
echo "gtdbtk exit $? $(date)"
{ head -1 $D/gtdb/gtdbtk.bac120.summary.tsv 2>/dev/null || head -1 $D/gtdb/gtdbtk.ar53.summary.tsv; \
  for f in $D/gtdb/gtdbtk.bac120.summary.tsv $D/gtdb/gtdbtk.ar53.summary.tsv; do [ -s "$f" ] && tail -n +2 "$f"; done; } > $D/gtdb/gtdbtk.all.summary.tsv
echo "classified $(tail -n +2 $D/gtdb/gtdbtk.all.summary.tsv | wc -l) contigs"
echo "done $(date)"
