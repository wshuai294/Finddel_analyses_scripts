#!/bin/bash
# The foreign-reads set (2026-10-01, shuai: "增加模拟，看其他物种的 reads 是否会带来假阳性"): the CPR stress host with
# other species / strains over a divergence gradient (bench/simulate_is_family.py --species), each with its own
# structural variants and reads, and an alternative contig of the host (--alt-contig: cell 0's haplotype as a
# hifiasm-like bubble). ONE simulation per seed, THREE mapping regimes on the same reads:
#   A  ref.fa only           the species are not in the assembly: their reads have no better home, primary on the host
#   B  genome.fa - host_alt  the species assembled; finddel map at 0.98 against the whole genome.fa (the 2026-09-15 susan
#                            configuration; a competitive target since 2026-11-04, when Finddel maps to ONE genome and
#                            records no secondaries: regimes B / C are legacy measurements)
#   C  genome.fa             B plus the alt contigs (ALT=bubbles: one host_alt_<k> per cell-0 event with 10 kb flanks, hifiasm's
#                            bubble shape; ALT=whole: cell 0's whole haplotype, the measured extreme): reads of the host's other
#                            alleles may go primary to an alt contig
# Finddel stages as the stress sets (identity 0.98, min support 2, --ref = the mapping reference). Resumable by stage.
# Usage: bench/run_foreign_case.sh <base_ref.fa> <outdir> <seed> [threads=4] [species=0.005,0.01,0.02,0.05,0.1,0.2] [species_depth=10]
set -uo pipefail
REF=$1; OUT=$2; SEED=$3; T=${4:-4}; SPECIES=${5:-0.005,0.01,0.02,0.05,0.1,0.2}; SDEPTH=${6:-10}
CONDA=${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}
LENS=${READ_LENS:-/groups/banfield/projects/multienv/findel/sim/susan_read_lengths.txt}
MI=0.98; MS=2
# the CPR stress parameters (bench/run_stress_cpr.sh / stress_ab/run_ab.sh): 3 IS families, 50 IS + 20 ordinary events, 10 cells
BASE="--is-len 1448,1030,2540 --is-copies 14 --copy-gap 8000 --keep-away 0 --is-del 25 --is-ins 25 --normal-events INS:100,INS:300,INS:500,INS:1000,INS:2000,INS:3000,INS:5000,INS:8000,INS:12000,INS:20000,DEL:100,DEL:300,DEL:500,DEL:1000,DEL:2000,DEL:3000,DEL:5000,DEL:8000,DEL:12000,DEL:20000 --cells 10 --cell-af 0.1,0.3"
cd ${FINDDEL_ROOT:-/home/shuaiw/Finddel}
source bench/vcf_name.sh   # vcf_of: the VCF of a case under either spelling (cases from before the rename)
source $CONDA && conda activate finddel
export OBJC_DISABLE_INITIALIZE_FORK_SAFETY=YES
mkdir -p $OUT/sim; OUT=$(cd $OUT && pwd); S=$OUT/sim      # absolute: the regime directories link to sim/'s files
if [ ! -s $S/genome.fa ]; then
  python bench/simulate_is_family.py --ref $REF --out $S --depth 100 --af 0.5 --read-lengths $LENS --seed $SEED --fragments 1 \
    --foreign-depth 20 $BASE --species $SPECIES --species-depth $SDEPTH --alt-contig ${ALT:-bubbles} > $S/simulate.log 2>&1 || { echo "simulate failed"; tail -5 $S/simulate.log; exit 1; }
fi
# regime B's reference: genome.fa without host_alt
rm -f $S/genome.fa.fai $S/genome.noalt.fa.fai   # a stale index of a regenerated genome.fa misled pysam once (2026-10-01)
if [ ! -s $S/genome.noalt.fa ]; then
  python - <<EOF
import pysam
with pysam.FastxFile("$S/genome.fa") as fa, open("$S/genome.noalt.fa", "w") as out:
    for r in fa:
        if not r.name.startswith("host_alt"):
            out.write(f">{r.name}\n{r.sequence}\n")
EOF
fi
for regime in A B C; do
  O=$OUT/regime_$regime; mkdir -p $O
  case $regime in A) MAPREF=$S/ref.fa;; B) MAPREF=$S/genome.noalt.fa;; C) MAPREF=$S/genome.fa;; esac
  for f in reads.fq truth.tsv contig.txt repeats.tsv species.tsv; do ln -sfn $S/$f $O/$f; done
  if [ ! -s $O/sim.bam.bai ]; then
    python -m finddel.cli map --ref $MAPREF --reads $O/reads.fq -o $O/sim.bam --threads $T --min-identity $MI > $O/map.log 2>&1 || { echo "map failed ($regime)"; exit 1; }
  fi
  R=$MAPREF
  [ -s "$(vcf_of $O/sim)" ] && { echo "$(basename $OUT) $regime: done"; continue; }
  python -m finddel.cli signals $O/sim.bam --contigs $O/contig.txt --seq --ref $R --min-identity $MI -o $O/sim.signals.tsv 2> $O/signals.log
  python -m finddel.cli big-events --threads $T $O/sim.signals.tsv --bam $O/sim.bam --ref $R --min-size 50 --min-support $MS --min-clip 300 --bridge --bridge-fasta $O/sim.ins.fa --pool-fastq $O/reads.fq --workdir $O/sim.pool -o $O/sim.big1k.tsv 2> $O/bigevents.log
  python -m finddel.cli extend $O/sim.big1k.tsv $O/sim.signals.tsv --seeds-fasta $O/sim.ins.fa --bam $O/sim.bam --ref $R --pool-fastq $O/reads.fq --workdir $O/sim.pool --min-support $MS --threads $T --fasta $O/sim.extended.fa -o $O/sim.extended.tsv 2> $O/extend.log
  python -m finddel.cli refine $O/sim.extended.tsv --bam $O/sim.bam --ref $R --min-identity $MI --threads $T $([ -s $O/sim.ins.fa ] && echo --ins-fasta $O/sim.ins.fa) $([ -s $O/sim.extended.fa ] && echo --ins-fasta $O/sim.extended.fa) --min-support $MS --pool-fastq $O/reads.fq --workdir $O/sim.pool -o $O/sim.refined.tsv 2> $O/refine.log
  python -m finddel.cli vcf $O/sim.refined.tsv --ref $R --bam $O/sim.bam --ins-fasta $O/sim.ins.fa --ins-fasta $O/sim.extended.fa --sample sim --min-support $MS --pool-fastq $O/reads.fq --workdir $O/sim.pool --threads $T -o $O/sim.finddel.vcf 2> $O/vcf.log
  echo "$(basename $OUT) $regime: $(grep -vc '^#' $(vcf_of $O/sim)) records"
done
