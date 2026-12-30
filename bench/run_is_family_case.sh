#!/bin/bash
# One IS-family case (bench/simulate_is_family.py): a host with a dispersed multi-copy IS, some copies polymorphic,
# foreign genomes carrying the same family, optionally a fragmented host; Finddel gets ONE contig as --ref and the
# whole read set, as on the real metagenomes (2026-09-21, susan2 3366_C).
#
# Usage: bench/run_is_family_case.sh <base_ref.fa> <outdir> <af> <depth> <threads> <fragments> [seed=1] [foreign_depth=20] [sim_extra]
# Resumable by stage like bench/run_sim_case.sh: an existing sim.bam skips simulate + map, an existing competitor
# VCF skips that caller; the Finddel stages always run unless SKIP_FINDDEL=1 and the sim VCF exists (used to add
# the competitors to a finished arm). sniffles2 (default and best-effort), cuteSV and SVIM run on the same BAM with
# the parameters of bench/run_sim_case.sh (env sv_bench).
set -uo pipefail
REF=$1; OUT=$2; AF=$3; DEPTH=$4; T=${5:-8}; FRAG=${6:-1}; SEED=${7:-1}; FDEPTH=${8:-20}; EXTRA=${9:-}
CONDA=${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}
# READ_LENS: empirical read lengths (default the susan pool, median 2,364 bp); READ_LENS=none draws the simulator's own
# long-read distribution (the grid's, median ~7.6 kb). MAP_GENOME=1 (round 14, DESIGN.md 2026-09-22 4_C): map every
# read against the WHOLE genome.fa (all host fragments + the foreign genomes) and analyse the one fragment with
# --contigs, --ref genome.fa - the 2026-09-15 susan configuration, the only one in which a read's primary can sit on
# another contig while its supplementary sits on the analysed one (a competitive target since 2026-11-04, when Finddel
# maps to ONE genome and records no secondaries: a legacy regime).
LENS=${READ_LENS:-/groups/banfield/projects/multienv/findel/sim/susan_read_lengths.txt}
MI=0.98; MS=2
cd ${FINDDEL_ROOT:-/home/shuaiw/Finddel}
source bench/vcf_name.sh   # vcf_of: the VCF of a case under either spelling (cases from before the rename)
mkdir -p $OUT
source $CONDA && conda activate finddel
LENARG=$([ "$LENS" = none ] && echo "" || echo "--read-lengths $LENS")
if [ "${MAP_GENOME:-0}" = 1 ]; then MAPREF=$OUT/genome.fa; else MAPREF=$OUT/ref.fa; fi
if [ ! -s $OUT/sim.bam.bai ]; then
  python bench/simulate_is_family.py --ref $REF --out $OUT --depth $DEPTH --af $AF $LENARG --seed $SEED \
    --fragments $FRAG --foreign-depth $FDEPTH $EXTRA > $OUT/simulate.log 2>&1 || { echo "simulate failed"; tail -5 $OUT/simulate.log; exit 1; }
  # every read of the community against the ONE analysed contig (or, MAP_GENOME=1, the whole genome.fa)
  python -m finddel.cli map --ref $MAPREF --reads $OUT/reads.fq -o $OUT/sim.bam --threads $T --min-identity $MI > $OUT/map.log 2>&1
fi
R=$MAPREF
if [ "${SKIP_FINDDEL:-0}" != 1 ] || [ ! -s "$(vcf_of $OUT/sim)" ]; then
python -m finddel.cli signals $OUT/sim.bam --contigs $OUT/contig.txt --seq --ref $R --min-identity $MI -o $OUT/sim.signals.tsv 2> $OUT/signals.log
python -m finddel.cli big-events --threads $T $OUT/sim.signals.tsv --bam $OUT/sim.bam --ref $R --min-size 50 --min-support $MS \
  --min-clip 300 --bridge --bridge-fasta $OUT/sim.ins.fa --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool -o $OUT/sim.big1k.tsv 2> $OUT/bigevents.log
python -m finddel.cli extend $OUT/sim.big1k.tsv $OUT/sim.signals.tsv --seeds-fasta $OUT/sim.ins.fa --bam $OUT/sim.bam --ref $R \
  --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool --min-support $MS --threads $T --fasta $OUT/sim.extended.fa -o $OUT/sim.extended.tsv 2> $OUT/extend.log
python -m finddel.cli refine $OUT/sim.extended.tsv --bam $OUT/sim.bam --ref $R --min-identity $MI --threads $T $([ -s $OUT/sim.ins.fa ] && echo --ins-fasta $OUT/sim.ins.fa) $([ -s $OUT/sim.extended.fa ] && echo --ins-fasta $OUT/sim.extended.fa) \
  --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool -o $OUT/sim.refined.tsv 2> $OUT/refine.log
python -m finddel.cli vcf $OUT/sim.refined.tsv --ref $R --bam $OUT/sim.bam --ins-fasta $OUT/sim.ins.fa \
  --ins-fasta $OUT/sim.extended.fa --sample sim --min-support $MS --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool --threads $T -o $OUT/sim.finddel.vcf 2> $OUT/vcf.log
fi
echo "$(basename $OUT): $(grep -vc '^#' $(vcf_of $OUT/sim)) records; by type:"
grep -v '^#' $(vcf_of $OUT/sim) | awk -F'\t' '{match($8,/SVTYPE=[A-Z]+/); match($8,/SVLEN=-?[0-9]+/); l=substr($8,RSTART+6,RLENGTH-6); match($8,/SVTYPE=[A-Z]+/); print substr($8,RSTART+7,RLENGTH-7), (l<0?-l:l)}' | sort | uniq -c
# competitors, same BAM, same reference (the ONE contig), parameters of bench/run_sim_case.sh
mkdir -p $OUT/tools/sniffles $OUT/tools/cutesv/work $OUT/tools/svim
conda activate sv_bench
[ -s $OUT/tools/sniffles/sniffles_default.vcf ] || sniffles --input $OUT/sim.bam --vcf $OUT/tools/sniffles/sniffles_default.vcf --reference $R --minsupport 2 --minsvlen 50 --threads $T --allow-overwrite > $OUT/tools/sniffles/default.log 2>&1
[ -s $OUT/tools/sniffles/sniffles_besteffort.vcf ] || sniffles --input $OUT/sim.bam --vcf $OUT/tools/sniffles/sniffles_besteffort.vcf --reference $R --minsupport 2 --minsvlen 50 --threads $T --mosaic --mosaic-include-germline --max-svlen-mosaic 1000000 --allow-overwrite > $OUT/tools/sniffles/besteffort.log 2>&1
[ -s $OUT/tools/cutesv/cutesv.vcf ] || { rm -rf $OUT/tools/cutesv/work/*; cuteSV $OUT/sim.bam $R $OUT/tools/cutesv/cutesv.vcf $OUT/tools/cutesv/work --max_cluster_bias_INS 1000 --diff_ratio_merging_INS 0.9 --max_cluster_bias_DEL 1000 --diff_ratio_merging_DEL 0.5 --min_support 2 --min_size 50 --genotype --threads $T > $OUT/tools/cutesv/cutesv.log 2>&1; }
[ -s $OUT/tools/svim/variants.vcf ] || { rm -rf $OUT/tools/svim/*; svim alignment $OUT/tools/svim $OUT/sim.bam $R --min_sv_size 50 --minimum_depth 2 --min_mapq 20 ${SVIM_EXTRA:-} > $OUT/tools/svim/svim.log 2>&1 || true; }
for t in sniffles/sniffles_default.vcf sniffles/sniffles_besteffort.vcf cutesv/cutesv.vcf svim/variants.vcf; do echo "  $t: $(grep -vc '^#' $OUT/tools/$t 2>/dev/null || echo 0) records"; done
