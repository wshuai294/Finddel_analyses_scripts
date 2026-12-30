#!/bin/bash
# Score every caller of the HG002 chr20 pilot against GIAB HG002 SVs Tier1 v0.6 with truvari
# (v4/v5 defaults: refdist 500, pctseq 0.7, pctsize 0.7; --passonly --includebed tier1_chr20.bed).
# SVIM is pre-filtered on INFO/SUPPORT >= 2 (it has no support option; the sacchari3 precedent).
# Runs after bench/run_hg002_chr20.sh. Writes $OUT/truvari/summary.tsv.
# Usage: [CHR=20] bench/run_hg002_truvari.sh (the scoring bed is Tier1 restricted to $CHR)
set -uo pipefail
ROOT=${FINDDEL_ROOT:-/home/shuaiw/Finddel}
CHR=${CHR:-20}
DATA=${HG002_DATA:-$ROOT/findel_data/hg002}
OUT=${HG002_OUT:-$ROOT/results/mac_hg002_chr$CHR}
REF=$DATA/ref/hs37d5.fa
# HG002_TRUTH / HG002_BED override the truth (the CHM13-diluted set of bench/chm13_truth_filter.py, plan item A')
TRUTH=${HG002_TRUTH:-$DATA/truth/HG002_SVs_Tier1_v0.6.vcf.gz}
BED=${HG002_BED:-$DATA/truth/tier1_chr$CHR.bed}
[ -s $BED ] || awk -v c=$CHR '$1==c' $DATA/truth/HG002_SVs_Tier1_v0.6.bed > $BED
source "${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}" && conda activate sv_bench
TV=$OUT/truvari; mkdir -p $TV/vcf

# finddel: LOW_IDENTITY / WEAK_CLOSURE are informational flags, not rejections (the susan / run2
# convention keeps those records); truvari --passonly would drop them, so the scored VCF relabels
# them PASS and keeps out only LOWER_BOUND (incomplete ALT) and REFINE_INCONSISTENT.
# findel_strict scores the raw FILTER column as written, for reference.
FINDDEL_RAW=$OUT/hg002_chr$CHR/hg002_chr$CHR.finddel.b37.vcf
[ -s $FINDDEL_RAW ] || FINDDEL_RAW=$OUT/hg002_chr$CHR/hg002_chr$CHR.findel.b37.vcf   # a run from before the rename
if [ -s $FINDDEL_RAW ]; then
  # complete events only (the project's review-folder rule: no BND, no LOWER_BOUND); a one-sided
  # BND's tail ALT is partial evidence, not a sequence-resolved call, and its multi-allelic tail
  # ALTs are what truvari refuses outright
  awk 'BEGIN{FS=OFS="\t"} /^#/{print; next}
       $8 !~ /SVTYPE=BND/ && $7 !~ /LOWER_BOUND/ {print}' \
    $FINDDEL_RAW > $TV/vcf/findel.strict.vcf
  # SVTYPE=REP is Finddel's replacement type; truvari's default typematch can never pair it with an
  # INS/DEL truth entry, so the SCORED copy retypes it by its SVLEN sign (the record itself, REF/ALT
  # and coordinates, is untouched - the same benchmark-level translation as the FILTER relabel)
  awk 'BEGIN{FS=OFS="\t"} /^#/{print; next}
       $7 !~ /REFINE_INCONSISTENT/ {
         $7="PASS"
         if ($8 ~ /SVTYPE=REP/) {
           t = ($8 ~ /SVLEN=-/) ? "DEL" : "INS"
           sub(/SVTYPE=REP/, "SVTYPE=" t, $8)
         }
         print}' \
    $TV/vcf/findel.strict.vcf > $TV/vcf/findel.relabel.vcf
fi

# caller name -> raw VCF (no associative array: macOS ships bash 3.2)
raw_vcf() {
  case $1 in
    findel)               echo $TV/vcf/findel.relabel.vcf ;;
    findel_strict)        echo $TV/vcf/findel.strict.vcf ;;
    sniffles2)            echo $OUT/tools/sniffles/sniffles_default.vcf ;;
    sniffles2_besteffort) echo $OUT/tools/sniffles/sniffles_besteffort.vcf ;;
    cutesv)               echo $OUT/tools/cutesv/cutesv.vcf ;;
    svim)                 echo $OUT/tools/svim/variants.vcf ;;
  esac
}

for c in findel findel_strict sniffles2 sniffles2_besteffort cutesv svim; do
  RAW=$(raw_vcf $c)
  [ -s "$RAW" ] || { echo "SKIP $c: $RAW missing"; continue; }
  PREP=$TV/vcf/$c.vcf.gz
  if [ "$c" = svim ]; then
    bcftools view -i 'INFO/SUPPORT>=2' $RAW | bcftools sort -Oz -o $PREP - 2>/dev/null
  else
    bcftools norm -m -any $RAW 2>/dev/null | bcftools sort -Oz -o $PREP - 2>/dev/null
  fi
  bcftools index -t -f $PREP
  # single = the truvari default (one record per truth entry), the community-standard numbers;
  # multi = a truth entry may absorb several records, which removes the penalty on Finddel's
  # per-allele record convention symmetrically for every caller (the figure uses multi).
  rm -rf "${TV:?}/${c:?}" "${TV:?}/${c:?}_pickmulti"
  truvari bench -b $TRUTH -c $PREP -f $REF --includebed $BED --passonly -o $TV/$c \
    > $TV/$c.log 2>&1 || { echo "FAIL $c (see $TV/$c.log)"; continue; }
  truvari bench -b $TRUTH -c $PREP -f $REF --includebed $BED --passonly --pick multi -o $TV/${c}_pickmulti \
    > $TV/${c}_pickmulti.log 2>&1 || echo "FAIL $c pick multi (see $TV/${c}_pickmulti.log)"
  python - "$c" $TV/$c/summary.json <<'EOF'
import json, sys
c, path = sys.argv[1], sys.argv[2]
s = json.load(open(path))
print(f"{c}\tTP={s['TP-base']}\tFN={s['FN']}\tFP={s['FP']}\trecall={s['recall']:.4f}\tprecision={s['precision']:.4f}\tf1={(s['f1'] or 0):.4f}")
EOF
done

# one table, both picks
python - $TV <<'EOF' > $TV/summary.tsv
import json, os, sys
tv = sys.argv[1]
cols = ["caller", "pick", "TP", "FN", "FP", "recall", "precision", "f1", "gt_concordance"]
print("\t".join(cols))
for c in ["findel", "findel_strict", "sniffles2", "sniffles2_besteffort", "cutesv", "svim"]:
  for pick, sub in (("single", c), ("multi", c + "_pickmulti")):
    p = os.path.join(tv, sub, "summary.json")
    if not os.path.exists(p):
        continue
    s = json.load(open(p))
    print("\t".join(str(x) for x in [c, pick, s["TP-base"], s["FN"], s["FP"],
          round(s["recall"], 4), round(s["precision"], 4),
          round(s["f1"], 4) if s["f1"] is not None else "NA",
          round(s.get("gt_concordance") or 0, 4)]))
EOF
column -t $TV/summary.tsv
