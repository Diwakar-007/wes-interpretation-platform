#!/usr/bin/env bash
# Compares the pipeline's HG002 calls with the GIAB v4.2.1 truth set using hap.py (GA4GH benchmarking).
# Evaluated region: MANE CDS +/-10 bp  x  GIAB high-confidence regions, chr1-22. Only PASS calls count.
# Also reports metrics restricted to well-covered bases (>= 20x), to separate caller errors from coverage gaps.
set -euo pipefail
source "$(dirname "$0")/config.sh"
conda activate ngs
mkdir -p "$BENCH"
QUERY="$RUN_DIR/HG002/vcf/HG002.filtered.vcf.gz"
[ -f "$QUERY" ] || { echo "Pipeline output not found: $QUERY"; exit 1; }
REFDIR=$(dirname "$REF")

happy() {   # happy <name> <region bed>
  local name=$1 bed=$2
  echo "[hap.py] $name"
  docker run --rm -u "$(id -u):$(id -g)" \
    -v "$REFDIR:/ref:ro" -v "$TRUTH:/truth:ro" -v "$(dirname "$QUERY"):/query:ro" \
    -v "$(dirname "$bed"):/regions:ro" -v "$BENCH:/out" \
    "$HAPPY_IMAGE" /opt/hap.py/bin/hap.py \
      "/truth/$TRUTH_VCF" "/query/$(basename "$QUERY")" \
      -f "/regions/$(basename "$bed")" \
      -r "/ref/$(basename "$REF")" \
      -o "/out/$name" --threads 6 --pass-only
}

happy cds "$REGIONS/eval_cds_x_giab.bed"

# well-covered subset: bases with >= 20x in the final BAM (mosdepth --quantize, MAPQ >= 20)
BAM="$RUN_DIR/HG002/bam/HG002.recal.bam"
if [ ! -s "$BENCH/eval_cds_20x.bed" ]; then
  ( cd "$BENCH" && MOSDEPTH_Q0=LOW MOSDEPTH_Q1=CALLABLE \
      mosdepth -t 4 -n --quantize 0:20: --mapq 20 -b "$REGIONS/eval_cds_x_giab.bed" cov20 "$BAM" )
  zcat "$BENCH/cov20.quantized.bed.gz" | awk '$4=="CALLABLE"' | cut -f1-3 \
    | bedtools intersect -a "$REGIONS/eval_cds_x_giab.bed" -b - \
    | sort -k1,1V -k2,2n | bedtools merge -i - > "$BENCH/eval_cds_20x.bed"
fi
TOT=$(awk '{s+=$3-$2} END{print s}' "$REGIONS/eval_cds_x_giab.bed")
C20=$(awk '{s+=$3-$2} END{print s}' "$BENCH/eval_cds_20x.bed")
echo "[coverage] $(awk -v a="$C20" -v b="$TOT" 'BEGIN{printf "%.1f", 100*a/b}')% of evaluated bases at >= 20x" | tee "$BENCH/coverage.txt"
happy cds_20x "$BENCH/eval_cds_20x.bed"

echo
echo "================ HG002 benchmark (PASS calls) ================"
for name in cds cds_20x; do
  f="$BENCH/$name.summary.csv"; [ -f "$f" ] || continue
  echo "--- $name ---"
  awk -F, 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; printf "%-6s %-6s %9s %7s %7s %8s %8s %8s\n","Type","Filter","TRUTH.TP","FN","FP","Recall","Precis.","F1"; next}
           {printf "%-6s %-6s %9s %7s %7s %8.4f %8.4f %8.4f\n",$c["Type"],$c["Filter"],$c["TRUTH.TP"],$c["TRUTH.FN"],$c["QUERY.FP"],$c["METRIC.Recall"],$c["METRIC.Precision"],$c["METRIC.F1_Score"]}' "$f"
done | tee "$BENCH/RESULTS.txt"
