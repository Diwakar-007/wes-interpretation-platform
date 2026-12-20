#!/usr/bin/env bash
# Re-filter the four GIAB exomes with pipeline/bin/hard_filter.sh (the pipeline's filters) and benchmark the PASS
# calls with hap.py, to confirm the numbers 02_tune.py computed.
#   bash validation/giab/filters/03_apply.sh
set -euo pipefail
source "$(dirname "$0")/../config.sh"
conda activate ngs
OUT="$GIAB_DIR/filters/applied"
FILT="$GIAB_DIR/filters"
mkdir -p "$OUT/happy"   # hap.py output apart from the query VCFs: its -o prefix would overwrite <sample>.vcf.gz
REFDIR=$(dirname "$REF")
HF="$(cd "$(dirname "$0")/../../../pipeline/bin" && pwd)/hard_filter.sh"

declare -A QUERY=(
  [HG002]="$RUN_DIR/HG002/vcf/HG002.filtered.vcf.gz"
  [HG003]="$HOME/ngs-data/runs/giab_panel/HG003/vcf/HG003.filtered.vcf.gz"
  [HG004]="$HOME/ngs-data/runs/giab_panel/HG004/vcf/HG004.filtered.vcf.gz"
  [HG005]="$HOME/ngs-data/runs/giab_panel/HG005/vcf/HG005.filtered.vcf.gz"
)
for s in ${SAMPLES:-HG002 HG003 HG004 HG005}; do
  if [ ! -s "$OUT/$s.vcf.gz" ]; then
    bcftools annotate -x FILTER -Oz -o "$OUT/$s.unfiltered.vcf.gz" "${QUERY[$s]}"
    bcftools index -t -f "$OUT/$s.unfiltered.vcf.gz"
    bash "$HF" "$OUT/$s.unfiltered.vcf.gz" "$REF" "$OUT/$s.vcf.gz" > "$OUT/$s.filter.log" 2>&1
  fi
  echo "$s filters: $(bcftools view -H "$OUT/$s.vcf.gz" | cut -f7 | sort | uniq -c | sort -rn | head -6 | tr -s ' ' | tr '\n' ',')"
  [ -n "${NO_HAPPY:-}" ] && continue
  if [ ! -s "$OUT/happy/$s.summary.csv" ]; then
    docker run --rm -u "$(id -u):$(id -g)" \
      -v "$REFDIR:/ref:ro" -v "$TRUTH:/truth:ro" -v "$OUT:/out" -v "$FILT:/regions:ro" \
      "$HAPPY_IMAGE" /opt/hap.py/bin/hap.py \
        "/truth/${s}_GRCh38_1_22_v4.2.1_benchmark.vcf.gz" "/out/$s.vcf.gz" -f "/regions/$s.eval.bed" \
        -r "/ref/$(basename "$REF")" -o "/out/happy/$s" --threads 4 --pass-only > "$OUT/$s.happy.log" 2>&1
  fi
  # HG002 also on the >= 20x subset that 04_benchmark.sh made, for the README's coverage-restricted row
  if [ "$s" = HG002 ] && [ -s "$BENCH/eval_cds_20x.bed" ] && [ ! -s "$OUT/happy/HG002_20x.summary.csv" ]; then
    docker run --rm -u "$(id -u):$(id -g)" \
      -v "$REFDIR:/ref:ro" -v "$TRUTH:/truth:ro" -v "$OUT:/out" -v "$BENCH:/regions:ro" \
      "$HAPPY_IMAGE" /opt/hap.py/bin/hap.py \
        "/truth/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz" "/out/HG002.vcf.gz" -f "/regions/eval_cds_20x.bed" \
        -r "/ref/$(basename "$REF")" -o "/out/happy/HG002_20x" --threads 4 --pass-only > "$OUT/HG002_20x.happy.log" 2>&1
  fi
  for f in "$OUT/happy/$s.summary.csv" "$OUT/happy/${s}_20x.summary.csv"; do
    [ -s "$f" ] || continue
    awk -F, 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next} $c["Filter"]=="PASS" {printf "  %-9s %-5s TP %6s FN %5s FP %5s recall %.4f precision %.4f F1 %.4f\n", "'"$(basename "$f" .summary.csv)"'", $c["Type"], $c["TRUTH.TP"], $c["TRUTH.FN"], $c["QUERY.FP"], $c["METRIC.Recall"], $c["METRIC.Precision"], $c["METRIC.F1_Score"]}' "$f"
  done
done
