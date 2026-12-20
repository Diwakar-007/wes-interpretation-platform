#!/usr/bin/env bash
# Label every call (PASS or not) of the GIAB exomes TP/FP with hap.py, for tuning and testing variant filters.
#   bash validation/giab/filters/01_label.sh
# HG002 comes from validation/giab (the benchmark run); HG003/HG004/HG005 from the CNV reference panel
# (validation/cnv/01_panel.sh). Truth: GIAB v4.2.1 GRCh38. Region: MANE CDS +/-10 bp x each sample's benchmark BED.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
conda activate ngs
OUT="$GIAB_DIR/filters"
mkdir -p "$OUT" "$TRUTH"
REFDIR=$(dirname "$REF")

declare -A PATHS=(
  [HG002]="AshkenazimTrio/HG002_NA24385_son"
  [HG003]="AshkenazimTrio/HG003_NA24149_father"
  [HG004]="AshkenazimTrio/HG004_NA24143_mother"
  [HG005]="ChineseTrio/HG005_NA24631_son"
)
declare -A QUERY=(
  [HG002]="$RUN_DIR/HG002/vcf/HG002.filtered.vcf.gz"
  [HG003]="$HOME/ngs-data/runs/giab_panel/HG003/vcf/HG003.filtered.vcf.gz"
  [HG004]="$HOME/ngs-data/runs/giab_panel/HG004/vcf/HG004.filtered.vcf.gz"
  [HG005]="$HOME/ngs-data/runs/giab_panel/HG005/vcf/HG005.filtered.vcf.gz"
)

for s in HG002 HG003 HG004 HG005; do
  base="$GIAB_FTP/release/${PATHS[$s]}/NISTv4.2.1/GRCh38"
  vcf="${s}_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
  for f in "$vcf" "$vcf.tbi"; do
    [ -s "$TRUTH/$f" ] || wget -q -O "$TRUTH/$f" "$base/$f"
  done
  bed="$TRUTH/${s}_benchmark.bed"
  if [ ! -s "$bed" ]; then      # prefer the BED without regions inconsistent with the trio, when published
    wget -q -O "$bed" "$base/${s}_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed" \
      || wget -q -O "$bed" "$base/${s}_GRCh38_1_22_v4.2.1_benchmark.bed"
  fi
  region="$OUT/${s}.eval.bed"
  bedtools intersect -a "$REGIONS/mane_cds_pad10.bed" -b "$bed" | grep -E '^chr([0-9]+)\b' \
    | sort -k1,1V -k2,2n | bedtools merge > "$region"
  if [ ! -s "$OUT/$s.vcf.gz" ]; then
    q="${QUERY[$s]}"
    echo "[hap.py] $s ($(awk '{n+=$3-$2} END{print n}' "$region") bp)"
    docker run --rm -u "$(id -u):$(id -g)" \
      -v "$REFDIR:/ref:ro" -v "$TRUTH:/truth:ro" -v "$(dirname "$q"):/query:ro" -v "$OUT:/out" \
      "$HAPPY_IMAGE" /opt/hap.py/bin/hap.py \
        "/truth/$vcf" "/query/$(basename "$q")" -f "/out/$(basename "$region")" \
        -r "/ref/$(basename "$REF")" -o "/out/$s" --threads 4 > "$OUT/$s.happy.log" 2>&1
  fi
  awk -F, 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next} $c["Filter"]=="ALL" {printf "  %s %-5s all calls: TP %6s FN %5s FP %5s\n", "'$s'", $c["Type"], $c["TRUTH.TP"], $c["TRUTH.FN"], $c["QUERY.FP"]}' "$OUT/$s.summary.csv"
done
echo "[label] done"
