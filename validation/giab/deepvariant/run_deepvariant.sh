#!/usr/bin/env bash
# DeepVariant (WES model, CPU) on the four GIAB exomes, from the pipeline's final BAMs, then hap.py against GIAB
# v4.2.1 in the same evaluation regions as validation/giab/filters (run 01_label.sh first).
#   bash validation/giab/deepvariant/run_deepvariant.sh [HG002 HG003 ...]
set -euo pipefail
source "$(dirname "$0")/../config.sh"
conda activate ngs
DV_IMAGE=${DV_IMAGE:-google/deepvariant:1.6.1}
OUT="$GIAB_DIR/deepvariant"
FILT="$GIAB_DIR/filters"
SHARDS=${SHARDS:-4}
mkdir -p "$OUT"
REFDIR=$(dirname "$REF")

# calling region: MANE CDS +/-10 bp, padded by 100 bp like the pipeline's intervals
CALL_BED="$OUT/calling.bed"
[ -s "$CALL_BED" ] || bedtools slop -i "$REGIONS/mane_cds_pad10.bed" -g "$REF.fai" -b 100 \
  | sort -k1,1V -k2,2n | bedtools merge > "$CALL_BED"

bam_of() {
  case $1 in
    HG002) echo "$RUN_DIR/HG002/bam/HG002.recal.bam" ;;
    *)     echo "$HOME/ngs-data/runs/giab_panel/$1/bam/$1.recal.bam" ;;
  esac
}

SAMPLES=("$@"); [ ${#SAMPLES[@]} -gt 0 ] || SAMPLES=(HG002 HG003 HG004 HG005)
for s in "${SAMPLES[@]}"; do
  bam=$(bam_of "$s")
  if [ ! -s "$OUT/$s.dv.vcf.gz" ]; then
    echo "[deepvariant] $s $(date +%H:%M)"
    start=$(date +%s)
    docker run --rm -u "$(id -u):$(id -g)" \
      -v "$REFDIR:/ref:ro" -v "$(dirname "$bam"):/bam:ro" -v "$OUT:/out" \
      "$DV_IMAGE" /opt/deepvariant/bin/run_deepvariant \
        --model_type=WES --ref="/ref/$(basename "$REF")" --reads="/bam/$(basename "$bam")" \
        --regions="/out/$(basename "$CALL_BED")" --output_vcf="/out/$s.dv.vcf.gz" \
        --intermediate_results_dir="/out/tmp_$s" --num_shards="$SHARDS" > "$OUT/$s.dv.log" 2>&1
    echo "$s $(( ($(date +%s) - start) / 60 )) min" >> "$OUT/runtime.txt"
    rm -rf "$OUT/tmp_$s"
  fi
  if [ ! -s "$OUT/$s.summary.csv" ]; then
    echo "[hap.py] $s"
    docker run --rm -u "$(id -u):$(id -g)" \
      -v "$REFDIR:/ref:ro" -v "$TRUTH:/truth:ro" -v "$OUT:/query:ro" -v "$FILT:/regions:ro" -v "$OUT:/out" \
      "$HAPPY_IMAGE" /opt/hap.py/bin/hap.py \
        "/truth/${s}_GRCh38_1_22_v4.2.1_benchmark.vcf.gz" "/query/$s.dv.vcf.gz" -f "/regions/$s.eval.bed" \
        -r "/ref/$(basename "$REF")" -o "/out/$s" --threads 4 --pass-only > "$OUT/$s.happy.log" 2>&1
  fi
  awk -F, 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next} $c["Filter"]=="PASS" {printf "  %s %-5s TP %6s FN %5s FP %5s recall %.4f precision %.4f F1 %.4f\n", "'$s'", $c["Type"], $c["TRUTH.TP"], $c["TRUTH.FN"], $c["QUERY.FP"], $c["METRIC.Recall"], $c["METRIC.Precision"], $c["METRIC.F1_Score"]}' "$OUT/$s.summary.csv"
done
echo "[deepvariant] done $(date +%H:%M)"
