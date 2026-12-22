#!/usr/bin/env bash
# DeepVariant trio on the GIAB Ashkenazi trio: DeepVariant (WES model) gVCFs for HG002/HG003/HG004 from the
# pipeline's final BAMs, joint-called with GLnexus (GLNEXUS_CONFIG, default its DeepVariant preset, as in
# scripts/trio_genotype.sh), then split and left-aligned like the GATK trio. Score with validation/trio/evaluate.sh.
# Re-running only redoes GLnexus (finished gVCFs are kept).
#   bash validation/trio/dv_trio.sh            (~1 h per sample on 4 CPU threads, one at a time: peaks at ~7 GB)
set -euo pipefail
source "$(dirname "$0")/../giab/config.sh"
conda activate ngs
DV_IMAGE=${DV_IMAGE:-google/deepvariant:1.6.1}
GLNEXUS_IMAGE=${GLNEXUS_IMAGE:-ghcr.io/dnanexus-rnd/glnexus:v1.4.1}
GLNEXUS_CONFIG=${GLNEXUS_CONFIG:-DeepVariant}
OUT="$HOME/ngs-data/validation/trio/dv"
SHARDS=${SHARDS:-4}
mkdir -p "$OUT"
REFDIR=$(dirname "$REF")
# same calling region as validation/giab/deepvariant: MANE CDS +/-10 bp, padded by 100 bp
CALL_BED="$OUT/calling.bed"
[ -s "$CALL_BED" ] || bedtools slop -i "$REGIONS/mane_cds_pad10.bed" -g "$REF.fai" -b 100 \
  | sort -k1,1V -k2,2n | bedtools merge > "$CALL_BED"

bam_of() {
  case $1 in
    HG002) echo "$RUN_DIR/HG002/bam/HG002.recal.bam" ;;
    *)     echo "$HOME/ngs-data/runs/giab_panel/$1/bam/$1.recal.bam" ;;
  esac
}

for s in HG002 HG003 HG004; do
  [ -s "$OUT/$s.g.vcf.gz.tbi" ] && continue
  bam=$(bam_of "$s")
  echo "[deepvariant] $s $(date +%H:%M)"
  start=$(date +%s)
  docker run --rm -u "$(id -u):$(id -g)" \
    -v "$REFDIR:/ref:ro" -v "$(dirname "$bam"):/bam:ro" -v "$OUT:/out" \
    "$DV_IMAGE" /opt/deepvariant/bin/run_deepvariant \
      --model_type=WES --ref="/ref/$(basename "$REF")" --reads="/bam/$(basename "$bam")" \
      --regions="/out/$(basename "$CALL_BED")" --output_vcf="/out/$s.vcf.gz" --output_gvcf="/out/$s.g.vcf.gz" \
      --intermediate_results_dir="/out/tmp_$s" --num_shards="$SHARDS" > "$OUT/$s.dv.log" 2>&1
  echo "$s $(( ($(date +%s) - start) / 60 )) min" >> "$OUT/runtime.txt"
  rm -rf "$OUT/tmp_$s"
done

{
  echo "[glnexus $GLNEXUS_CONFIG] $(date +%H:%M)"
  start=$(date +%s)
  rm -rf "$OUT/GLnexus.DB"
  docker run --rm -u "$(id -u):$(id -g)" -v "$OUT:/out" -w /out "$GLNEXUS_IMAGE" \
    glnexus_cli --config "$GLNEXUS_CONFIG" --bed "/out/$(basename "$CALL_BED")" --mem-gbytes 4 --threads 4 \
      /out/HG002.g.vcf.gz /out/HG003.g.vcf.gz /out/HG004.g.vcf.gz > "$OUT/dv_trio.bcf" 2> "$OUT/glnexus.log"
  rm -rf "$OUT/GLnexus.DB"
  bcftools norm -m -any -f "$REF" -Oz -o "$OUT/dv_trio.vcf.gz" "$OUT/dv_trio.bcf"
  bcftools index -t -f "$OUT/dv_trio.vcf.gz"
  echo "glnexus $(( ($(date +%s) - start) / 60 )) min" >> "$OUT/runtime.txt"
}
echo "trio VCF: $OUT/dv_trio.vcf.gz ($(bcftools view -H "$OUT/dv_trio.vcf.gz" | wc -l) records; samples $(bcftools query -l "$OUT/dv_trio.vcf.gz" | tr '\n' ' '))"
echo "[dv_trio] done $(date +%H:%M)"
