#!/usr/bin/env bash
# Score the GATK trio (scripts/trio_genotype.sh) and, if present, the DeepVariant + GLnexus trio (dv_trio.sh)
# against GIAB truth for HG002/HG003/HG004. Writes ~/ngs-data/validation/trio/eval/{gatk,deepvariant}.json.
#   bash validation/trio/evaluate.sh
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/../giab/config.sh"
conda activate ngs
T="$HOME/ngs-data/validation/trio"
E="$T/eval"
mkdir -p "$E"
FILT="$GIAB_DIR/filters"

# region: GIAB benchmark of all three samples, coding exons (+/-10 bp)
bedtools intersect -a "$FILT/HG002.eval.bed" -b "$FILT/HG003.eval.bed" \
  | bedtools intersect -a - -b "$FILT/HG004.eval.bed" | sort -k1,1V -k2,2n | bedtools merge > "$E/region.bed"
echo "region: $(awk '{s+=$3-$2} END {printf "%.2f Mb", s/1e6}' "$E/region.bed")"

subset() {   # in out [extra bcftools view args]: region, split multi-allelic sites, left-align
  local in=$1 out=$2; shift 2
  bcftools view -R "$E/region.bed" "$@" -Ou "$in" | bcftools norm -m -any -f "$REF" -Ou \
    | bcftools sort -Oz -o "$out" 2>/dev/null
  bcftools index -t -f "$out"
}
for s in HG002 HG003 HG004; do
  [ -s "$E/truth.$s.vcf.gz" ] || subset "$TRUTH/${s}_GRCh38_1_22_v4.2.1_benchmark.vcf.gz" "$E/truth.$s.vcf.gz"
done

run() {   # name trio_vcf proband_vcf
  echo "== $1"
  subset "$2" "$E/$1.trio.vcf.gz"
  subset "$3" "$E/$1.proband.vcf.gz" -f PASS,.
  conda activate wesapp
  python "$HERE/evaluate_trio.py" "$1" "$E/$1.trio.vcf.gz" "$E/$1.proband.vcf.gz" \
    "$E/truth.HG002.vcf.gz" "$E/truth.HG003.vcf.gz" "$E/truth.HG004.vcf.gz" HG002 HG003 HG004 "$E/$1.json"
  conda activate ngs
}
run gatk "$T/giab_trio.vcf.gz" "$RUN_DIR/HG002/vcf/HG002.filtered.vcf.gz"
if [ -s "$T/dv/dv_trio.vcf.gz.tbi" ]; then
  run deepvariant "$T/dv/dv_trio.vcf.gz" "$T/dv/HG002.vcf.gz"
fi
