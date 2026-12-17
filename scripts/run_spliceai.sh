#!/usr/bin/env bash
# Score the SpliceAI candidates of a VEP-annotated VCF.
#   bash scripts/run_spliceai.sh sample.vep.vcf.gz out_dir [threads]
# Writes out_dir/spliceai.select.vcf (candidates, see wesinterp spliceai-select) and out_dir/spliceai.vcf.gz.
# Needs the `spliceai` conda env (scripts/setup/10_spliceai.sh). Resumable: an existing result is kept.
set -euo pipefail
VEP_VCF=$1
OUT=$2
THREADS=${3:-${SPLICEAI_THREADS:-4}}
REF=${WES_FASTA:-$HOME/ngs-data/refs/GRCh38/Homo_sapiens_assembly38.fasta}
CONDA=${WES_CONDA:-$HOME/miniforge3}
mkdir -p "$OUT"
[ -s "$OUT/spliceai.vcf.gz" ] && { echo "SpliceAI: using existing $OUT/spliceai.vcf.gz"; exit 0; }

"$CONDA/envs/wesapp/bin/wesinterp" spliceai-select --vcf "$VEP_VCF" --out "$OUT/spliceai.select.vcf"
# TensorFlow on CPU: cap its thread pools so it does not take the whole laptop
export TF_NUM_INTRAOP_THREADS=$THREADS TF_NUM_INTEROP_THREADS=1 OMP_NUM_THREADS=$THREADS TF_CPP_MIN_LOG_LEVEL=2
"$CONDA/envs/spliceai/bin/spliceai" -I "$OUT/spliceai.select.vcf" -O "$OUT/spliceai.vcf.tmp" \
  -R "$REF" -A grch38 -D 50
"$CONDA/envs/vep/bin/bgzip" -c "$OUT/spliceai.vcf.tmp" > "$OUT/spliceai.vcf.gz"
rm -f "$OUT/spliceai.vcf.tmp"
echo "SpliceAI: $(grep -vc '^#' "$OUT/spliceai.select.vcf") variants scored -> $OUT/spliceai.vcf.gz"
