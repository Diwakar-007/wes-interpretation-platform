#!/usr/bin/env bash
# ACMG engine validation against ClinVar 3-4 star (expert) and a 2-star sample.
#   bash ~/ngs-platform/validation/acmg/run_acmg_validation.sh
# Steps: select truth variants -> VEP (no ClinVar track) -> wesinterp classify -> evaluate.
# Results: ~/ngs-data/validation/acmg/RESULTS.md (also copied to validation/acmg/RESULTS.md in the repo).
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
OUT="$HOME/ngs-data/validation/acmg"
ANN="$HOME/ngs-data/annotation"
REF="$HOME/ngs-data/refs/GRCh38/Homo_sapiens_assembly38.fasta"
FORKS=${FORKS:-3}
mkdir -p "$OUT"
source "$HOME/miniforge3/etc/profile.d/conda.sh"

echo "== $(date) select ClinVar truth variants =="
conda activate wesapp
if [ ! -s "$OUT/truth.vcf.gz" ]; then
  python "$HERE/select_clinvar.py" "$ANN/clinvar/clinvar.chr.vcf.gz" "$OUT" --per-class 3000 --seed 42 | tee "$OUT/selection.txt"
  conda activate vep
  bgzip -f "$OUT/truth.vcf" && tabix -f -p vcf "$OUT/truth.vcf.gz"
fi

echo "== $(date) VEP ($FORKS forks) =="
conda activate vep
if [ ! -s "$OUT/truth.vep.vcf.gz.tbi" ]; then
  vep --input_file "$OUT/truth.vcf.gz" --format vcf \
      --output_file "$OUT/truth.vep.vcf.gz" --vcf --compress_output bgzip \
      --stats_file "$OUT/truth.vep_summary.html" \
      --offline --cache --dir_cache "$ANN/vep_cache" --cache_version 116 \
      --assembly GRCh38 --fasta "$REF" --fork "$FORKS" \
      --hgvs --hgvsg --symbol --biotype --canonical --mane --numbers --protein --ccds \
      --variant_class --domains --check_existing --af_gnomade --af_gnomadg --max_af \
      --flag_pick_allele_gene \
      --pick_order mane_select,canonical,appris,tsl,biotype,ccds,rank,length \
      --dir_plugins "$ANN/vep_plugins" \
      --plugin AlphaMissense,file="$ANN/alphamissense/AlphaMissense_hg38.tsv.gz" \
      --plugin REVEL,file="$ANN/revel/revel_grch38_chr.tsv.gz"
  tabix -f -p vcf "$OUT/truth.vep.vcf.gz"
fi

SPLICE_ARGS=()
if [ -z "${NO_SPLICEAI:-}" ] && [ -x "$HOME/miniforge3/envs/spliceai/bin/python" ]; then
  echo "== $(date) SpliceAI (local CPU; hours on first run, resumable) =="
  bash "$HERE/../../scripts/run_spliceai.sh" "$OUT/truth.vep.vcf.gz" "$OUT/spliceai"
  SPLICE_ARGS=(--spliceai "$OUT/spliceai/spliceai.vcf.gz")
fi

echo "== $(date) classify =="
conda activate wesapp
wesinterp classify --vcf "$OUT/truth.vep.vcf.gz" \
  --loeuf "$ANN/gnomad/gnomad.v4.1.constraint_metrics.tsv" \
  --clinvar-index "$ANN/clinvar/clinvar_protein_index.tsv.gz" \
  --hpo-dir "$ANN/hpo" "${SPLICE_ARGS[@]}" --fasta "$REF" \
  --out "$OUT/predictions.acmg.tsv"

echo "== $(date) evaluate =="
python "$HERE/evaluate.py" "$OUT/truth.tsv" "$OUT/predictions.acmg.tsv" "$OUT"
cp "$OUT/RESULTS.md" "$HERE/RESULTS.md"
echo "== $(date) done =="
