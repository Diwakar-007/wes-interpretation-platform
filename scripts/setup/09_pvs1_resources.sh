#!/usr/bin/env bash
# PVS1 resources: ClinGen dosage (haploinsufficiency) curations + ClinVar truncating-variant index.
# ClinVar's own variant_summary.txt.gz comes from 06_setup_interpretation.sh.
set -euo pipefail
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate wesapp
ANN="$HOME/ngs-data/annotation"
mkdir -p "$ANN/clingen"

echo "[clingen] downloading gene dosage curations"
curl -fsS -m 120 -o "$ANN/clingen/ClinGen_gene_curation_list_GRCh38.tsv.tmp" \
  https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv
mv "$ANN/clingen/ClinGen_gene_curation_list_GRCh38.tsv.tmp" "$ANN/clingen/ClinGen_gene_curation_list_GRCh38.tsv"
echo "ClinGen_dosage=$(sed -n 2p "$ANN/clingen/ClinGen_gene_curation_list_GRCh38.tsv" | tr -d '#')" > "$ANN/clingen/VERSION.txt"

echo "[clinvar] rebuilding protein (PS1/PM5) and truncating (PVS1) indexes"
wesinterp build-clinvar-index \
  --variant-summary "$ANN/clinvar/variant_summary.txt.gz" \
  --out "$ANN/clinvar/clinvar_protein_index.tsv.gz"
ls -la "$ANN/clinvar/"*index* "$ANN/clingen/"
