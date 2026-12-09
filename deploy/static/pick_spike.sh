#!/usr/bin/env bash
# List well-reviewed pathogenic nonsense variants in a gene from the local ClinVar VCF (candidates for the spiked demo).
# Usage: bash deploy/static/pick_spike.sh SCN1A [max rows] [minimum position]
GENE=${1:-SCN1A}
"$HOME/miniforge3/envs/vep/bin/bcftools" view -H "$HOME/ngs-data/annotation/clinvar/clinvar.chr.vcf.gz" \
  -i "INFO/GENEINFO~\"^${GENE}:\" && INFO/CLNSIG=\"Pathogenic\" && INFO/MC~\"nonsense\" && (INFO/CLNREVSTAT~\"multiple_submitters\" || INFO/CLNREVSTAT~\"expert\")" \
  | awk -F'\t' '{match($8,/CLNHGVS=[^;]+/); h=substr($8,RSTART+8,RLENGTH-8); match($8,/CLNREVSTAT=[^;]+/); r=substr($8,RSTART+11,RLENGTH-11); print $1,$2,$3,$4,$5,r,h}' \
  | awk -v m="${3:-0}" '$2 > m' | head -"${2:-15}"
