#!/usr/bin/env bash
# Exome CNV calling (ExomeDepth), optional: conda env 'cnv' + the coding-exon targets
# (~/ngs-data/annotation/cnv/mane_cds_exons.bed). The pipeline and web app call CNVs only when this env and a
# reference panel of same-kit exomes exist (validation/cnv/01_panel.sh + 02_panel_counts.sh build the GIAB one).
set -euo pipefail
source "$HOME/miniforge3/etc/profile.d/conda.sh"
HERE="$(cd "$(dirname "$0")/../.." && pwd)"
OUT="$HOME/ngs-data/annotation/cnv"
MANE_URL="https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current"
mkdir -p "$OUT"

if conda env list | grep -qE '^cnv\s'; then
  echo "env 'cnv' exists"
else
  mamba env create -y -f "$HERE/envs/cnv.yml"
fi
conda run -n cnv Rscript -e 'suppressPackageStartupMessages(library(ExomeDepth)); cat("ExomeDepth", as.character(packageVersion("ExomeDepth")), "\n")'

if [ ! -s "$OUT/mane_cds_exons.bed" ]; then
  gtf=$(ls "$HOME"/ngs-data/validation/giab/regions/MANE.GRCh38.*.ensembl_genomic.gtf.gz 2>/dev/null | head -1 || true)
  if [ -z "$gtf" ]; then
    name=$(curl -s -m 60 "$MANE_URL/" | grep -oE 'MANE\.GRCh38\.v[0-9.]+\.ensembl_genomic\.gtf\.gz' | head -1)
    [ -n "$name" ] || { echo "Could not find the MANE GTF at $MANE_URL"; exit 1; }
    gtf="$OUT/$name"
    curl -fsSL -o "$gtf" "$MANE_URL/$name"
  fi
  python3 "$HERE/cnv/make_targets.py" "$gtf" "$OUT/mane_cds_exons.bed"
  basename "$gtf" > "$OUT/MANE_VERSION.txt"
fi
echo "targets: $OUT/mane_cds_exons.bed ($(wc -l < "$OUT/mane_cds_exons.bed") coding exons)"
