#!/usr/bin/env bash
# Runs the full pipeline (FASTQ -> VCF -> VEP -> ACMG -> report) on HG002. Resumable with -resume.
set -euo pipefail
source "$(dirname "$0")/config.sh"
conda activate ngs
export PATH="$HOME/.local/bin:$PATH"
cd "$(dirname "$0")/../../pipeline"
nextflow run main.nf -profile grch38,conda -ansi-log false -resume \
  --input "$GIAB_DIR/samplesheet.csv" \
  --intervals "$REGIONS/mane_cds_pad10.bed" \
  --scatter_count 8 \
  --outdir "$RUN_DIR" \
  "$@"
