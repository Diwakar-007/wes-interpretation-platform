#!/usr/bin/env bash
# Exon read counts for HG002 and the panel BAMs (GRCh38, from 01_panel.sh) -> the ExomeDepth reference panel:
#   $CNV_PANEL/panel.tsv (sample, sex, counts file) + one counts TSV per sample.
# The pipeline uses it with --cnv_panel $CNV_PANEL; the test sample is always left out by name.
set -euo pipefail
source "$(dirname "$0")/config.sh"
conda activate cnv
CNV_SCRIPTS="$(cd "$(dirname "$0")/../../cnv" && pwd)"
TARGETS="$HOME/ngs-data/annotation/cnv/mane_cds_exons.bed"
mkdir -p "$CNV_PANEL"

declare -A BAMS=([HG002]="$RUN_DIR/HG002/bam/HG002.recal.bam")
declare -A SEX=([HG002]=Male)
for entry in "${PANEL_SAMPLES[@]}"; do
  read -r s sex path <<< "$entry"
  BAMS[$s]="$PANEL_RUN/$s/bam/$s.recal.bam"; SEX[$s]=$sex
done

pids=()
for s in HG002 HG003 HG004 HG005; do
  out="$CNV_PANEL/$s.counts.tsv"
  [ -s "$out" ] && { echo "[skip] $s counts"; continue; }
  # HG002's counts from the target check (same BAM, same script) are reused
  if [ "$s" = HG002 ] && [ -s "$CNV_DIR/counts/HG002.counts.tsv" ]; then cp "$CNV_DIR/counts/HG002.counts.tsv" "$out"; continue; fi
  [ -f "${BAMS[$s]}" ] || { echo "missing BAM for $s: ${BAMS[$s]}"; exit 1; }
  echo "[counts] $s ($(date +%H:%M))"
  Rscript "$CNV_SCRIPTS/exomedepth_counts.R" --bam "${BAMS[$s]}" --targets "$TARGETS" --out "$out.tmp" \
    && mv "$out.tmp" "$out" &
  pids+=($!)
  [ ${#pids[@]} -ge 2 ] && { wait "${pids[0]}"; pids=("${pids[@]:1}"); }
done
for p in "${pids[@]}"; do wait "$p"; done

printf "sample\tsex\tcounts\n" > "$CNV_PANEL/panel.tsv"
for s in HG002 HG003 HG004 HG005; do
  [ -s "$CNV_PANEL/$s.counts.tsv" ] || { echo "counts missing for $s"; exit 1; }
  printf "%s\t%s\t%s\n" "$s" "${SEX[$s]}" "$s.counts.tsv" >> "$CNV_PANEL/panel.tsv"
done
cat "$CNV_PANEL/panel.tsv"
