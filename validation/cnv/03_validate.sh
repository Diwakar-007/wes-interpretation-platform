#!/usr/bin/env bash
# CNV validation on the GIAB panel (after 01_panel.sh and 02_panel_counts.sh):
#   1. leave-one-out calls for HG002, HG003, HG004, HG005 (each against the other three)
#   2. simulated deletions/duplications of 1-5 exons planted in HG002's counts, called the same way
#   3. classification of HG002's calls (wesinterp) and the summary in $CNV_DIR/RESULTS.md (evaluate.py)
set -euo pipefail
source "$(dirname "$0")/config.sh"
HERE="$(cd "$(dirname "$0")" && pwd)"
CNV_SCRIPTS="$(cd "$HERE/../../cnv" && pwd)"
CALLS="$CNV_DIR/calls"; SIM="$CNV_DIR/sim"
mkdir -p "$CALLS" "$SIM/calls"
conda activate cnv

call() {   # test_counts sample sex out_prefix
  [ -s "$4.cnv_qc.tsv" ] && { echo "[skip] $(basename "$4")"; return; }
  Rscript "$CNV_SCRIPTS/exomedepth_call.R" --test "$1" --sample "$2" --sex "$3" --panel "$CNV_PANEL" \
    --out "$4.cnv.tsv.tmp" --qc "$4.cnv_qc.tsv.tmp" > "$4.log" 2>&1
  mv "$4.cnv.tsv.tmp" "$4.cnv.tsv"; mv "$4.cnv_qc.tsv.tmp" "$4.cnv_qc.tsv"
  echo "[called] $(basename "$4"): $(tail -1 "$4.log")"
}

echo "== leave-one-out calls ($(date +%H:%M))"
while IFS=$'\t' read -r s sex f; do
  [ "$s" = sample ] && continue
  call "$CNV_PANEL/$f" "$s" "$sex" "$CALLS/$s" &
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 5; done
done < "$CNV_PANEL/panel.tsv"
wait

echo "== simulation ($(date +%H:%M))"
[ -s "$SIM/truth.tsv" ] || Rscript "$HERE/simulate.R" "$CNV_PANEL/HG002.counts.tsv" "$CALLS/HG002.cnv.tsv" "$SIM" 100
for f in "$SIM"/*.counts.tsv; do
  scen=$(basename "$f" .counts.tsv)
  call "$f" HG002 "" "$SIM/calls/$scen" &          # autosomes only (no sex: chrX skipped)
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 5; done
done
wait

echo "== classification of HG002's calls ($(date +%H:%M))"
conda activate wesapp
A="$HOME/ngs-data/annotation"
wesinterp classify --vcf "$RUN_DIR/HG002/vcf/HG002.vep.vcf.gz" --loeuf "$A/gnomad/gnomad.v4.1.constraint_metrics.tsv" \
  --clinvar-index "$A/clinvar/clinvar_protein_index.tsv.gz" --hpo-dir "$A/hpo" \
  --cnv "$CALLS/HG002.cnv.tsv" --cnv-qc "$CALLS/HG002.cnv_qc.tsv" --cnv-targets "$A/cnv/mane_cds_exons.bed" \
  --sex Male --cnv-out "$CALLS/HG002.cnv_classified.tsv" --out "$CALLS/HG002.acmg.tsv" 2>&1 | grep -i cnv || true

python "$HERE/evaluate.py" "$CNV_DIR" "$CNV_PANEL" > "$CNV_DIR/RESULTS.md"
cp "$CNV_DIR/RESULTS.md" "$HERE/RESULTS.md"
cat "$HERE/RESULTS.md"
