#!/usr/bin/env bash
# Builds the CNV reference panel: downloads HG003/HG004/HG005 exome BAMs (b37), downsamples each to the same read
# count as HG002 with the same seed, converts back to FASTQ, and runs them through the pipeline (GRCh38 BAMs + VCFs).
# Resumable: finished downloads, FASTQs and pipeline tasks are skipped.  ~28 GB download, ~6 h on a 16 GB laptop.
set -euo pipefail
source "$(dirname "$0")/config.sh"
mkdir -p "$PANEL_RAW" "$PANEL_FASTQ" "$PANEL_RUN"

conda activate vep    # aria2c
for entry in "${PANEL_SAMPLES[@]}"; do
  read -r s sex path <<< "$entry"
  out="$PANEL_RAW/${s}_exome.bam"
  [ -f "$out.done" ] && { echo "[skip] $s download"; continue; }
  echo "[download] $s ($(date +%H:%M))"
  # NCBI throttles bursts: aria2 aborts slow connections without retrying, so retry the whole call (it resumes)
  for attempt in $(seq 1 30); do
    if aria2c -x4 -s4 -c --file-allocation=none --summary-interval=300 --max-tries=0 --retry-wait=30 \
              -d "$PANEL_RAW" -o "${s}_exome.bam" "$OSLO/$path"; then
      touch "$out.done"; break
    fi
    echo "[download] $s attempt $attempt failed, retrying in 60 s"; sleep 60
  done
  [ -f "$out.done" ] || { echo "[download] $s failed after 30 attempts"; exit 1; }
done

conda activate ngs
SHEET="$CNV_DIR/samplesheet_panel.csv"
echo "sample,fastq_1,fastq_2,sex,indication,hpo_terms" > "$SHEET"
for entry in "${PANEL_SAMPLES[@]}"; do
  read -r s sex path <<< "$entry"
  bam="$PANEL_RAW/${s}_exome.bam"; r1="$PANEL_FASTQ/${s}_R1.fastq.gz"; r2="$PANEL_FASTQ/${s}_R2.fastq.gz"
  if [ ! -f "$PANEL_FASTQ/$s.done" ]; then
    [ -f "$bam.bai" ] || samtools index -@ 4 "$bam"
    total=$(samtools idxstats "$bam" | awk '{s+=$3+$4} END{print s}')
    frac=$(awk -v t="$total" -v want="$TARGET_READ_PAIRS" 'BEGIN{f=2*want/t; if (f>1) f=1; printf "%.4f", f}')
    echo "[fastq] $s: $total reads, keeping fraction $frac ($(date +%H:%M))"
    samtools view -u -@ 2 -F 0x900 --subsample "$frac" --subsample-seed "$SEED" "$bam" \
      | samtools collate -u -O -@ 2 -T "$PANEL_FASTQ/${s}_collate" - \
      | samtools fastq -@ 2 -n -c 4 -1 "$r1" -2 "$r2" -0 /dev/null -s /dev/null -
    touch "$PANEL_FASTQ/$s.done"
  fi
  echo "$s,$r1,$r2,$sex,GIAB CNV reference panel,"  >> "$SHEET"
done

# FASTQ -> analysis-ready BAM + VCF, same pipeline and targets as HG002. No VEP/ACMG: the panel only needs BAMs
# (and the parents' VCFs are kept for a future trio mode).
# Launched from the panel's own folder: -resume picks the last session of the launch folder, and the HG002
# benchmark resumes from pipeline/.
export PATH="$HOME/.local/bin:$PATH"
MAIN="$(cd "$(dirname "$0")/../../pipeline" && pwd)/main.nf"
cd "$PANEL_RUN"
nextflow run "$MAIN" -profile grch38,conda -ansi-log false -resume -c "$(dirname "$MAIN")/../validation/cnv/panel.config" \
  --input "$SHEET" --intervals "$REGIONS/mane_cds_pad10.bed" --scatter_count 8 \
  --vep_cache false --outdir "$PANEL_RUN"
echo "[panel] done ($(date +%H:%M)): $(ls "$PANEL_RUN"/*/bam/*.bam 2>/dev/null | wc -l) BAMs in $PANEL_RUN"
