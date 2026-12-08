#!/usr/bin/env bash
# 1. Builds the target BED: MANE Select coding exons (CDS) +/- 10 bp, chr1-22/X/Y.
#    (The Agilent v5 hg38 capture BED needs an Agilent login, so we evaluate the protein-coding exome.)
# 2. Downsamples the HG002 exome BAM and converts it back to paired FASTQ, so the benchmark
#    exercises the whole FASTQ -> VCF pipeline (the BAM was aligned to hg19; we realign to GRCh38).
# 3. Writes the samplesheet.
set -euo pipefail
source "$(dirname "$0")/config.sh"
conda activate ngs
mkdir -p "$FASTQ"
THREADS=6

# ---------- targets ----------
MANE_GTF="$REGIONS/$(cat "$REGIONS/MANE_VERSION.txt")"
TARGETS="$REGIONS/mane_cds_pad10.bed"
if [ ! -s "$TARGETS" ]; then
  echo "[targets] building $TARGETS"
  zcat "$MANE_GTF" \
    | awk -F'\t' 'BEGIN{OFS="\t"} $3=="CDS" && $1 ~ /^chr([0-9]+|X|Y)$/ {print $1, $4-1, $5}' \
    | sort -k1,1V -k2,2n \
    | bedtools slop -i - -g "$REF.fai" -b 10 \
    | bedtools merge -i - > "$TARGETS"
fi
echo "[targets] $(wc -l < "$TARGETS") intervals, $(awk '{s+=$3-$2} END{printf "%.1f", s/1e6}' "$TARGETS") Mb"

# evaluation region = targets on chr1-22 that GIAB calls high-confidence
EVAL_BED="$REGIONS/eval_cds_x_giab.bed"
if [ ! -s "$EVAL_BED" ]; then
  grep -E '^chr([0-9]+)\b' "$TARGETS" \
    | bedtools intersect -a - -b "$TRUTH/$TRUTH_BED" \
    | sort -k1,1V -k2,2n | bedtools merge -i - > "$EVAL_BED"
fi
echo "[eval] $(awk '{s+=$3-$2} END{printf "%.1f", s/1e6}' "$EVAL_BED") Mb evaluated (CDS +/-10 bp  x  GIAB high-confidence, chr1-22)"

# ---------- FASTQ ----------
R1="$FASTQ/HG002_R1.fastq.gz"; R2="$FASTQ/HG002_R2.fastq.gz"
if [ ! -f "$FASTQ/.done" ]; then
  BAM="$RAW/HG002_exome.bam"
  [ -f "$BAM.bai" ] || samtools index -@ "$THREADS" "$BAM"
  TOTAL=$(samtools idxstats "$BAM" | awk '{s+=$3+$4} END{print s}')
  FRAC=$(awk -v t="$TOTAL" -v want="$TARGET_READ_PAIRS" 'BEGIN{f=2*want/t; if (f>1) f=1; printf "%.4f", f}')
  echo "[fastq] $TOTAL reads in BAM, keeping fraction $FRAC (target $TARGET_READ_PAIRS pairs)"
  samtools view -u -@ 2 -F 0x900 --subsample "$FRAC" --subsample-seed "$SEED" "$BAM" \
    | samtools collate -u -O -@ 2 -T "$FASTQ/collate_tmp" - \
    | samtools fastq -@ 2 -n -c 4 -1 "$R1" -2 "$R2" -0 /dev/null -s /dev/null -
  touch "$FASTQ/.done"
fi
echo "[fastq] R1 $(du -h "$R1" | cut -f1), R2 $(du -h "$R2" | cut -f1)"

# ---------- samplesheet ----------
cat > "$GIAB_DIR/samplesheet.csv" <<EOF
sample,fastq_1,fastq_2,sex,indication,hpo_terms
HG002,$R1,$R2,Male,GIAB HG002 benchmark (no phenotype),
EOF
echo "Prepared. Samplesheet: $GIAB_DIR/samplesheet.csv"
