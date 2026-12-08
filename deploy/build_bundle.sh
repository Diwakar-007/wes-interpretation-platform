#!/usr/bin/env bash
# Build the slim annotation bundle for the hosted demo (Hugging Face Space).
#
# The full local install needs ~32 GB (26 GB of it is the VEP cache). A free Space has
# 50 GB of temporary disk and downloads its data at every start, so we ship a reduced copy:
#   * VEP cache: transcript models for chr1-22/X/Y/MT (unchanged) + known-variant records
#     (gnomAD/1000G frequencies, ClinVar, dbSNP IDs) only inside Ensembl exons +/-PAD bp,
#     and only records that carry a frequency or a clinical significance.
#   * GRCh38 FASTA bgzip-compressed (VEP and bcftools read it directly).
#   * ClinVar, REVEL, AlphaMissense, gnomAD constraint, HPO, ClinGen: copied unchanged.
# Effect: variants farther than PAD bp from any exon get no population frequency; inside
# that window annotation is identical to the full cache. This is stated on the hosted site.
#
# Usage: bash deploy/build_bundle.sh            (re-running skips finished parts)
set -euo pipefail

DATA=${WES_DATA:-$HOME/ngs-data}
SRC=$DATA/annotation
OUT=${BUNDLE_DIR:-$DATA/deploy/bundle}
WORK=$DATA/deploy/src
PAD=${PAD:-100}
THREADS=${THREADS:-2}
GTF_URL=https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.gtf.gz
CACHE_REL=vep_cache/homo_sapiens/116_GRCh38
CHROMS=${CHROMS:-"$(seq 1 22) X Y MT"}   # CHROMS=21 CACHE_ONLY=1 for a quick size trial

# shellcheck disable=SC1091
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate vep                      # tabix, bgzip, aria2c
SAMTOOLS=$HOME/miniforge3/envs/ngs/bin/samtools
BEDTOOLS=$HOME/miniforge3/envs/ngs/bin/bedtools
LOW="nice -n 19 ionice -c3"            # stay out of the way of other jobs
mkdir -p "$OUT/annotation" "$OUT/refs" "$WORK"
log() { echo "[$(date +%H:%M:%S)] $*"; }

# ---------------------------------------------------------------- 1. exon regions
BED=$OUT/regions/ensembl116_exons_pad${PAD}.bed
if [ ! -s "$BED" ]; then
  log "exon regions (+/-${PAD} bp)"
  GTF=$WORK/$(basename "$GTF_URL")
  [ -s "$GTF" ] && [ ! -f "$GTF.aria2" ] || aria2c -q -x4 -s4 --max-tries=0 --retry-wait=10 -d "$WORK" "$GTF_URL"
  mkdir -p "$OUT/regions"
  zcat "$GTF" | awk -F'\t' -v p="$PAD" 'BEGIN{OFS="\t"} $3=="exon"{s=$4-1-p; if(s<0)s=0; print $1,s,$5+p}' \
    | sort -k1,1 -k2,2n -S1G | "$BEDTOOLS" merge -i - > "$BED.tmp"
  mv "$BED.tmp" "$BED"
fi
log "exon regions: $(wc -l < "$BED") intervals, $(awk '{s+=$3-$2} END{printf "%.1f Mb", s/1e6}' "$BED")"

# ---------------------------------------------------------------- 2. slim VEP cache
for c in $CHROMS; do
  src=$SRC/$CACHE_REL/$c dst=$OUT/annotation/$CACHE_REL/$c
  [ -f "$dst/.done" ] && continue
  log "VEP cache chr$c"
  mkdir -p "$dst"
  # transcript models (N-M.gz); regulatory (_reg) files are not used (no --regulatory)
  find "$src" -maxdepth 1 -name '*.gz' ! -name '*_reg.gz' ! -name 'all_vars.gz' -exec cp {} "$dst/" \;
  # known variants inside exons +/- PAD that carry a frequency (cols 16+) or clinical significance (col 9)
  awk -v c="$c" '$1==c' "$BED" > "$dst/regions.bed"
  if [ -s "$dst/regions.bed" ]; then
    $LOW tabix -R "$dst/regions.bed" "$src/all_vars.gz" \
      | awk -F'\t' '{keep=($9!="."); for(i=16;i<=NF && !keep;i++) if($i!=".") keep=1} keep' \
      | sort -t$'\t' -k5,5n -S512M | uniq \
      | bgzip -@"$THREADS" > "$dst/all_vars.gz"
  else
    printf '' | bgzip > "$dst/all_vars.gz"
  fi
  tabix -f -C -s1 -b5 -e5 "$dst/all_vars.gz"     # same layout as the original index (see deploy/csi_info.py)
  rm "$dst/regions.bed"
  touch "$dst/.done"
done
cp "$SRC/$CACHE_REL/info.txt" "$SRC/$CACHE_REL/chr_synonyms.txt" "$OUT/annotation/$CACHE_REL/"
if [ -n "${CACHE_ONLY:-}" ]; then du -sh "$OUT/annotation/$CACHE_REL"/*/ ; exit 0; fi

# ---------------------------------------------------------------- 3. other annotation (unchanged copies)
log "copying ClinVar, REVEL, AlphaMissense, gnomAD constraint, HPO, ClinGen, VEP plugins"
for d in clinvar revel alphamissense gnomad hpo clingen vep_plugins; do
  mkdir -p "$OUT/annotation/$d"
  rsync -a --exclude 'variant_summary.txt.gz' --exclude '*.log' "$SRC/$d/" "$OUT/annotation/$d/"
done

# ---------------------------------------------------------------- 4. reference FASTA (bgzip)
FA=$OUT/refs/GRCh38.fa.gz
if [ ! -s "$FA.gzi" ]; then
  log "compressing GRCh38 FASTA"
  $LOW bgzip -@"$THREADS" -c "$DATA/refs/GRCh38/Homo_sapiens_assembly38.fasta" > "$FA.tmp"
  mv "$FA.tmp" "$FA"
  "$SAMTOOLS" faidx "$FA"
fi

# ---------------------------------------------------------------- 5. manifest
{
  echo "built: $(date -u +%Y-%m-%dT%H:%MZ)"
  echo "vep_cache: Ensembl 116 GRCh38, known variants restricted to Ensembl 116 exons +/-${PAD} bp"
  for f in clinvar/VERSION.txt hpo/VERSION.txt clingen/VERSION.txt; do
    [ -f "$OUT/annotation/$f" ] && echo "$f: $(head -1 "$OUT/annotation/$f")"
  done
} > "$OUT/MANIFEST.txt"
log "bundle ready: $OUT ($(du -sh "$OUT" | cut -f1))"
du -sh "$OUT"/annotation/* "$OUT/refs" | sort -h
