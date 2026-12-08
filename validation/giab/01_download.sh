#!/usr/bin/env bash
# Downloads the HG002 exome BAM (10.3 GB), GIAB v4.2.1 truth set, MANE GTF and the hap.py Docker image.
# Safe to re-run: finished files are skipped, partial downloads resume.
set -euo pipefail
source "$(dirname "$0")/config.sh"
conda activate vep     # has aria2c
mkdir -p "$RAW" "$TRUTH" "$REGIONS"

fetch() {   # fetch <url> <output path>
  local url=$1 out=$2
  if [ -f "$out.done" ]; then echo "[skip] $(basename "$out")"; return; fi
  echo "[download] $(basename "$out")"
  # NCBI answers 503 when too many connections are open: use 6 and keep retrying instead of dropping them
  aria2c -x6 -s6 -c --file-allocation=none --summary-interval=60 \
         --max-tries=0 --retry-wait=20 --lowest-speed-limit=50K \
         -d "$(dirname "$out")" -o "$(basename "$out")" "$url"
  touch "$out.done"
}

fetch "$TRUTH_URL/$TRUTH_VCF"      "$TRUTH/$TRUTH_VCF"
fetch "$TRUTH_URL/$TRUTH_VCF.tbi"  "$TRUTH/$TRUTH_VCF.tbi"
fetch "$TRUTH_URL/$TRUTH_BED"      "$TRUTH/$TRUTH_BED"

MANE_GTF=$(curl -s -m 60 "$MANE_DIR_URL/" | grep -oE 'MANE\.GRCh38\.v[0-9.]+\.ensembl_genomic\.gtf\.gz' | head -1)
[ -n "$MANE_GTF" ] || { echo "Could not find MANE GTF at $MANE_DIR_URL"; exit 1; }
fetch "$MANE_DIR_URL/$MANE_GTF" "$REGIONS/$MANE_GTF"
echo "$MANE_GTF" > "$REGIONS/MANE_VERSION.txt"

fetch "$EXOME_BAM_URL"     "$RAW/HG002_exome.bam"
fetch "$EXOME_BAM_URL.bai" "$RAW/HG002_exome.bam.bai" || true   # index is optional

if ! docker image inspect "$HAPPY_IMAGE" >/dev/null 2>&1; then
  echo "[docker] pulling $HAPPY_IMAGE"
  docker pull "$HAPPY_IMAGE"
fi
echo "Downloads complete."
