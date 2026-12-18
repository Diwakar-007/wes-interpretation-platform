#!/usr/bin/env bash
# Score the SpliceAI candidates of a VEP-annotated VCF.
#   bash scripts/run_spliceai.sh sample.vep.vcf.gz out_dir
# Env: SPLICEAI_WORKERS (default 3) parallel processes x SPLICEAI_THREADS (default 2) TensorFlow threads each.
# Writes out_dir/spliceai.select.vcf (candidates, see `wesinterp spliceai-select`) and out_dir/spliceai.vcf.gz.
# Needs the `spliceai` conda env (scripts/setup/10_spliceai.sh). Scoring runs in chunks of 500 records, each
# written atomically, so an interrupted run resumes where it stopped; an existing final result is kept.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
VEP_VCF=$(realpath "$1")
OUT=$2
WORKERS=${SPLICEAI_WORKERS:-3}
THREADS=${SPLICEAI_THREADS:-2}
CHUNK=${SPLICEAI_CHUNK:-500}
REF=${WES_FASTA:-$HOME/ngs-data/refs/GRCh38/Homo_sapiens_assembly38.fasta}
CONDA=${WES_CONDA:-$HOME/miniforge3}
mkdir -p "$OUT/spliceai_chunks"
OUT=$(realpath "$OUT")
[ -s "$OUT/spliceai.vcf.gz" ] && { echo "SpliceAI: using existing $OUT/spliceai.vcf.gz"; exit 0; }

[ -s "$OUT/spliceai.select.vcf" ] || \
  "$CONDA/envs/wesapp/bin/wesinterp" spliceai-select --vcf "$VEP_VCF" --out "$OUT/spliceai.select.vcf"
N=$(grep -vc '^#' "$OUT/spliceai.select.vcf" || true)
echo "SpliceAI: $N candidates, $WORKERS workers x $THREADS threads, chunks of $CHUNK ($(date))"
if [ "$N" -eq 0 ]; then     # nothing to score: an empty result keeps the downstream steps simple
  "$CONDA/envs/vep/bin/bgzip" -c "$OUT/spliceai.select.vcf" > "$OUT/spliceai.vcf.gz"
  exit 0
fi

# split into chunks with the header repeated (only once: chunk files are reused on resume)
C=$OUT/spliceai_chunks
if ! ls "$C"/chunk_*.vcf >/dev/null 2>&1; then
  grep '^#' "$OUT/spliceai.select.vcf" > "$C/header"
  grep -v '^#' "$OUT/spliceai.select.vcf" | split -l "$CHUNK" -d -a 4 - "$C/body_" || true
  for b in "$C"/body_*; do [ -e "$b" ] || continue; cat "$C/header" "$b" > "$C/chunk_${b##*_}.vcf"; rm "$b"; done
fi

score_chunk() {
  local in=$1 out=${1%.vcf}.scored.vcf
  [ -s "$out" ] && return 0
  TF_NUM_INTRAOP_THREADS=$THREADS TF_NUM_INTEROP_THREADS=1 OMP_NUM_THREADS=$THREADS TF_CPP_MIN_LOG_LEVEL=3 \
    "$CONDA/envs/spliceai/bin/python" "$HERE/spliceai_batch.py" -I "$in" -O "$out.tmp" -R "$REF" -D 50 \
    > "${in%.vcf}.log" 2>&1
  mv "$out.tmp" "$out"
  echo "  $(date +%H:%M:%S) done $(basename "$in")"
}
export -f score_chunk
export HERE THREADS REF CONDA
ls "$C"/chunk_*.vcf | grep -v scored | xargs -P "$WORKERS" -I{} bash -c 'score_chunk {}'

# merge in chunk order (already position-sorted), keep the scorer's header
first=$(ls "$C"/chunk_*.scored.vcf | head -1)
{ grep '^#' "$first"; for f in "$C"/chunk_*.scored.vcf; do grep -v '^#' "$f"; done; } \
  | "$CONDA/envs/vep/bin/bgzip" -c > "$OUT/spliceai.vcf.gz.tmp"
mv "$OUT/spliceai.vcf.gz.tmp" "$OUT/spliceai.vcf.gz"
echo "SpliceAI: $(zcat "$OUT/spliceai.vcf.gz" | grep -c 'SpliceAI=') of $N records scored -> $OUT/spliceai.vcf.gz ($(date))"
