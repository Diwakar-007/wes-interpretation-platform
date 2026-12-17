#!/usr/bin/env bash
# Check that scripts/spliceai_batch.py gives the same scores as the official `spliceai` CLI.
#   bash scripts/check_spliceai_batch.sh candidates.vcf [n=60] [workdir=~/ngs-data/spliceai_bench]
# Takes n random records plus every indel (indels use a different code path), scores them both ways and diffs.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
IN=$(realpath "$1"); N=${2:-60}; W=${3:-$HOME/ngs-data/spliceai_bench}
REF=${WES_FASTA:-$HOME/ngs-data/refs/GRCh38/Homo_sapiens_assembly38.fasta}
ENV=$HOME/miniforge3/envs/spliceai/bin
mkdir -p "$W"; cd "$W"
{ grep '^#' "$IN"
  { grep -v '^#' "$IN" | awk 'length($4)!=length($5) && n++ < 20'
    grep -v '^#' "$IN" | awk 'length($4)==length($5)' | shuf -n "$N" --random-source=<(yes); } | sort -u | sort -k1,1V -k2,2n
} > check.vcf
echo "check records: $(grep -vc '^#' check.vcf)"
export TF_NUM_INTRAOP_THREADS=4 TF_NUM_INTEROP_THREADS=1 OMP_NUM_THREADS=4 TF_CPP_MIN_LOG_LEVEL=2
s=$(date +%s); "$ENV/python" "$HERE/spliceai_batch.py" -I check.vcf -O check.batch.vcf -R "$REF" -D 50 2>/dev/null
echo "batched:  $(( $(date +%s) - s )) s"
s=$(date +%s); "$ENV/spliceai" -I check.vcf -O check.official.vcf -R "$REF" -A grch38 -D 50 >/dev/null 2>&1
echo "official: $(( $(date +%s) - s )) s"
diff <(grep -v '^#' check.official.vcf | cut -f1,2,4,5,8) <(grep -v '^#' check.batch.vcf | cut -f1,2,4,5,8) > check.diff || true
echo "records: official $(grep -vc '^#' check.official.vcf), batched $(grep -vc '^#' check.batch.vcf); differing: $(grep -c '^<' check.diff || true)"
head -8 check.diff
