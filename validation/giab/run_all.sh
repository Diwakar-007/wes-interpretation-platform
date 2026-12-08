#!/usr/bin/env bash
# Runs the whole GIAB benchmark unattended. Start it with:
#   nohup bash ~/ngs-platform/validation/giab/run_all.sh > ~/ngs-data/validation/giab/run_all.log 2>&1 &
# Check progress:   tail -f ~/ngs-data/validation/giab/run_all.log
# Every step can be re-run safely; finished work is skipped.
set -euo pipefail
D="$(cd "$(dirname "$0")" && pwd)"
echo "=== $(date) download ===";  bash "$D/01_download.sh"
echo "=== $(date) prepare ===";   bash "$D/02_prepare.sh"
echo "=== $(date) pipeline ===";  bash "$D/03_run_pipeline.sh"
echo "=== $(date) benchmark ==="; bash "$D/04_benchmark.sh"
echo "=== $(date) ALL DONE ==="
