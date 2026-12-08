#!/usr/bin/env bash
# Shows where the GIAB benchmark is:  bash ~/ngs-platform/validation/giab/status.sh
source "$(dirname "$0")/config.sh"
LOG="$GIAB_DIR/run_all.log"
echo "Stage: $(grep -E '^=== ' "$LOG" | tail -1)"
if pgrep -f run_all.sh >/dev/null; then echo "Running: yes"; else echo "Running: NO (finished or stopped)"; fi
BAM="$RAW/HG002_exome.bam"
if [ -f "$BAM" ] && [ ! -f "$BAM.done" ]; then
  a=$(du -k "$BAM" | cut -f1); sleep 20; b=$(du -k "$BAM" | cut -f1)
  awk -v a="$a" -v b="$b" 'BEGIN{left=10097164-b; sp=(b-a)/20; printf "BAM download: %.2f of 10.3 GB, %.1f MB/s", b/1048576, sp/1024; if (sp>0) printf ", ~%d min left", left/sp/60; print ""}'
fi
grep -E 'Submitted process|ERROR|error' "$LOG" | tail -3
tail -c 400 "$LOG" | tr '\r' '\n' | tail -2
if [ -f "$BENCH/RESULTS.txt" ]; then cat "$BENCH/RESULTS.txt"; fi
exit 0
