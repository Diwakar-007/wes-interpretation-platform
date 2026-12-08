#!/usr/bin/env bash
# Stops any running GIAB benchmark and starts it again in the background (finished steps are skipped).
#   bash ~/ngs-platform/validation/giab/restart.sh
LOG="$HOME/ngs-data/validation/giab/run_all.log"
for p in $(pgrep -f 'validation/giab/run_all.sh'); do kill "$p" 2>/dev/null; done
pkill -x aria2c 2>/dev/null
sleep 3
mkdir -p "$(dirname "$LOG")"
setsid nohup bash "$HOME/ngs-platform/validation/giab/run_all.sh" >> "$LOG" 2>&1 < /dev/null &
echo "Started (log: $LOG)"
