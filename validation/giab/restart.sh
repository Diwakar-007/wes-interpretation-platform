#!/usr/bin/env bash
# Stops any running GIAB benchmark (scripts AND their samtools / aria2 / nextflow children) and starts it again
# in the background. Finished steps are skipped; Nextflow resumes from its cache.
#   bash ~/ngs-platform/validation/giab/restart.sh
LOG="$HOME/ngs-data/validation/giab/run_all.log"
FASTQ="$HOME/ngs-data/validation/giab/fastq"

stop_all() {
  for p in $(pgrep -f 'validation/giab/(run_all|0[1-4]_)|ngs-data/validation/giab|aria2c'); do
    [ "$p" != "$$" ] && [ "$p" != "$PPID" ] && kill "$p" 2>/dev/null
  done
}
stop_all; sleep 3; stop_all; sleep 2

# a FASTQ conversion that was interrupted leaves partial files: remove them so it restarts cleanly
if [ ! -f "$FASTQ/.done" ]; then
  rm -f "$FASTQ"/HG002_R*.fastq.gz "$FASTQ"/collate_tmp*
fi

mkdir -p "$(dirname "$LOG")"
setsid nohup bash "$HOME/ngs-platform/validation/giab/run_all.sh" >> "$LOG" 2>&1 < /dev/null &
sleep 5
echo "Started (log: $LOG)"
