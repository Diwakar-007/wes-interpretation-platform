#!/usr/bin/env bash
# Start the web app in hosted (public) mode on a spare port with a throw-away job folder,
# check the endpoints the frontend uses, then stop it. Uses the local annotation data.
set -uo pipefail
PORT=${PORT:-8011}
TMP=$(mktemp -d)
cd "$(dirname "$0")/../web"
WES_PUBLIC=1 WES_WEB_DIR=$TMP WES_ANNOTATION_NOTE="smoke test note" \
  "$HOME/miniforge3/envs/wesapp/bin/uvicorn" app.main:app --port "$PORT" > "$TMP/server.log" 2>&1 &
PID=$!
for _ in $(seq 30); do curl -sf "localhost:$PORT/api/health" >/dev/null && break; sleep 1; done
echo "config:   $(curl -s "localhost:$PORT/api/config")"
echo "index:    $(curl -s -o /dev/null -w '%{http_code}' "localhost:$PORT/")"
echo "fastq:    $(curl -s -F mode=fastq -F sample_id=S1 -F fastq_1=@/dev/null -F fastq_2=@/dev/null "localhost:$PORT/api/jobs")"
echo "jobs:     $(curl -s "localhost:$PORT/api/jobs")"
echo "hpo:      $(curl -s "localhost:$PORT/api/hpo/search?q=sweat%20chloride&limit=2")"
kill "$PID"; wait "$PID" 2>/dev/null
rm -rf "$TMP"
