#!/usr/bin/env bash
# End-to-end check of the hosted configuration before uploading: run the demo case in public mode
# using ONLY the slim bundle (bgzipped FASTA, reduced VEP cache), then print the classifications.
set -uo pipefail
BUNDLE=${BUNDLE_DIR:-$HOME/ngs-data/deploy/bundle}
PORT=${PORT:-8012}
HERE=$(cd "$(dirname "$0")" && pwd)
TMP=$(mktemp -d)
cd "$HERE/../web"
if [ -z "${FULL:-}" ]; then          # FULL=1: same test with the full local annotation, for comparison
  export WES_ANNOTATION=$BUNDLE/annotation WES_FASTA=$BUNDLE/refs/GRCh38.fa.gz
fi
WES_PUBLIC=1 WES_WEB_DIR=$TMP WES_VEP_FORKS=2 \
  "$HOME/miniforge3/envs/wesapp/bin/uvicorn" app.main:app --port "$PORT" > "$TMP/server.log" 2>&1 &
PID=$!
trap 'kill $PID 2>/dev/null; rm -rf "$TMP"' EXIT
for _ in $(seq 30); do curl -sf "localhost:$PORT/api/health" >/dev/null && break; sleep 1; done
ID=$(curl -s -X POST "localhost:$PORT/api/demo" | sed -E 's/.*"id":"([0-9a-f]+)".*/\1/')
echo "demo job $ID"
for _ in $(seq 120); do
  S=$(curl -s "localhost:$PORT/api/jobs/$ID" | sed -E 's/.*"status":"([a-z]+)".*/\1/')
  [ "$S" = done ] || [ "$S" = failed ] && break; sleep 5
done
echo "status: $S"
if [ "$S" != done ]; then curl -s "localhost:$PORT/api/jobs/$ID" | head -c 3000; exit 1; fi
curl -s "localhost:$PORT/api/jobs/$ID/results" | "$HOME/miniforge3/envs/wesapp/bin/python" "$HERE/show_results.py"
echo "report.pdf: $(curl -s -o /dev/null -w '%{http_code} %{size_download} bytes' "localhost:$PORT/api/jobs/$ID/report.pdf")"
