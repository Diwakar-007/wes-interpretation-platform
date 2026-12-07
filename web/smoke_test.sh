#!/usr/bin/env bash
# End-to-end smoke test against a running server: HPO search, demo job, results, PDF.
set -euo pipefail
URL=${URL:-http://localhost:8000}
for i in $(seq 1 30); do curl -sf "$URL/api/health" >/dev/null && break; sleep 1; done
echo "health: $(curl -s "$URL/api/health")"
echo "hpo search 'seizure': $(curl -s "$URL/api/hpo/search?q=seizure&limit=3")"
echo "frontend: $(curl -s -o /dev/null -w '%{http_code}' "$URL/") $(curl -s "$URL/" | grep -o '<title>[^<]*')"
JOB=$(curl -s -X POST "$URL/api/demo" | python3 -c 'import sys,json; print(json.load(sys.stdin)["id"])')
echo "demo job: $JOB"
for i in $(seq 1 120); do
  S=$(curl -s "$URL/api/jobs/$JOB" | python3 -c 'import sys,json; j=json.load(sys.stdin); print(j["status"], round(j["progress"]*100), j["step"], "|", j["error"])')
  echo "  $S"
  case "$S" in done*|failed*) break ;; esac
  sleep 5
done
curl -s "$URL/api/jobs/$JOB/results" | python3 -c '
import sys, json
d = json.load(sys.stdin)
print("variants shown:", len(d["variants"]), "of", d["total_records"])
for c in d["candidates"]:
    print("  candidate", c["gene"], "score", c["score"], "pheno", c["phenotype_score"], "|", c["inheritance_fit"])'
curl -s -o /tmp/demo_report.pdf -w "report.pdf: %{http_code} %{size_download} bytes\n" "$URL/api/jobs/$JOB/report.pdf"
