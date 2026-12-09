#!/usr/bin/env bash
# Check that the published showcase serves the files the frontend needs.
URL=${1:-https://gainknowledge-exomelens.static.hf.space}
for p in "" app.js api/config.json api/jobs.json api/jobs/5c1a00000001/job.json api/jobs/5c1a00000001/results.json \
         api/jobs/5c1a00000001/report.pdf api/jobs/b60020000001/variants.tsv; do
  echo "$(curl -sL -o /dev/null -w '%{http_code} %{size_download}' "$URL/$p")  /$p"
done
