#!/usr/bin/env bash
# Shows the latest GitHub Actions run and its jobs.
cd "$HOME/ngs-platform"
gh run list --limit 1
id=$(gh run list --limit 1 --json databaseId --jq '.[0].databaseId')
gh run view "$id" --json jobs --jq '.jobs[] | "\(.name): \(.status) \(.conclusion)"'
