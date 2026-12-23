#!/usr/bin/env bash
# Runs the benches and appends the least time of each to bench-history.csv, in ns, under a line with the date, the commit and a label.
#
#   bash scripts/bench-history.sh [label]
set -euo pipefail
cd "$(dirname "$0")/.."
REV=$(git rev-parse --short HEAD)
git diff --quiet HEAD || REV=$REV-dirty
OUT=$(cyrius bench)
{
    echo "# $(date -u +%Y-%m-%dT%H:%M:%SZ) $REV ${1:-}"
    awk '$2 ~ /avg/ || / avg \(min=/ {
        name = $1; sub(/:$/, "", name)
        match($0, /min=[0-9.]+(ns|us|ms|s)/); t = substr($0, RSTART + 4, RLENGTH - 4)
        n = t + 0; u = t; gsub(/[0-9.]/, "", u)
        print name "," n * (u == "s" ? 1e9 : u == "ms" ? 1e6 : u == "us" ? 1e3 : 1)
    }' <<< "$OUT"
} | tee -a bench-history.csv
