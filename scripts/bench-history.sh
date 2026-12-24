#!/usr/bin/env bash
# Runs the benches five times and appends the least time of each to bench-history.csv, `name,ns`, under a line with the
# date, the commit, a label, and how busy the machine was: the load average before the runs, and its cores. A busy
# machine makes every time longer, so compare only blocks that were recorded on a quiet one.
#
#   bash scripts/bench-history.sh [label]
set -euo pipefail
cd "$(dirname "$0")/.."
RUNS=5
REV=$(git rev-parse --short HEAD)
git diff --quiet HEAD || REV=$REV-dirty
LOAD="load $(cut -d' ' -f1 /proc/loadavg) on $(nproc) cores"
OUT=
for ((run = 0; run < RUNS; run++)); do OUT+=$(cyrius bench)$'\n'; done
LEAST=$(awk '/ avg \(min=/ {
    name = $1; sub(/:$/, "", name)
    match($0, /min=[0-9.]+(ns|us|ms|s)/); t = substr($0, RSTART + 4, RLENGTH - 4)
    n = t + 0; u = t; gsub(/[0-9.]/, "", u)
    ns = n * (u == "s" ? 1e9 : u == "ms" ? 1e6 : u == "us" ? 1e3 : 1)
    if (!(name in least)) order[++names] = name
    if (!(name in least) || ns < least[name]) least[name] = ns
}
END { for (i = 1; i <= names; i++) printf "%s,%.0f\n", order[i], least[order[i]] }' <<< "$OUT")
[ -n "$LEAST" ] || { echo "cyrius bench printed no times" >&2; exit 1; }
{
    echo "# $(date -u +%Y-%m-%dT%H:%M:%SZ) $REV ${1:+$1 }(least of $RUNS runs, $LOAD)"
    echo "$LEAST"
} | tee -a bench-history.csv
