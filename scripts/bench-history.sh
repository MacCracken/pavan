#!/bin/bash
# Run the criterion suite and append the results to bench-history.csv.
#
# Usage: ./scripts/bench-history.sh [label]
#
# Each run is preceded by a `# <date> <git rev> <label>` header line so runs
# can be told apart and compared (e.g. baseline vs post-review).
set -euo pipefail

LABEL="${1:-}"
REV="$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
if ! git diff --quiet HEAD 2>/dev/null; then
    REV="${REV}-dirty"
fi

echo "# $(date -u +%Y-%m-%dT%H:%M:%SZ) ${REV} ${LABEL}" >> bench-history.csv
cargo bench --bench benchmarks -- --output-format bencher 2>/dev/null \
    | grep --line-buffered -E '^test .* bench:' \
    | tee -a bench-history.csv
