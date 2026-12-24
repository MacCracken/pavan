#!/usr/bin/env bash
# Sets the version: in VERSION, which cyrius.cyml reads, in the bundles, which carry it, and in the tags that the docs
# show.
#
#   bash scripts/version-bump.sh 2.0.1
set -euo pipefail
cd "$(dirname "$0")/.."
[[ ${1:-} =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]] || { echo "usage: bash scripts/version-bump.sh X.Y.Z" >&2; exit 2; }
echo "$1" > VERSION
sed -i '/MacCracken\/pavan.git/{n;s/^tag = ".*"/tag = "'"$1"'"/}' README.md docs/guides/getting-started.md \
    docs/guides/bridges.md
# --all also tries each bundle by itself, and pavan-cfd.cyr and pavan-physics.cyr each stand on two others, so that it
# always ends in an error. The gate says whether the bundles and the tags are right, and what is wrong.
cyrius distlib --all > /dev/null 2>&1 || true
bash scripts/gates.sh version bundles
