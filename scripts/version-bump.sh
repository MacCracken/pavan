#!/usr/bin/env bash
# Sets the version: in VERSION, which cyrius.cyml reads, in the bundles, which carry it, and in the tags that the docs show.
#
#   bash scripts/version-bump.sh 2.0.1
set -euo pipefail
cd "$(dirname "$0")/.."
[[ ${1:-} =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]] || { echo "usage: bash scripts/version-bump.sh X.Y.Z" >&2; exit 2; }
echo "$1" > VERSION
sed -i '/MacCracken\/pavan.git/{n;s/^tag = ".*"/tag = "'"$1"'"/}' README.md docs/guides/getting-started.md
# --all also tries each bundle by itself, and pavan-cfd.cyr stands on two others: --check says whether both are right.
cyrius distlib --all > /dev/null 2>&1 || true
cyrius distlib --check 2> /dev/null | grep 'current:'
