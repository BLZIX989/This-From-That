#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python computational/comparative-physics/register.py --out "$tmp"
for f in source-manifest.csv equation-register.csv bridge-crosswalk.csv; do
  cmp "$tmp/$f" "docs/comparative-physics/$f"
done
python computational/comparative-physics/certificate.py --out "$tmp/reference-results.json"
cmp "$tmp/reference-results.json" computational/comparative-physics/reference-results.json
echo 'PASS comparative source, equation, bridge and numerical reproduction'
