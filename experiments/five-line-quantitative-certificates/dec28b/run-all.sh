#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
carrier="${1:?Supply CFMPConnectedMixedCapObstruction.lean from the protected main repo}"
# Resolve supplied path before use; caller may supply an absolute path.
test "$(git hash-object "$carrier")" = 131f1d035e49f42c714f49a240193784d2c10c29
python3 verify.py
python3 overlap.py
node wss-sync.js
python3 rt-reversible.py
python3 cfmp-corners.py "$carrier"
node mub-bound.js
