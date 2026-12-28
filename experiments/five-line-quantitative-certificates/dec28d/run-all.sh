#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for p in dag.js wss.js rt.js cfmp.js; do node "$p"; done
python3 -B mub.py
