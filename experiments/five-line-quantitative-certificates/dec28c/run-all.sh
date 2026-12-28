#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
node dag-tree-chord.js
node wss-graph.js
node wss-independent.js
node mub-third-gap.js
