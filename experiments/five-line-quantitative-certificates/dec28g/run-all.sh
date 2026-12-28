#!/bin/sh
set -eu
cd "$(dirname "$0")"
for name in cfmp-independent cfmp mub-diagonal mub negative-cycle rt-independent rt; do
  python3 "$name.py"
done
for name in anchor bipartite multitheta wss; do
  node "$name.js"
done
