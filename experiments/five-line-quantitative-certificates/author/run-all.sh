#!/bin/sh
set -eu
cd "$(dirname "$0")"
for f in *.js; do
  printf '\n=== %s ===\n' "$f"
  node "$f"
done
for f in *.py; do
  printf '\n=== %s ===\n' "$f"
  python3 "$f"
done
