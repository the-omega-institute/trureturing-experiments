#!/usr/bin/env bash
set -euo pipefail
S="$(cd "$(dirname "$0")" && pwd)"
W="$(mktemp -d "${TMPDIR:-/tmp}/mub5-degree12-filtered.XXXXXX")"
cp "$S"/*.py "$W";cd "$W"
for d in 3 4 5 6; do python wordquot_filtered.py "$d"; done
python verify_filtration.py
python check_filtered_null_closure.py
