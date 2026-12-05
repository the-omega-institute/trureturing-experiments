#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ -z "${PYTHON:-}" ]; then
    PYTHON=/tmp/burnol-cycle8/venv/bin/python
    if [ ! -x "$PYTHON" ]; then
        PYTHON=python3
    fi
fi
set -- "${1:-"$here/results"}"
mkdir -p "$1"
export PYTHONHASHSEED=0
unset PYTHONOPTIMIZE
for bits in 256 320; do
    for suite in suite1_asymmetry_shells suite2_davenport_heilbronn suite3_mertens_residues; do
        "$PYTHON" -B "$here/$suite.py" "$bits" "$1"
    done
done
"$PYTHON" -B "$here/compare.py" "$1"
