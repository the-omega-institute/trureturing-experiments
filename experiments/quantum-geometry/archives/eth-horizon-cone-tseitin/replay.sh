#!/bin/sh
set -eu

python_bin=/tmp/burnol-cycle8/venv/bin/python
lean_bin=/Users/auricstudio/.elan/bin/lean
"$lean_bin" --version | grep -q '^Lean (version 4\.35\.0,'
PYTHONDONTWRITEBYTECODE=1 "$python_bin" verify_cycle21_eth_horizon.py > verification.json
"$lean_bin" eth_horizon_cone_tseitin_check.lean > lean-check.txt 2>&1
grep -Fx "'cycle21_eth_horizon_cone_tseitin_check' does not depend on any axioms" lean-check.txt
shasum -a 256 BIBLIOGRAPHY.md FROZEN-SIGNATURES.md RESULTS.md \
    eth_horizon_cone_tseitin_check.lean lean-check.txt replay.sh \
    verification.json verify_cycle21_eth_horizon.py > SHA256SUMS
