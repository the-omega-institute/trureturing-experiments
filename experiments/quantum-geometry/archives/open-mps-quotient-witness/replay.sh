#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
export PYTHONHASHSEED=0
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"

python_bin=${CYCLE23_PYTHON:-/tmp/burnol-cycle8/venv/bin/python}
lean_bin=${CYCLE23_LEAN:-"$HOME/.elan/bin/lean"}
if [[ $("$lean_bin" --version) != 'Lean (version 4.35.0,'* ]]; then
  echo 'Lean 4.35.0 is required.' >&2
  exit 1
fi
if rg -q '^\s*(public |private )?import\b' open_mps_quotient_witness_check.lean; then
  echo 'An explicit Lean import was found.' >&2
  exit 1
fi
"$python_bin" -B verify_cycle23_open_mps.py > PYTHON-VERIFICATION.log
"$lean_bin" open_mps_quotient_witness_check.lean > LEAN-VERIFICATION.log
expected="'cycle23_open_mps_quotient_witness_check' does not depend on any axioms"
[[ $(<LEAN-VERIFICATION.log) == "$expected" ]]

manifest=(BIBLIOGRAPHY.md FROZEN-SIGNATURES.md LEAN-VERIFICATION.log
          PYTHON-VERIFICATION.log RESULTS.md open_mps_quotient_witness_check.lean
          replay.sh verify_cycle23_open_mps.py)
shasum -a 256 "${manifest[@]}" > SHA256SUMS
shasum -a 256 -c SHA256SUMS
