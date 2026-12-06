#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"

cycle19_python=/tmp/burnol-cycle8/venv/bin/python
cycle19_lean=/Users/auricstudio/.elan/bin/lean
export PYTHONDONTWRITEBYTECODE=1
export PYTHONNOUSERSITE=1
export LC_ALL=C

"$cycle19_python" -B - <<'PY'
import platform
import flint
import sympy
import mpmath

flint.ctx.threads = 1
assert platform.python_implementation() == "CPython"
assert platform.python_version() == "3.12.13"
assert (flint.__version__, flint.__FLINT_VERSION__) == ("0.9.0", "3.6.0")
assert (sympy.__version__, mpmath.__version__) == ("1.14.0", "1.3.0")
PY

if [[ "$("$cycle19_lean" --version)" != "Lean (version 4.35.0,"* ]]; then
  printf '%s\n' 'Lean 4.35.0 is required.' >&2
  exit 1
fi
if rg -n '^\s*import\b' golden_self_reference_check.lean; then
  printf '%s\n' 'The Lean check must use implicit Init alone.' >&2
  exit 1
fi
for prec in 256 320; do
  "$cycle19_python" -B suite1_mobius_iteration_and_ternary_fates.py "$prec"
  "$cycle19_python" -B suite2_hurwitz_golden_silver_barrier.py "$prec"
  "$cycle19_python" -B suite3_pentagon_chebyshev_spread.py "$prec"
done
"$cycle19_lean" golden_self_reference_check.lean > lean_audit.txt 2>&1
"$cycle19_python" -B verify_agreement.py
