#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
export LC_ALL=C PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1 PYTHONOPTIMIZE=0
unset LEAN_PATH
python_bin=/tmp/burnol-cycle8/venv/bin/python
lean_bin=/Users/auricstudio/.elan/bin/lean
lean_toolchain=+leanprover/lean4:v4.35.0

"$python_bin" - <<'PY'
import platform
import re
from pathlib import Path

import flint
import mpmath
import sympy

assert platform.python_implementation() == "CPython"
assert platform.python_version() == "3.12.13"
assert (flint.__version__, flint.__FLINT_VERSION__, sympy.__version__, mpmath.__version__) == (
    "0.9.0", "3.6.0", "1.14.0", "1.3.0"
)
source = Path("math_omega_finite_rational_check.lean").read_text(encoding="utf-8")
assert not re.search(r"(?m)^\s*(?:(?:public|meta)\s+)*import\b|^\s*prelude\b", source)
PY

case $("$lean_bin" "$lean_toolchain" --version) in
    'Lean (version 4.35.0,'*'commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc,'*) ;;
    *) printf 'Unexpected Lean toolchain\n' >&2; exit 1 ;;
esac

for bits in 256 320; do
    "$python_bin" suite1_farey_projective_circle_gaps.py "$bits"
    "$python_bin" suite2_cayley_composition_halfturn_taylor_barrier.py "$bits"
    "$python_bin" suite3_jet_polynomial_recurrence_secant_and_simplicial_cone.py "$bits"
done
"$lean_bin" "$lean_toolchain" math_omega_finite_rational_check.lean > lean_audit.txt 2>&1
"$python_bin" verify_agreement.py
