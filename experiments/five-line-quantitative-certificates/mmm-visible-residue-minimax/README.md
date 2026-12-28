# Exact visible-mask residue minimax controls

The exact Python replay supports the written theorem in
VISIBLE_MASK_RESIDUE_MINIMAX.md in trureturing-source-theories and the
actual MMM Books sexagenary residue channel example (3,4,5).
It uses Python's standard-library Fraction arithmetic, a finite 12-bit
bucket closure enumeration, and an independent integer max-flow
implementation for rational decoder witnesses.

From this directory run:

```sh
python3 residue-erasure-check.py
```

The literal range classification has only three exceptions to optimality
of the uniform prior, K=4,5,7. The program verifies the finite 1≤K≤60
table, exact flow certificates, and the full-period and remainder
inequalities used in the analytic all-K extension. The finite tests
supplement the written proof, not replace it. The model concerns
visible state-independent erasures and exact guesses, not substitution
errors or a cryptanalytic setting.
