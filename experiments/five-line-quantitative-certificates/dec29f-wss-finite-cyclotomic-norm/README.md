# Finite signed cyclotomic norm and resonant class-jump cap

Exact arithmetic replays for the conditional depth-one resonant Eisenstein class branch. The finite signed masses use actual regularized measure weights and Teichmüller residue cells, not rounded approximations. Fixed small primes are used only as arithmetic controls; neither script asserts an actual Wall–Sun–Sun prime or an unconditional class-number claim.

Run:
- `node finite-cyclotomic-norm-replay.js`
- `python3 finite-cyclotomic-norm-independent-replay.py`

Author replay PASS: six fixed panels, 524 actual signed cells, 24 exact substitutions, six exact full tensor norm determinants, 11 local valuation sums, six global norm and six primitive Fourier energy integer bounds, 80 synthetic threshold and 240 synthetic substitution checks.

Independent replay EXIT0: six fixed panels, 1,714 signed Teichmüller cells, eleven exact local norm determinants against grades, 24 grouped/refined substitutions, 15,184 refinement rows, six normalized Fibonacci asinh congruences. The sharpened primitive Fourier energy argument was independently mathematically audited; the author replay checks its integer inequalities.
