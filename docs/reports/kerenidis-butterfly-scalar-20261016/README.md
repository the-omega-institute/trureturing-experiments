# Readout geometry and particle number in butterfly gradient variances

Haobo Ma and Wenlin Zhang, 16 October 2026.

For the increasing-stride butterfly with independent uniform phase and
rotation angles, the note computes the variance of the first phase derivative
for selected two-body readouts of the Walsh-spread magic-block input. At
particle number k=2, three readouts disjoint from the parameter mode have
exactly the same variances as the corresponding readouts containing that mode;
in particular, the leading relative deficit (17/20)(3/4)^t, with n=4*2^t,
persists. At k=4, an exact moment recurrence gives seven-term formulas for
three readouts, proves a constant-factor Haar comparison at every n=8*2^s, and
gives variance asymptotic to 120/n^5. For every fixed even k and every fixed
readout pair, the ratio to the exact Haar variance converges to one with error
O((3/4)^t) along n=q*2^t, for fixed admissible q:

    n^5 V = 2k(k^2-k+3) + O((3/4)^t),    V/H = 1 + O((3/4)^t).

The explicit formulas have finite rational certificates; the general fixed-k
result follows analytically from the same recurrence. A comparison uniform in
growing k remains open.

## Files

- `note.pdf`: eight-page mathematical note with proofs.
- `note.tex`: LaTeX source.
- `verification.zip`: the verification programs, the exact coefficient
  certificate, exact tables and finite-check results. The note cites this
  package as `butterfly-scalar-certificate.zip`.

## Reproduce the verification

Extract `verification.zip` into an empty directory. It contains
`verification/`. From the extraction root, run:

```sh
cd verification
shasum -a 256 -c MANIFEST.sha256
PYTHONDONTWRITEBYTECODE=1 python3 code/verify_certificate.py
PYTHONDONTWRITEBYTECODE=1 python3 code/direct_fourier.py
PYTHONDONTWRITEBYTECODE=1 python3 code/check_haar.py
PYTHONDONTWRITEBYTECODE=1 python3 code/check_matrix_bridge.py
PYTHONDONTWRITEBYTECODE=1 python3 code/check_fixed_k.py
```

The checks require Python 3 and its standard library. Each command writes its
JSON report to `verification/results/`. See `verification/README.md` for the
logical scope of each program and for the command that regenerates the
coefficient certificate. The coefficient verifier checks 9,954
initial-value/recurrence identity pairs covering the five k=2 cases and three
k=4 cases, and all eight scalar contractions. The supplementary checks cover
eight direct full-circuit Fourier and angle integrals, seven Haar-norm cases
from Fock-state reduced density matrices, 50 exact matrix-update identities,
and the fixed-k Gaussian limiting functional against all 3,186 moment
recurrence identities of the two closures, with Wick contractions at
q=4,8,16.

All mathematical computations use exact rational arithmetic. These checks are
not Lean formalizations. The primary source is I. Kerenidis, *Scalable Quantum
Machine Learning: Trainability, Expressivity and Efficiency*,
arXiv:2607.24014v2 (2026), especially Section II, Theorem 9, Claim 1,
Conjecture 20 and Appendix A.2: https://arxiv.org/abs/2607.24014v2.

Suggested citation: H. Ma and W. Zhang, *Readout geometry and particle number
in butterfly gradient variances*, research note, version dated 16 October
2026; public posting December 2026. Cite the pinned repository revision
containing this directory.
