# Exact full Incident Fourier comparison chart exclusion

This is the reproducible finite-cover certificate for the literal normalized physical `Incident` chart in [trureturing](https://github.com/the-omega-institute/trureturing). It excludes every pair of such Incident objects satisfying both full relative Fourier `flatPair` gates of mass six. This includes a single candidate phase, all offset and mean sign cases, and zero or endpoint covariance coordinates. It does not establish that every unrestricted dimension-six MUB quartet admits this chart, nor claim a new global solution or priority.

The mathematical reduction is the companion source-theories manuscript [MUB_RELATIVE_MEAN_ELLIPSE.md](https://github.com/the-omega-institute/trureturing-source-theories/blob/dev/docs/develop/theory/MUB_RELATIVE_MEAN_ELLIPSE.md). Its actual native suppliers are:

- [KramersAffineYObstruction](https://github.com/the-omega-institute/trureturing/blob/dev/D5/S3/Quantum/FourierCircuit/KramersAffineYObstruction.lean), literal row, Incident and relative definitions;
- [KramersNearMaximalMean](https://github.com/the-omega-institute/trureturing/blob/dev/D5/S3/Quantum/FourierCircuit/KramersNearMaximalMean.lean), blob `449e9e57ff61359e87af8d87d78d258f0eeb8cdf`, actual mean covariance and disk obstruction;
- [KramersRelativeMeanEllipse](https://github.com/the-omega-institute/trureturing/blob/dev/D5/S3/Quantum/FourierCircuit/KramersRelativeMeanEllipse.lean), blob `35a96434bd87a3a012604b7d034b262760099e4d`, exact axis bounds, mean phase inverse and division-free relative cube;
- [KramersFullRelativeModes](https://github.com/the-omega-institute/trureturing/blob/dev/D5/S3/Quantum/FourierCircuit/KramersFullRelativeModes.lean), blob `38f190ab39b201b4bb1a2c2928d7a7f7195e21f5`, literal nonconstant Fourier profiles and gate equivalence;
- [KramersFullPhaseUniqueness](https://github.com/the-omega-institute/trureturing/blob/dev/D5/S3/Quantum/FourierCircuit/KramersFullPhaseUniqueness.lean), blob `7ba6eec6b4ec1c09e861b3cfbd2e7fcf42ce2547`, prior two-phase result.

## Reproduce

Requirements: C++17 compiler with signed 128-bit integers (GCC), no nonstandard packages. From the repository root execute:

```sh
set -eu
g++ -O3 -ftrapv -std=c++17 experiments/mub-incident-chart-interval/check.cpp -o /tmp/mub-incident-check
for C in -1 1; do
  for E in -1 1; do
    for T in -1 1; do
      /tmp/mub-incident-check "$C" "$E" "$T" 56 200000000
    done
  done
done
```

Do not define `NDEBUG`: assertions verify integer arithmetic and tree completeness. The final columns count terminal rejection reasons, not individual phase trials. A nonempty stack or any unresolved box is a failure and causes nonzero exit status. Neither depth cap nor node cap was reached in the completed proof.

All eight complete runs (max requested depth 56, node cap 200,000,000 per branch) reported zero unresolved, empty stack, and checked `2*leaves=nodes+1`:

| sign C | sign E | sign T | visited nodes | rejected leaves | max depth |
|---:|---:|---:|---:|---:|---:|
| -1 | -1 | -1 | 2,483,413 | 1,241,707 | 34 |
| -1 | -1 | 1 | 3,053,595 | 1,526,798 | 33 |
| -1 | 1 | -1 | 3,428,329 | 1,714,165 | 31 |
| -1 | 1 | 1 | 2,810,925 | 1,405,463 | 32 |
| 1 | -1 | -1 | 3,378,847 | 1,689,424 | 31 |
| 1 | -1 | 1 | 2,297,107 | 1,148,554 | 31 |
| 1 | 1 | -1 | 1,332,107 | 666,054 | 30 |
| 1 | 1 | 1 | 2,872,483 | 1,436,242 | 30 |

Total: **21,656,806 visited nodes**, **10,828,407 rejected leaves**, maximum depth 34, zero unresolved and zero remaining stack entries. This is a finite exhaustive covering certificate, not a sampled optimization or an acceptance of a stored PASS file.

## Independent evidence

The separately authored cubic inverse containment controls use exact rational unit-circle points and compare by signed integer cross multiplication. Run:

```sh
g++ -O3 -ftrapv -std=c++17 experiments/mub-incident-chart-interval/audit-roots.cpp -o /tmp/mub-incident-audit-roots
/tmp/mub-incident-audit-roots
```

Reported `PASS exact rational unit-circle cube inverse controls 100000 and 7 endpoints`. A nonauthor also independently compiled the full checker and reran the complete `(+,+,-)` branch with exact matching output:

```
branch 1 1 -1 nodes 1332107 depth 30 unresolved 0 stack 0 leaves 0 18931 0 727 0 143458 0 0 2789 2391 2156 0 0 495602
```

The nonauthor mathematical and code audit checked literal quaternion transformations and zero signs, larger covariance selection, exact mean and full Fourier profiles, the zero-E division-free cube, principal arc coverage and sign handling, outward integer arithmetic and binary coverage. It passed. There was no separate independent rerun of all eight branches. The independent root controls exercise the exact inverse algorithm, not an independent proof of the full shape cover.

## Proof interpretation

For actual Incident means `a,b,c,e`, nonnegative offset signs can be arranged by negation and quaternion I/K transformations preserving full relative Fourier gates. Swap incidents to ensure `|C| >= |E|`. The covariance identity implies `(1-|C|)(a*a+b*b) <= C*C`. If both magnitudes were at most 1/4, both squared mean norms would be at most 1/12, contradicting the prior mean disk no-go. Therefore `|C| > 1/4`. Further simultaneous transformations arrange `S >= 0` and `a >= 0`, where `C+iS,E+iT` are covariance modes. This covers the entire chart by eight closed sign branches over `[0,1] x [-1,1]^3` without excluding zeros.

The exact covariance radicals and nonnegative offset roots determine the shape. The four possible mean signs recover the physical relative phase from its exact ellipse inverse, using semiaxis-square denominators strictly larger than 3/40 in the normalized scaling. Every surviving phase must satisfy the division-free physical cubic and both literal nonconstant Fourier areas and amplitudes. There is no division by E when it can vanish.

For tighter boxes with nonzero E, the checker also uses the exact product of two conjugate incident cubic modes. One of the three rotations of any unit complex number lies on the principal arc with real part at least 1/2. On this arc the real cubic `4*x*x*x-3*x` is monotone, and the imaginary coordinate sign agrees with the cube's imaginary sign except at the zero endpoints (both signs retained). Directed integer comparisons reconstruct the cubic root enclosure and multiplication by the two primitive cube roots covers all other phases.

All interval endpoints are exact integers divided by 2^30. Products and quotients use directed 128-bit floor/ceil, square roots use integer square comparisons, and signed narrowing is checked. Floating square roots and trigonometric evaluations only propose integer endpoints that are corrected by exact integer inequalities. Arithmetic used for exclusion is exact. Every closed bisection covers its parent; a leaf is rejected only if all possible mean sign candidates fail a necessary condition or the separate direct cube phase test excludes all possible roots. The empty-stack result thus closes the entire normalized domain.

The analytic symmetry/covariance/arc interface is separately proved in native Lean. This executable finite cover is computer-assisted exact mathematics, not yet a single Lean-kernel theorem. Prior literature on dimension-six MUBs includes Jaming et al. [arXiv:0902.0882](https://arxiv.org/abs/0902.0882) and the classification claimed in Cárdenes Wuttig and Tindall [arXiv:2611.06917](https://arxiv.org/abs/2611.06917). No global novelty or upstream quartet-gauge exhaustivity is claimed.
