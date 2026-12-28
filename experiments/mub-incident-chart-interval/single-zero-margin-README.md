# Exact single-zero covariance arbitrary-twist residual margin

Companion to the actual arbitrary-twist Fourier chart in [source-theories](https://github.com/the-omega-institute/trureturing-source-theories/blob/dev/docs/develop/theory/MUB_RELATIVE_MEAN_ELLIPSE.md), continuing the merged joint-critical neighborhood [source #1440](https://github.com/the-omega-institute/trureturing-source-theories/pull/1440) and [experiment #4042](https://github.com/the-omega-institute/trureturing-experiments/pull/4042).

**Result:** the single-critical reference chart E=0, |C|≥1/250 has no actual comparison twist with all six physical Fourier squared-mass residuals in [-1,1]. Perturbing only the smaller-covariance incident to the critical reference preserves the other Incident and arbitrary physical twist, with squared-mass deviations ≤180ε. Using the prior joint-critical exclusion of max(|C|,|E|)≤1/250, this proves all actual compatible arbitrary-twist comparisons require **min(|C|,|E|)>1/200** (180/200=9/10<1). Real covariance endpoints are included. No claim is made about the other nonzero covariance shapes, the arbitrary-quartet lift, unrestricted MUB6, or a single Lean-kernel theorem covering the finite checker.

## Reproduce

C++17 with signed 128-bit integers, GCC. Assertions must remain enabled (no -DNDEBUG). Run from repository root:

```sh
set -eu
g++ -O3 -ftrapv -std=c++17 experiments/mub-incident-chart-interval/single-zero-margin-check.cpp -o /tmp/mub-single-zero-margin
for mode in 0 1; do
  for c in -1 1; do
    for t in -1 1; do
      for h in -1 1; do
        /tmp/mub-single-zero-margin "$mode" "$c" "$t" "$h" 48 100000000 1000
      done
    done
  done
done
```

The last argument is the residual tolerance in integer millimass units; 1000 means one. Arguments mode 0/1 select the complementary compact charts. The next signs select C, T and the real part of h. Depth cap 48 and node cap 100,000,000 are failure limits, not rejection rules. Any unresolved box or nonempty stack is failure.

| mode | sign C | sign T | sign h.real | visited nodes | rejected leaves | max depth |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | -1 | -1 | -1 | 136673 | 68337 | 24 |
| 0 | -1 | -1 | 1 | 194321 | 97161 | 24 |
| 0 | -1 | 1 | -1 | 120073 | 60037 | 24 |
| 0 | -1 | 1 | 1 | 201603 | 100802 | 24 |
| 0 | 1 | -1 | -1 | 117357 | 58679 | 26 |
| 0 | 1 | -1 | 1 | 148057 | 74029 | 27 |
| 0 | 1 | 1 | -1 | 110023 | 55012 | 27 |
| 0 | 1 | 1 | 1 | 159061 | 79531 | 26 |
| 1 | -1 | -1 | -1 | 51541 | 25771 | 28 |
| 1 | -1 | -1 | 1 | 50189 | 25095 | 28 |
| 1 | -1 | 1 | -1 | 54813 | 27407 | 28 |
| 1 | -1 | 1 | 1 | 49325 | 24663 | 28 |
| 1 | 1 | -1 | -1 | 387523 | 193762 | 38 |
| 1 | 1 | -1 | 1 | 418863 | 209432 | 38 |
| 1 | 1 | 1 | -1 | 363953 | 181977 | 38 |
| 1 | 1 | 1 | 1 | 464177 | 232089 | 38 |

Total **3,027,552 visited nodes / 1,513,784 rejected leaves**, maximum depth 38, zero unresolved and empty stacks for every branch. Full independent nonauthor all-16 replay with exact same compile flags EXIT0, every node/depth/leaf reason breakdown matches exactly. Independent mathematical review passed the physical swap and phase normalization, both compact chart covers, covariance range bounds, literal Fourier profiles, all affine strip interval operations, and one-link perturbation estimate. This is a complete finite exact cover for the reference chart with residual tolerance ONE, not a numerical sample or a solution search. Earlier zero and half-unit margin runs are nested and not claimed separately; tolerance 1.5 was incomplete and is not a result.

## Checker interpretation

Mode 0 uses the direct unit covariance/mode chart: d=sign(C) B(k)+i A(k) with k≥1/8 (A(k)=2k/(1+k²), B(k)=(1−k²)/(1+k²)); first incident mode p is in the principal 60-degree sector after common cyclic relabeling and mean reversal, enclosed by a rational Cayley interval ±27/100; h arbitrary unit via a signed semicircle. With S≠0 the physical mean follows from m=-C conj(d) conj(p)^3=a+b d. The second Incidence is critical f=±i and means zero, positive offsets one, no division by E. Mode 1 covers the complementary |C|≥63/65 including both real covariance endpoints by stereographic mean/offset circles; uses λ=-d(a+b d)/C and no division by S. Both charts enforce the reference floor |C|≥1/250 with downward rounded dyadic endpoints, and complementary boundaries overlap.

The six literal P,Q,R,S Fourier product coefficients of the prior exact arbitrary-twist criterion give affine mass equations in the real and imaginary parts of η. Enlarge each constant by the independent interval [-1,1] to model every permitted residual. Unit-circle Cramer identities and augmented consistency determinants remain necessary even when the determinant can vanish. Guarded division only when an entire determinant enclosure stays away from zero. Every closed bisection covers its full parent, and a leaf is rejected only when necessary residual-strip equations cannot hold in its interval box.

All endpoints are exact integers divided by 2^26; outward signed integer products/quotients, checked narrowing and exact integer square comparisons. Floating square-root proposals are corrected by exact integer comparisons. No approximate acceptance threshold or stored PASS input is used.
