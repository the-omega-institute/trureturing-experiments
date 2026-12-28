# Quantitative joint-critical arbitrary-twist neighborhood

Companion to the merged exact both-zero covariance determinant proof (§21) and its strengthened quantitative continuation. Two complementary proofs concern the actual arbitrary-twist relative Fourier chart:

1. Analytic determinant stability with exact quotient coefficient bounds excludes the closed box max(|C|,|E|) <= 10^-8.
2. A stronger exact finite residual-margin certificate excludes max(|C|,|E|) <= 1/250. This is computer-assisted, independently fully replayed, not a single Lean-kernel theorem.

They describe nested regions, not two distinct shape-conjecture settlements. The remainder of the small-nonzero and independent-normal chart and unrestricted MUB6 are not claimed excluded.

## Analytic quotient evidence

Python 3 with SymPy. Run from repo root, no -O:

```sh
python3 experiments/mub-incident-chart-interval/critical-neighborhood-replay.py
python3 experiments/mub-incident-chart-interval/critical-neighborhood-independent-replay.py
```

The author replay verifies 87 exact polynomial identities and rational bounds. The independent replay independently reconstructs all 18 quotient coefficient sums and the rational margin. Both passed. Critical mean residuals perturb each original augmented determinant by a rigorously bounded amount; upper bound 988476/15625<64, lower bound 2048/25>64.

## Stronger exact margin checker

Requirements: GCC C++17 with signed 128-bit arithmetic, assertions enabled. From repo root:

```sh
set -eu
g++ -O3 -ftrapv -std=c++17 experiments/mub-incident-chart-interval/critical-margin-check.cpp -o /tmp/mub-critical-margin
for e in -1 1; do
  for y in -1 1; do
    for w in -1 1; do
      /tmp/mub-critical-margin "$e" "$y" "$w" 40
    done
  done
done
```

The checker covers the entire both-zero covariance reference chart (all unit h and eta, unit lambda eliminated algebraically) and disproves simultaneous six mass residual bounds <=3/2. It uses exact outward dyadic arithmetic at scale 2^30, interval-enlarged affine constants to cover every permitted residual independently, unit-circle pair determinant identities and guarded Cramer recovery. Closed bisection covers the whole [-1,1]^2 real-coordinate square for each of eight signs, including phase-axis endpoints. Empty stack and zero unresolved are required; the binary-tree identity is checked.

| handedness | sign Im h | sign Im eta | nodes | leaves | max depth |
|---:|---:|---:|---:|---:|---:|
| -1 | -1 | -1 | 33 | 17 | 6 |
| -1 | -1 | 1 | 33 | 17 | 6 |
| -1 | 1 | -1 | 933 | 467 | 15 |
| -1 | 1 | 1 | 563 | 282 | 13 |
| 1 | -1 | -1 | 495 | 248 | 15 |
| 1 | -1 | 1 | 491 | 246 | 15 |
| 1 | 1 | -1 | 481 | 241 | 15 |
| 1 | 1 | 1 | 485 | 243 | 15 |

Total 3514 nodes, 1761 rejected leaves, maximum depth15, zero unresolved and no pending stack. A nonauthor independently compiled and reran all eight branches, matching every node/depth/leaf reason count and exit zero. The independent mathematical audit verified physical reference perturbation and exact strip constraints, including rank-deficient cases. By mean covariance and row perturbation bounds, max(|C|,|E|)<=epsilon produces a critical-reference squared Fourier magnitude error <=360 epsilon. For epsilon=1/250 this is 36/25<3/2, contradicting the exact complete margin cover. No nonzero-covariance shape sampling is involved.

No claims of complete arbitrary-twist chart exclusion, global MUB6 novelty, or kernel-proved finite margin checker are made.
