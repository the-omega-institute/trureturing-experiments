# First complete optimized hybrid cap branch and marked Gram controls

This is the first closed branch in the strict cap frontier after the complete all-bulk triangle no-go. Actual cyclic tournament largest-two representative: C positive in [63/65,1−1/2,000,000), E negative with |E| in (1/200,63/65], S,T≥0 after actual independent handedness normalization, all offsets nonnegative, Re h≤0, |C|≥|E|≥|C_W| and weak signed W positive condition. No arbitrary-base or whole cap claim.

## Exact certificate
```sh
g++ -O3 -ftrapv -std=c++17 cyclic-hybrid-cap-sine-pm-check.cpp -o /tmp/mub-cyclic-hybrid-cap
/tmp/mub-cyclic-hybrid-cap 1 -1 1 -1 64 100000000
```

Author complete EXIT0: 4,402,703 nodes, 2,201,352 leaves (126,948 physical mean/mode and 2,074,404 affine/cross), max depth34, zero unresolved and empty stacks. Independent nonauthor analytic/code audit PASS (actual sine coordinate interval, exact positive cap radical, cubic phase clips, exact +/- affine row recombination, widest-coordinate closed bisection, signed W and largest-two constraints); no independent full replay.

The exact checker uses integer/2^26 endpoints with directed floor/ceil, checked 128-bit intermediate arithmetic and integer sqrt/cubic root correction. No approximate numerical optimization or tolerated residual is used.

## Marked Gram and affine row exact controls
```sh
python3 cap-marked-gram-replay.py
python3 affine-pm-recombination-replay.py
```
Author exact PASS: 1284 rational cap/PSD grid panels and 8192 unit quaternion row-pair controls verify exact thresholds and physical relative Gram inequality; 8192 rational +/- Fourier affine row recombination panels verify exact equivalence. Independent analytic audit of marked Gram threshold/sign theorem PASS. Marked Gram sign tests are separate structural facts, not used as extra assumptions in this first completed checker.
Native actual cap mean/radical and Gram suppliers were locally checked in Lean4.35 with standard axioms only, separately from the interval certificate.

No remaining cap sign branch, double-cap classification, transitive source, or unrestricted MUB6 is claimed by this package.
