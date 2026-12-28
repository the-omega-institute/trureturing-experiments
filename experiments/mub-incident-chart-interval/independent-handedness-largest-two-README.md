# Independent second-edge handedness and largest-two mixed bulk

The actual right quaternion factor (0,−iη) swaps canonical real profiles and offsets of the second array while retaining first array, second real covariance and every actual physical relative Fourier mass. It conjugates the second covariance mode and replaces the twist by −η. This removes the T sign constraint, independently of the first covariance.

## Exact algebra controls
```sh
python3 independent-handedness-replay.py
```
Author EXIT0: 8192 exact Fraction right-exchange, relative-product and reversed-handedness controls PASS. Independent mathematical proof audit PASS and actual corresponding Lean candidate locally checked (standard axioms only).

## Largest-two mixed-sign bulk branch
```sh
g++ -O3 -ftrapv -std=c++17 largest-two-mixed-bulk-check.cpp -o /tmp/mub-largest-two-mixed
/tmp/mub-largest-two-mixed 1 -1 1 1 56 100000000
```
Author complete EXIT0: 27,702,955 nodes, 13,851,478 rejected leaves (117,066 ordered-domain +560,428 physical mean/mode +13,173,984 affine/cross-spectrum), maximum depth36, zero unresolved and stacks empty. Independent source and analytic audit PASS; no full independent 27M rerun.

This branch is the actual normalized largest-two representative: C positive, E negative, S,T nonnegative after exact handedness normalization, |C|≥|E|≥|third covariance|; both |C|,|E|∈[1/200,63/65], all offsets nonnegative, p in its principal 60-degree sector, Re h≥0. The extra inequality |third covariance|≤|E| is checked using the exact gauge-free cross-spectrum formula from [source #1455](https://github.com/the-omega-institute/trureturing-source-theories/pull/1455) and [experiment #4056](https://github.com/the-omega-institute/trureturing-experiments/pull/4056). It is necessary only for a largest-two representative; not an unconditional mixed-sign branch. Remaining h sign, other covariance sign ordering and cap remain unproved. No unrestricted MUB6 claim.
