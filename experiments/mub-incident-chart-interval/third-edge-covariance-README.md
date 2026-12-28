# Third-edge covariance and the negative-h companion bulk

The intrinsic covariance of the third physical relative edge of a triangle is constrained by the same strict bounds as the original two edges, by literal quaternion rebasing. Two gauge-free exact formulas are checked here. The first checker uses this constraint (not the optional largest-two ordering) to exclude the remaining negative-h branch for the positive same-handed direct bulk.

## Exact rational controls
```sh
python3 third-edge-covariance-replay.py
```
Author EXIT0: 4096 rational quaternion rebase panels and 4096 rational mode/gauge panels PASS, exact Fraction arithmetic. Both rebased quaternion products, row squared norms, two gauge-free covariance expressions, constant direction phases, cyclic sign reversal and quaternion star verified. These controls supplement the mathematical and native proof, not replace them.

## Complete negative-h bulk certificate
```sh
g++ -O3 -ftrapv -std=c++17 third-edge-negative-h-bulk-check.cpp -o /tmp/mub-negative-h-bulk
/tmp/mub-negative-h-bulk 1 1 1 -1 56 100000000
```
Author full branch EXIT0, nodes 13,310,689, depth36, zero unresolved and empty stack; leaves 6,655,345 (60,167 ordered domain, 471,032 physical mean/mode, 6,124,146 affine and cross-spectrum). Independent nonauthor proof and code review PASS, no duplicate full 13M rerun.

Actual normalized branch: C,E,T≥0, |C|≥|E|, C,E both in [1/200,63/65], S≥0, all offsets nonnegative, p in the principal 60-degree sector, Re h≤0. The checker uses exact six Fourier mass gates, additional affine twist interval propagation, gauge-free third-edge cross-spectrum covariance bounds and exact outward fixed-grid intervals. It does NOT use largest-two triangle ordering in this run. In combination with the positive-h branch in [#4051](https://github.com/the-omega-institute/trureturing-experiments/pull/4051) and source #1450, both h signs of this same-handed positive bulk are now excluded. Other covariance signs, opposite handedness and cap remain unproved. No unrestricted MUB6 claim.
