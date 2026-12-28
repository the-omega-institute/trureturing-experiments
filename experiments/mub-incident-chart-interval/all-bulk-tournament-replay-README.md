# Complete all-bulk triangle exclusion, same audited checker

The actual signed projected-line orientation and rebase argument reduces arbitrary compatible all-bulk triangles to either an unconditional positive-positive source (already excluded by source §§23–25, all handednesses) or a cyclic tournament at the vertex of its two largest intrinsic covariances. The latter has mixed signs. These four branches now all close.

No duplicate checker is included: use [largest-two-mixed-bulk-check.cpp](https://github.com/the-omega-institute/trureturing-experiments/blob/7f8bd32e94c941c1ae145879429d5caabd81c20d/experiments/mub-incident-chart-interval/largest-two-mixed-bulk-check.cpp), exact blob 9557e393df9a1d3849c833cf827c26ba86b64e20, from [#4059](https://github.com/the-omega-institute/trureturing-experiments/pull/4059). All runs use the same source bytes.

```sh
g++ -O3 -ftrapv -std=c++17 largest-two-mixed-bulk-check.cpp -o /tmp/mub-largest-two
for c in -1 1; do
  for h in -1 1; do echo "$c $((-c)) 1 $h 56 100000000"; done
done | xargs -P 2 -n 6 /tmp/mub-largest-two
```

| C sign | E sign | h.real sign | Nodes | Leaves | Domain | Mean/mode | Affine/cross |
|---:|---:|---:|---:|---:|---:|---:|---:|
|1|-1|1|27702955|13851478|117066|560428|13173984|
|1|-1|-1|15104607|7552304|90881|426404|7035019|
|-1|1|1|20604303|10302152|119187|529311|9653654|
|-1|1|-1|15758691|7879346|91773|470653|7316920|

Author all four complete EXIT0, total 79,170,556 nodes, 39,585,280 rejected leaves, maximum depth36 each, zero unresolved/stack. First C+ E− h+ was previously documented separately; last three ran in one xargs -P2 invocation. Independent analytical proof and common checker code audit PASS; author full 79M replay only, no independent full duplicate rerun.

**Entire actual arbitrary-twist all-bulk triangle excluded:** any hypothetically fully compatible actual physical three-edge triangle must have at least one intrinsic covariance magnitude >63/65, and all three magnitudes strictly in (1/200,1−1/2,000,000). This theorem includes arbitrary gauges and base vertices, both handednesses, both h signs, zero offsets. It does not exclude the remaining strict cap and is not unrestricted MUB6.

## Signed third-edge orientation control for remaining cap
```sh
python3 signed-third-edge-prune-replay.py
```
Author EXIT0 8192 exact rational phase/mean/offset panels including zeros. Independent analytic audit of signed perpendicular offset and cross-spectrum formula PASS. This is a future cap pruning constraint only; no cap checker completion is asserted.
