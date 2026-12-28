# Definitive actual ScaledRows / RowCompatible chart exclusion

This completes the literal actual arbitrary-twist quaternionic Fourier-row chart, not arbitrary dimension-six MUB. The independently reviewed signed-edge tournament proof partitions every actual compatible triangle into a positive transitive source or a cyclic largest-two mixed representative. Prior covariance margins exclude zero and real endpoints. Prior all-bulk theorem #1462 excludes every all-bulk triangle; prior unconditional positive-positive bulk branches also exclude a transitive source with two bulk outgoing edges regardless of third edge. The following complete cap branches exhaust all remaining representatives.

## Hybrid cap/bulk

The cyclic checker is **not duplicated**: use exact [cyclic-hybrid-cap-sine-pm-check.cpp](https://github.com/the-omega-institute/trureturing-experiments/blob/cbdc41b9b051befdb8cc0e9e7b50d8ffcbe59f/experiments/mub-incident-chart-interval/cyclic-hybrid-cap-sine-pm-check.cpp), blob cfa4901ca11f950c1bdd594dbc9d4088c2db9011 from #4071. The transitive checker provided here deletes the signed W condition and third ≤ second condition, retaining the actual universal third-edge margins. Compile with assertions and exact overflow traps.

```sh
g++ -O3 -ftrapv -std=c++17 cyclic-hybrid-cap-sine-pm-check.cpp -o /tmp/mub-cyclic-hybrid
g++ -O3 -ftrapv -std=c++17 transitive-hybrid-cap-sine-pm-check.cpp -o /tmp/mub-transitive-hybrid
for c in -1 1; do for h in -1 1; do /tmp/mub-cyclic-hybrid "$c" "$((-c))" 1 "$h" 64 100000000; done; done
for h in -1 1; do /tmp/mub-transitive-hybrid 1 1 1 "$h" 64 100000000; done
```

| Type | C | E | h | Nodes | Leaves | Physical | Affine/cross | Depth |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|cyclic|1|-1|-1|4402703|2201352|126948|2074404|34|
|cyclic|1|-1|1|8863985|4431993|166017|4265976|35|
|cyclic|-1|1|-1|5635043|2817522|150020|2667502|34|
|cyclic|-1|1|1|5463791|2731896|135235|2596661|34|
|transitive|1|1|1|16041427|8020714|166794|7853920|35|
|transitive|1|1|-1|2589257|1294629|125008|1169621|31|

Author all 6 EXIT0, 42,996,206 nodes, 21,498,106 leaves, zero unresolved and stacks empty. Independent nonauthor analytic/code/receipt review PASS; no full duplicate hybrid run.

## Selected double cap (both selected outgoing magnitudes in cap)

```sh
g++ -O3 -ftrapv -std=c++17 both-cap-cyclic-sine-pm-check.cpp -o /tmp/mub-both-cyclic
g++ -O3 -ftrapv -std=c++17 both-cap-transitive-sine-pm-check.cpp -o /tmp/mub-both-transitive
for c in -1 1; do for delta in -1 1; do /tmp/mub-both-cyclic "$c" "$((-c))" 1 "$delta" 64 100000000; done; done
for delta in -1 1; do /tmp/mub-both-transitive 1 1 1 "$delta" 64 100000000; done
```

**Last sign in double-cap branches is second signed mean-sum radical δ, not h.real**. All three possible cubic roots and sign endpoints of h are retained, with exact principal inverse.

| Type | C | E | δ | Nodes | Leaves | Domain | Physical | Affine/cross | Depth |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|cyclic|1|-1|1|19321|9661|0|138|9523|19|
|cyclic|1|-1|-1|4265|2133|0|167|1966|17|
|cyclic|-1|1|-1|4025|2013|0|132|1881|18|
|cyclic|-1|1|1|10721|5361|0|189|5172|18|
|transitive|1|1|-1|18201|9101|26|222|8853|20|
|transitive|1|1|1|319|160|0|35|125|14|

Author all six EXIT0, 56,852 nodes, 28,429 leaves, max depth20, zero unresolved and stack empty. Independent proof/code/count PASS and independent actual rerun of all six exact existing binaries, all results match. Binary SHA256 cyclic 3cc4a889b4c174c87fb23bbf6fba1f85bc3ff3f6a39272bdc4dc63c059e37223, transitive 93e055db4d9c86a6c8d707399b3eeeaa90776466877e7908e0a366aa4bd6f627.

## Aggregate and scope

Final cap 43,053,058 nodes /21,526,535 leaves. Prior positive-positive physical bulk 58,305,207+13,310,689 nodes and cyclic all-bulk mixed-largest-two 79,170,556 nodes together with the cap certificates give a core final 18-branch partition of 193,839,510 exact nodes and 96,919,764 rejected leaves. Supporting strict margin computations are separate earlier certificates, not double-counted. All author complete; independent analytic/code/receipt review, selected earlier branch repeats and all-six doublecap repeat, no assertion full 193M duplicate independently rerun.

The actual ScaledRows and RowCompatible protected library definitions, exact physical rebase, arbitrary twist/handedness and signed orientated line gauges, plus the exhaustive signed tournament cap/bulk partition, prove the completed literal chart theorem. Exact arithmetic in C++ integer intervals, not whole Lean-kernel nonexistence. This excludes literal physical common-Fourier quaternion packet relative triangles satisfying the normalized component overlap gates. It does NOT establish the missing arbitrary complex C6 quartet descent into this specific physical packet representation; no unrestricted MUB6 assertion.
