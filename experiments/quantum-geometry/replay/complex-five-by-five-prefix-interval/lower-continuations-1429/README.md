# Chapter 39 exact lower-panel verifier

The replay verifies seven closed slabs at trial `1429/100`. Their
union is `[197/800, 31/125]`. Each covers every admissible marked trace
surplus and fifth square on both signed branches.

| Source | Closed latitude | Leaves (R ≤ u) | Leaves (R ≥ u) |
| --- | --- | ---: | ---: |
| R407 | `[197/800, 493/2000]` | 419 | 28 |
| R408 west | `[493/2000, 987/4000]` | 586 | 28 |
| R408 east | `[987/4000, 247/1000]` | 1121 | 31 |
| R409 | `[247/1000, 2471/10000]` | 1429 | 29 |
| R410 | `[2471/10000, 4943/20000]` | 1808 | 29 |
| R411 portable rebuild | `[4943/20000, 99/400]` | 300 | 29 |
| R413 portable rebuild | `[99/400, 31/125]` | 480 | 28 |

## Hypotheses and coordinates

Let `H` be Hermitian positive semidefinite on `C^5 ⊗ C^5`, with
expectation at most one on every unit complex product. Suppose the sum
`τ` of its five largest eigenvalues counted with multiplicity is at least
`1429/100`. Keep the cap-preserving top-five truncation and factor it into a
single complex trilinear contraction, padding to five modes. Its three
marginals `H_s` have trace `τ`. Fix one slot `i` minimizing
`h_s = ||H_s − mI||_F²`, with `m = τ/5`, resolving ties before choosing
directions. Use this slot's one complex-linear pencil `P` with
`||P(w)||_op ≤ ||w||₂`. Put `A = 71/500`, `a = 3 − m`,
`y = sqrt(4h_i/5)`, and `Δ = h_j + h_k − 2h_i ≥ 0`.
The latitude uses the actual `m`.

For unit `w`, put `T = ||P(w)||_F²` and
`F = (T − 2)² + 2 − tr[(P(w)*P(w))²]`, where `*` denotes the adjoint.
The inherited trace and Haar identities give `0 ≤ a ≤ A`, `0 ≤ y ≤ 4A`,
`T ≥ m − y`, and
`25 E F = (50/3)a² − (25/24)y² − (5/6)Δ ≤ B(y) − (5/6)Δ`,
where `B(y) = (25/24)((4A)² − y²)`.

Use the inherited Chern crossing at the squared mark `u = 65441/200000`.
Delete one occurrence of `u` at its marked direction, including at a tie.
The residual squares satisfy `1 ≥ r1 ≥ r2 ≥ r3 ≥ f ≥ 0` with sum `2+R`.
Write `T = 3 − A − y + z` with `z ≥ 0`, and
`R = 1 − A − y − u + z`. Packing gives the top-pair deficit cap
`2 − r1 − r2 ≤ 13/200` on the surviving domain. When a comparison uses
witnesses, the perpendicular trace and forbidden-band guards give two
orthogonal rank-drop directions in the same perpendicular coefficient
space. The paired compressions and their adjoints use the full complex
two-coefficient operator-norm cap in matching singular frames. The erased
marked squared norm is at least `q = min(u, R − f)`. The witness block
deficit is bounded above by the full top-three witness deficit. These
geometric reductions and the Haar comparison inequalities underlie the
replayed rational bounds.

## Factored marked comparison

Write `d = 2−r1−r2`, `W = R−f`, `b = (1−r1)(1−r2)`, and `r3 = W+d`.
For the reciprocal weight `k`, put `P₀ = (2+k)u` and `J = 2+k(1+2u)`.
With `e4` the fourth elementary symmetric polynomial of the five marked
squares, the inherited identity is

```text
F+k e4 = P₀ R + J fW + 2d(1−W−d)
         + k d [(u+f)(1−W−d)−uf+uf(2−W−d)]
         + b [2+k((u+f)(W+d)+uf)].
```

The first-order floor uses `p = u(1−d+b)(W+d)` and
`β = 1/max(u,R+d)`. A cell on the small sign bounds `R` above by
`min(u,R_h)`, where `R_h` is the directed upper bound from the projected
box. A cell on the large sign uses `R_h`. The bound requires a positive
incidence floor for `d` and a derivative lower bound that covers the loss
from the first-order term and the radical tangent. The comparator retains
the resulting affine line and its slope when it raises the marked floor
at the left z face. The R411 rebuild enables this comparison on
`R ≤ u`. The R413 rebuild enables it on both signs.

## Closed faces

The signed seam is `z_*(y) = y + 2u + A − 1`. Thus `R−u = z−z_*(y)`,
and both roots contain equality with `q = u−f`. Saturation on the larger
branch begins at `z = z_*(y)+f`, equivalently `R = u+f`.
The verifier independently reconstructs both projected roots and the
high-`f` packing and top-pair guards, rebuilds the complete closed binary
partitions, checks both `f=0` faces and sweeps the moving signed seam.
It clips the fixed-y signed roots at all eight endpoints and checks both
incident covers at each of the six interior joins. It checks the clipped
saturation diagonal on both slab ends and tests the erasure on either
side. The full projected-box coverage includes every interior slice of
that diagonal. The cutoff is `41/250`, with positive high-`f` packing
reserve after the exact debit `1/100000`.

## Reproduction

Copy the directory and run these commands inside it with Python 3.10 or
newer and assertions enabled.

```sh
set -o pipefail
python3 -IBS verify.py | cmp - replay.json
```

The program uses exact fractions and directed integer square roots.
`panels.json` supplies the five R412 tree address lists, phase inputs, and
arithmetic hashes. The two factored trees are discovered by splitting
each undecided closed box until its exact comparison passes. They use
the largest certified R412 phase input at or below the erasure grid
point, with a zero phase contribution when no such input exists.
`provenance.json` supplies the independently archived ledger and phase
hashes, the source digests, and the original terminal receipts.

At each leaf the verifier recomputes the comparison and the two
active-interval endpoint reserves whenever it uses mixed exchange. A
signed pair requires a positive affine side and a positive squared
excess, recorded separately. The affine-side floor alone gives no bound
on the radical-subtracted reserve. The verifier recomputes the phase
certificates and matches their hashes. The standalone run reads its
relative inputs beside the entry point.

## Limits

The exact arithmetic verification covers `[197/800, 31/125]` under
the stated analytic reductions. The predecessor chain supplies
`[0, 197/800]`, yielding the joined lower exclusion `[0, 31/125]`.
Frontier maximality and the whole-latitude trial `1429/100` remain open.
