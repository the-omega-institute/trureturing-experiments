# Chapter 39 exact lower-panel verifier

The lower verifiers cover nineteen closed slabs at trial `1429/100`. Their
union is `[197/800, 507/2000]`. The R415 continuation starts at
`31/125`, R417 at `249/1000`, and R418 at `997/4000`. Each slab
covers every admissible marked trace surplus and fifth square on both
signed branches.

| Source | Closed latitude | Leaves (R ≤ u) | Leaves (R ≥ u) |
| --- | --- | ---: | ---: |
| R407 | `[197/800, 493/2000]` | 419 | 28 |
| R408 west | `[493/2000, 987/4000]` | 586 | 28 |
| R408 east | `[987/4000, 247/1000]` | 1121 | 31 |
| R409 | `[247/1000, 2471/10000]` | 1429 | 29 |
| R410 | `[2471/10000, 4943/20000]` | 1808 | 29 |
| R411 portable rebuild | `[4943/20000, 99/400]` | 300 | 29 |
| R413 portable rebuild | `[99/400, 31/125]` | 480 | 28 |
| R415 first | `[31/125, 497/2000]` | 528 | 26 |
| R415 second | `[497/2000, 199/800]` | 558 | 23 |
| R415 third | `[199/800, 249/1000]` | 895 | 22 |
| R417 first | `[249/1000, 2491/10000]` | 815 | 22 |
| R417 second | `[2491/10000, 623/2500]` | 1131 | 21 |
| R417 third | `[623/2500, 997/4000]` | 1154 | 21 |
| R418 first | `[997/4000, 1/4]` | 137 | 82 |
| R418 second | `[1/4, 251/1000]` | 142 | 177 |
| R418 third | `[251/1000, 63/250]` | 351 | 278 |
| R418 fourth | `[63/250, 101/400]` | 208 | 190 |
| R418 fifth | `[101/400, 253/1000]` | 368 | 247 |
| R419 | `[253/1000, 507/2000]` | 358 | 364 |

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

Use the inherited Chern crossing at the prescribed squared mark `u`.
Through R417 the mark is `65441/200000`. Delete one occurrence of `u` at its marked direction, including at a tie.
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

### R415 continuation

Retain the factored comparison on both signs. In the principal-minor
combination, use the L² norm of an entry of `P(v)` over uniform unit
`v` in the four-dimensional perpendicular coefficient space. The full
complex entry cap gives
`||c55||₂ ≤ sqrt(1−f)/2` and
`||c11/sqrt(r1)+c22/sqrt(r2)||₂ ≤ sqrt(d/(2(1−d)))`.
The latter follows by Cauchy–Schwarz from the individual entry caps and
`r1,r2 ≥ 1−d`. Thus the principal-minor cross loss is at most
`p sqrt(fd) sqrt(2(1−f)/(1−d))/(u+R+d)`. The packing guard
`d ≤ 13/200` allows the factor `3/2` in the loss and in its tangent
in `d`.

For the additional fourth-minor derivative contribution, let `b_ij`
be the squared Euclidean norm of the four perpendicular coefficients of
entry `ij`, and put `n_ij = b_ij + b_ji` and
`N_i = Σ_{j≠i} n_ij`. Here `b_ij` is four times the squared
perpendicular L² norm above. For each off-diagonal pair `ij`,
the two corresponding minor derivatives contribute `n_ij` times the
product of the three squares at the other positions. The pairs
`13, 23, 34` pay `r2 r3 f (N3 − n35)` and the pairs
`14, 24, 34` pay `r2 u f (N4 − n45)`. The shared pair `34`
pays both because `u+r3 ≤ r1`, which follows from the checked bound
`u+Rmax+U ≤ 1−U` for the top-pair deficit cap `U` and the slab
bound `Rmax`. These pairs are disjoint from the principal minors and
the pairs incident to position five.

Taking the two physical marginal traces on the matching singular
vectors and using `x_i+b_ii ≤ 1` gives
`N_i ≥ 2m−2−2 sqrt(y²+2Δ/5)`. With `n_i5 ≤ 2` and
`sqrt(y²+2Δ/5) ≤ y+Δ/(5y)`, this gives
`N_i−n_i5 ≥ 2(1−A−y)−2Δ/(5y)`. On a cell
`[ell,h] × [z_l,z_h] × [f_l,f_h]`, put `r = 1−A−h−u`.
The existing Haar weight `5k` gives the extra affine contribution
`5k(1−U) f_l · 2(1−A−h) · (u+r+z−f_h)`. Debit at most
`2k f_coarse (u+Rmax+U) Δ/ell` against the common spread
budget in the atom and cofactor tests, where `f_coarse` is the
projected packing cutoff.

## Closed faces

The signed seam is `z_*(y) = y + 2u + A − 1`. Thus `R−u = z−z_*(y)`,
and both roots contain equality with `q = u−f`. Saturation on the larger
branch begins at `z = z_*(y)+f`, equivalently `R = u+f`.
The verifier independently reconstructs both projected roots and the
high-`f` packing and top-pair guards, rebuilds the complete closed binary
partitions, checks both `f=0` faces and sweeps the moving signed seam.
It clips the fixed-y signed roots at every slab endpoint and checks both
incident covers at each join, including the R413–R415 join at `31/125`.
It checks the clipped saturation diagonal on both slab ends and tests the erasure on either
side. The full projected-box coverage includes every interior slice of
that diagonal. The projected cutoff through R417 is `41/250`, with
positive high-`f` packing reserve after the exact debit `1/100000`.

## Reproduction

Copy the directory and run these commands inside it with Python 3.10 or
newer and assertions enabled.

```sh
set -o pipefail
python3 -IBS verify.py | cmp - replay.json
python3 -IBS verify.py --r415
python3 -IBS verify.py --r417
python3 -IBS verify-r418-r419.py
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

The `--r415` replay uses the same canonical comparators, arithmetic,
phase input pool and geometry checks. It rebuilds the R413 cover for
the first join and all three R415 trees from both signed roots. It
recertifies each phase input used by those trees and compares the R415
ledger and phase hashes with the receipt values in `r415.json`. The
2,052 new leaves have minimum floored scalar reserve or affine side
`123620/10^12` and minimum floored signed squared excess
`56231/10^12`. The R415 phase audit covers 377 signed and three
legacy inputs. Its largest directed signed ceiling is
`−37787/10^12`. The replay checks one matched mixed-exchange cell per
subpanel, including the missed comparisons with the R413 bound and
the first cell with the certified phase floor suppressed.

The `--r417` replay uses the R415 comparator and the same R412 seeds.
It rebuilds the last R415 slab and the three R417 slabs, checking both
incident covers at `249/1000` and at the two internal joins. It checks
the right endpoint at `997/4000` and recertifies the used phase inputs.
`r417.json` records the new ledger hashes, per-slab phase audits and
matched controls from the independently replayed R417 proof input
(SHA-256 `ee8686c0a11ab05767d4ad609b52e3309b20652a5da8b6a6f9dbfea897b22429`).
The 3,164 new leaves give minimum floored scalar reserve or affine side
`403203/10^12` and minimum floored signed squared excess `5030/10^12`.
At one matched terminal cell per slab the comparison fails when the phase
contribution is suppressed. The replay also verifies a separate direct
phase bound that repairs one cell on the broader slab
`[2491/10000, 997/4000]`. The three-slab proof uses the inherited seeds.

## R418 and R419 continuation

`verify-r418-r419.py` reads the exact schedules in `r418.json` and
`r419.json`. It regenerates the R417 receipt and its final signed face
from the existing verifier and files in this directory. It then rebuilds
both signed trees for each of the six new slabs. It verifies the high-`f` packing guard, the closed `f=0` faces,
the moving equality seam and the saturation diagonal. The first two R418
slabs have projected cutoff `33/200`. The other four new slabs have cutoff
`41/250`.

At a fixed latitude each incident slab uses its own squared mark under
the strict count reserves `1−A−A/u` and `1+A−A/u`. The pencil and least-spread
slot stay fixed. The two marked directions can differ. The verifier sweeps
each incident signed cover using its own seam `z_* = y+2u+A−1`, checking
both face hashes at each join and the final closed face at `507/2000`.

| Join latitude | Left mark | Right mark | Left seam | Right seam |
| --- | --- | --- | --- | --- |
| `997/4000` | `65441/200000` | `81/250` | `2283/50000` | `157/4000` |
| `1/4` | `81/250` | `323/1000` | `1/25` | `19/500` |
| `251/1000` | `323/1000` | `323/1000` | `39/1000` | `39/1000` |
| `63/250` | `323/1000` | `129/400` | `1/25` | `39/1000` |
| `101/400` | `129/400` | `129/400` | `79/2000` | `79/2000` |
| `253/1000` | `129/400` | `161/500` | `1/25` | `39/1000` |

The five R418 slabs use the largest certified R412 seed at or below the
directed `1/50000` grid point, with the erasure-only fallback. R419 uses the
maximum of that floor and `43938257/250000000` when the directed floor reaches
`161/500`. The verifier recertifies the direct phase proof and checks
the matched finer cell inside its accepted leaf with both floors.

The six new ledgers have 2,902 terminal leaves. The minimum floored
scalar reserve or affine side is `313249/10^12`, and the minimum floored
signed squared excess is `2477/10^12`.

## Limits

The exact arithmetic verification covers `[197/800, 507/2000]` under
the stated analytic reductions. The predecessor chain supplies
`[0, 197/800]`, yielding the joined lower exclusion `[0, 507/2000]`.
Frontier maximality and whole-latitude exclusion at trial `1429/100`
remain open.
