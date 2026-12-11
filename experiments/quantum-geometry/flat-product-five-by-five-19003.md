# Full-cost exclusions at the inclusive threshold 19.003

Consider any real symmetric positive semidefinite Gram matrix on
`R^5 ⊗ R^5` with the quadratic cap `(a⊗b)^T G(a⊗b) ≤ ||a||² ||b||²`
for all real product vectors. The objective sums its five largest raw
eigenvalues with multiplicity and zero padding. At the inclusive threshold
`19003/1000`, the combined cover excludes **160,033** full-cost boxes and
leaves **51,658** closed boxes, all of the original-probe-1 family.
The threshold remains open. The attained lower value is 19 and the strict
global upper bound is `76013/4000` (19.00325).
[Accepted experiment #3000](https://github.com/the-omega-institute/trureturing-experiments/pull/3000)

## Sufficient exclusion test

Use the leading-five contractive pencil, common collision SVD frame,
rank-two skew branch and #2722/R107 contraction completion from the
rational-cover note. For a candidate at the target, the R101 strict
fifth-value floor is `λ₅ > 3 + h + c₀`. In that frame write

```text
P = diag(p1,p2,√(1−r),√t,√t),  W = H+K,  Hᵀ=H, Kᵀ=−K
J = {1,2}, i = 3, B = {4,5}, E = {i} ∪ B
s² = 4−λ₁ > 0,  h = 3/1000+3s²,  c₀ = 43/2000,  d = 1−t,  k = 2t−r
D = 2−p1²−p2²,  Q = k−h−c₀,  q = ||P||²_F = 3+k−D
0 < t < r < 1−t,  0 ≤ D < Q ≤ t
F = √(dr)−√(t(1−r))−(r−t),  ε = F−h
ℓ = 2−||K||²_F < 2,  KᵀK = (1−ℓ/2) UUᵀ,  UᵀU = I₂
```

The common real contraction `L` satisfies
`2H_jk=a_jk L_jk+a_kj L_kj` with `a_jk=√((1−p_j)(1+p_k))`.
Put `a=L_Bi`, `b=(L_iB)ᵀ` and
`m_b=F(2−||a||²−||b||²)/2+√(dr)||a−b||²/2`, with `m_b/F<1`.
In a deficit band with upper bound `u` for `D`, the gap in the
completion weights on each J–B edge is at least
`M(u)=(√((1−u)t)−√(u(1−t)))(1−√t−√(u(1−t)))`.
Indeed `1−p_j² ≤ D ≤ u` bounds both factors, and the checker guards
their positivity. This pays for the band-specific cost
`v=M(u)(||L_BJ||²_F+||L_JB||²_F)/2`. The common-frame
energy estimate gives `x+v+m_b+ℓ ≤ ε ≤ ε_hi`, where
`x=q+||W||²_F−7−h ≥ 0` and `ε_hi=F_hi−h_lo` uses the guarded
monotonicity of `F`.

Let `T=Σ_{j∈J}p_j H_jj`, `τ=tr(P_E UUᵀ)` and `c²=||H_EJ||²_F`.
The averaged contraction minor and two Cauchy–Schwarz bounds give
`T² ≤ D(1−D/2)(ℓ+(1−ℓ/2)τ−c²)`. If `L_ℓ ≥ ℓ` and
`M_e ≥ τ−c²`, the bracket has outward upper bound
`E₀=L_ℓ+(1−L_ℓ/2)M_e` for `L_ℓ<2`, by `τ≤2).
The two-slice coefficient compression gives
`|⟨P,W⟩_F|² ≤ (Q−D)(||W||²_F−3−h−c₀)`. The cost-band
outward form is `(Q_hi−D)(A+D)`. Expanding at a reference
`D₀` yields the affine upper bound `R+b₀(D₀−D)` on covariance,
with `R≥√((Q_hi−D₀)(A+D₀))>0` and
`b₀=(A−Q_hi+2D₀)/(2R)>0`. Maximizing the sum with the
trace bound uses the R117 support inequality. On a band starting at
`D_lo`, the alternative `√(D E₀)−b₀D` decreases for
`D≥D_lo` when `4b₀²D_lo≥E₀`.

For the tail form `Z=(n')ᵀH_BB n'` in the unit direction
perpendicular to `a+b` in B, the energy identity
`||H||²_F=5−q+h+x+ℓ` and the exact star debit give
`Z²≥B₀+x+m_b+ℓ` with the inherited lower radicand `B₀`.
The checker retains `C=max(0,total_floor−v_bar)≤m_b+ℓ`.
On the guarded branch `0<B₀+C+x≤d_hi`, the tail term
`√t_lo √(B₀+C+x)` grows in `x` at least as quickly as the
covariance upper bound if `Q_hi d_hi≤t_lo (1−k−c₀)_lo` with
`(1−k−c₀)_lo>0`. This follows by rationalizing the two square-root
increments. The checker evaluates that gap at `x=0` and includes
the inherited centre debit. A strictly positive lower bound from
either guarded gap excludes the physical candidate. The full inverse
metric, leakage, tail debits and scalar guards are specified in the
pinned checker lineage and original derivations.
The input bundle includes both derivations as `projection/proof.md` and
`untouched/proof.md`.

## Exact covers

Intersect the closed deficit bands with breakpoints `0,1/50,7/200,Q`
with the physical range `0≤D<Q`. Use the cap
`min(Q_hi, upper breakpoint)` and `Q_hi` on the last band.
Split the total cost at `(0,1/2,3/4,7/8,15/16,31/32,1) ε_hi`.
For each total-cost band `[a,b]`, add any slack up to `b` to a
coordinate of a physical triple `(v,m_b,ℓ)`. The resulting point
lies on the upper simplex and dominates the original triple.
The integer quaternary midpoint addresses cover that closed simplex.
Prefix-freeness and the complete quaternary Kraft sum prove coverage
including common edges. The verifier uses coordinate maxima as upper
costs and `a` as the lower total. All square roots are rounded
outward on the `10^-18` rational grid.

| Cumulative step | New full-cost boxes | Closed residual boxes |
|---|---:|---:|
| Registered cover through R117 | 157,618 cumulative | 54,073 |
| R118 projection on original-probe-1 | 1,024 | 53,049 |
| R119 completion of the previously untouched family | 796 | 52,253 |
| Reduced-probe overlay | 512 | 51,741 |
| Largest residual cells | 83 | 51,658 |

The first overlay checks 170,766 cost triangles with minimum margin
between `33317/10^12` and `33318/10^12`. The second checks 92,895
with minimum between `421268/10^12` and `421269/10^12`.
Both clear the strict floor `1/10^12`. The second overlay fills the
entire tagged untouched complement of the R117 refinement within
its 377 R116 parents. Each overlay selects whole residual cells
of its own family without new outer subdivision. The registered
partition has disjoint interiors. Its earlier numerical exclusions
include the completed outward-directed binary64 R116 certificate and
2,000 Fraction spot checks. The floating-point screens for the new
overlays proposed covers. The Fraction checks certify them.

The endpoints have denominator `838860800000`, in order
`(s_lo,s_hi,t_lo,t_hi,r_lo,r_hi)`. The final excluded fraction of root
coordinate volume is `1099511601947/1099511627776`. The final residual
fraction is `25829/1099511627776`.
The unresolved set under the full-cost cover is the union of the
closed residual boxes with all certified closed exclusions removed.
Inherited physical guards and branch-only exclusions further restrict
it. The R114 and R115 branch-only results contribute zero additional
full-cost volume. These fractions measure scalar coordinate geometry.
The first-band pure-mismatch test on the grid-width-one microbox in
R116 row 2213 gives an exact negative sufficient margin. Physical
feasibility there remains unresolved.

## The 512- and 83-cell overlays

The 512-cell overlay uses the same three deficit bands and six total-cost
bands. It checks 9,216 complete covers and 62,370 exact triangles. Its
minimum margin is bracketed by `[17165,17166]/10^12`. Its post-overlay
residual is an ordered byte-for-byte deletion from the R120 tagged rows.

R122 selects every maximum-volume cell in that residual. There are 83.
Each has 64 times the integer volume of every other residual cell. Their
lower (s) endpoints exceed the upper (s) endpoints of all 512 prior
overlay cells. The checker recloses the original whole cells. It checks
both closed halves of an internal (r)-midpoint split on row 21038.

The R122 proof uses the same physical mismatch (m_b) and ε in both cuts.
For each scalar subbox, choose (f) from the thousandth grid and certify
that choice directly. On (m_b ≥ fε), R121 gives the necessary inequality

```text
p_B T_tail <= T_ctr + sqrt(Q (1 - h - 2 c_0 + nu R)),
R = epsilon - m_b <= (1-f) epsilon_hi,  c_0 = 43/2000.
```

Intersect the original product enclosure of (F) with its directed
corners when the radical bounds certify ∂r F ≥ 0 and ∂t F ≤ 0.
Also intersect the upper enclosure of (m_b/F) with
`ε_hi/(ε_hi+h_lo)`, using (m_b ≤ ε = F-h).
The 84 high-branch checks give a minimum bracket
`[1020364,1020365]/10^12`.

On (m_b ≤ fε), use the R119 exact sufficient margin in each of the three
deficit bands and ten total-cost bands. Their breakpoints are
`(0,1/2,3/4,13/16,7/8,29/32,15/16,61/64,31/32,63/64,1) ε_hi`.
For a total-cost band `[A,B]`, add slack to (v) alone to reach total
(B), preserving (m_b). The resulting point lies on the closed
simplex at total (B), clipped by (m_b ≤ c = fε_hi).
If (c < B), split the quadrilateral with cyclic vertices
`(B,0,0), (B-c,c,0), (0,c,B-c), (0,0,B)` along its first-to-third
diagonal. Each root triangle has a complete quaternary midpoint cover.
A terminal triangle's coordinate maxima bound the original costs from
above and (A) remains a lower bound on the original total cost.
The 53,772 terminal triangles give a minimum bracket
`[327330,327331]/10^12`, above the strict `1/10^12` floor.
Both cuts cover the equality face (m_b=fε).

Each overlay moves leaves from the authenticated residual into the
exclusion union. The residual boxes are closed as coordinate boxes.
The still-unresolved part is their union with the closed exclusion
union removed, intersected with the inherited physical guards.
The complete derivations are in the overlay input directories
`reduced/proof.md`, `boost/proof.md` and `largest/proof.md`.

## Replay

Use Python 3.11 or newer on a system with the multiprocessing fork
start method. Run the following in a POSIX shell from the repository
root with both replay directories present. The two archives contain the
byte-pinned inputs for the registered checker and the two additional
overlays. Run the block as a script so a failed checksum terminates it
before extraction.

```sh
set -eu
replay="$PWD/experiments/quantum-geometry/replay/flat-product-five-by-five-19003"
scratch=$(mktemp -d)
mkdir "$scratch/core" "$scratch/overlays" "$scratch/work"
(cd "$replay/bundle" && sha256sum --check SHA256SUMS)
tar -xzf "$replay/bundle/core-inputs.tar.gz" -C "$scratch/core"
tar -xzf "$replay/bundle/overlay-inputs.tar.gz" -C "$scratch/overlays"
python3 -IBS "$replay/replay.py" --inputs "$scratch/core" --overlay-inputs "$scratch/overlays" --scratch "$scratch/work" --workers 16
```

The relocation manifest gives bundle member names, byte lengths, SHA-256
digests and the dependency graph. In this mode the entry point verifies
those bytes before it runs the historical overlays and passes the
relocated geometry paths to the existing R117 replay. The child ignores
Python environment variables and keeps its script-directory imports.
Use both absolute input paths as shown for the merged #3044 partition.
Omitting `--overlay-inputs` stops after R119 when using the relocated
core inputs. The checker can read the historical input layout when
invoked without `--inputs`.

The command reruns the exact verifiers, compares their reports and
ordered residual rows to the originals, and streams the verified R117
partition. It checks the registered and intermediate R118 digests,
the ancestry keys, and byte equality of the final residual with
the original-probe-1 subsequence. The two additional overlays recompute
both row subtractions and replay the certificates from the portable
inputs. The output records exact volumes
and canonical SHA-256 digests. The global `76013/4000` replay is
available separately in #3000.

## R124 and R125 balanced-contraction extension

With the same extracted inputs, add `--balanced` to the replay command
above. The original invocation reports the merged #3044 partition.
The extension transfers serial 53326 from R115 parent 7365 and a
closed 48-leaf slab from R115 parent 5945. The successive counts are
160,034 excluded and 51,657 residual, then **160,082 excluded and
51,609 residual**. The final residual coordinate volume is
`51609/17592186044416`.

The checker verifies the original leaf ancestry, both ordered
subtractions and 1,000 closed cost-band triples for each of the two regions.
The open-threshold limitation and the separate global bound stated
above still apply. See the [balanced-contraction derivation](replay/flat-product-five-by-five-19003/balanced-proof.md).
