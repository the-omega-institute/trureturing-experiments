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

## R129 full-parent extension

Use `--full-parents` in the replay command above. The replay certifies
1,000 closed cost-band triples for each full closed R115 parent using the
existing coordinate trace bound and physical premises.
See the [balanced-contraction derivation](replay/flat-product-five-by-five-19003/balanced-proof.md).

| R115 parent | Closed integer endpoints in `s-,s+,t-,t+,r-,r+` order | R116 excluded | #3063 excluded | Newly excluded | Minimum margin bracket in units of `10^-12` |
| ---: | --- | ---: | ---: | ---: | --- |
| 5945 | 41779200000, 41881600000, 112230400000, 112435200000, 136704000000, 136806400000 | 3 | 48 | 13 | [62843396425, 62843396426] |
| 7365 | 43417600000, 43520000000, 111001600000, 111206400000, 136704000000, 136806400000 | 17 | 1 | 31 | [66230859115, 66230859116] |

The authenticated cyclic `r,s,t,r,s,t` terminal addresses cover all 64
depth-six positions of each parent, including the coarser R116 exclusions.
The checker transfers the 44 residual leaves in their existing row order
and verifies that their interiors are disjoint from all 49 #3063 leaves.
Closed boundary contacts are allowed. The partition has 211,691 leaves,
with 160,126 excluded and 51,565 residual. Its residual fraction of the
coordinate root is `51565/2199023255552`. The global inclusive threshold
remains open.

## Principal-angle family and row 901

Use `--principal-angle-family` with the same relocated core and overlay
inputs. This runs the two full-parent covariance certificates, then applies
the previously certified R126, R127 and R128 transfers in order. It checks
row 901 and parent 1014 with separate exact certificates. The selection
hashes refer to whole tagged R116 leaves in their original order. The
replay checks that the closed regions for the new transfers, the two full
parents and the three rectangles have strictly positive pairwise gaps.
Within parent 1014 and against earlier exclusions, leaves may share
boundaries and have disjoint interiors.

Parent 1014 has endpoints
`[39321600000,39424000000,113459200000,113664000000,135884800000,135987200000]`
on the existing grid. One of its 64 depth-six leaf positions is already
excluded by R116. The other 63 leaves transfer to the principal-angle
pass. Its 1,000 closed cost bands have minimum positive margin in
`[58639940292,58639940293]/10^12` at zero-based band `(0,5,0)`.

Use the same real leading-five collision frame, all-real-product cap,
rank-two skew representation, common completion, weighted R120 budget,
and strict R101 lower Frobenius compression as in the
[balanced-contraction derivation](replay/flat-product-five-by-five-19003/balanced-proof.md).
In the notation of that proof, compression of
`S = I - H² - KᵀK ⪰ 0` to the skew plane U gives
`||HU||op ≤ sqrt(ell/2)`. Diagonalize `U_Eᵀ U_E` with eigenvalues
`x_1,x_2` and set `tau=x_1+x_2`. The J parts of the rotated columns are
orthogonal and have lengths `sqrt(1-x_i)`. For their unit directions
`j_i`, the E part of each column gives
`(g sqrt(x_i)-sqrt(ell/2))_+ ≤ ||H_EJ j_i|| sqrt(1-x_i)`,
where `g ≤ σ_min(H_EE)` and `y=||H_EJ||F`. Jensen's inequality for the
nonnegative convex function
`(g sqrt(x)-sqrt(ell/2))_+²/(1-x)` gives
`g sqrt(tau) ≤ sqrt(ell) + y sqrt(1-tau/2)`. Convexity follows from the
product of its nonnegative, nondecreasing convex numerator and
`1/(1-x)`. If any `x_i=1`, the column bound gives `g ≤ sqrt(ell/2)`
and the claim follows from `tau ≤ 2`.

The averaged coordinate minors give `H_jj² ≤ d_j(S_jj+H_jj²)`
for `d_j=1-p_j²`. Weighted Cauchy–Schwarz and
`sum(d_j²) ≥ D²/2` over J give the retained trace bound
`|T_J|² ≤ (D-D²/2)[ell+(1-ell/2)tau-y²-2H_12²]`.
In each closed band the verifier solves the principal-angle quadratic,
clips the bound at 2, and optionally tightens the trace bound with Young's
inequality. With outward caps `a ≥ sqrt(ell)`, `Y ≥ y`, pick
`eta=Y/a` when both are positive, `A=(1+eta)a²`, `B=1+1/eta`.
Young gives `tau ≤ (A+Bv)/(g²+Bv/2)` for `v=y²`. If
`B(g²-A/2) ≥ (g²+BY²/2)²`, that bound minus `v` is increasing
on `[0,Y²]`, so the verifier may evaluate it at `Y²`. The positive
band margins are the outward lower bound for `|T_E|` minus the upper
bounds for `|T_J|` and `|C|`, contradicting `T_E=C-T_J`. The cost bands
cover the entire feasible ranges of `D`, `m_b/epsilon` and `ell`,
including endpoints.

Row 901 has R115 parent 240, empty R117 address and endpoints
`[38092800000,38118400000,130662400000,130713600000,156748800000,156774400000]`.
For this cell use the same frame and scalar guards with the weaker R124
budget `x0+ell+mu_B V_B/2+mu_i V_i/2+S_R+S_C ≤ epsilon-m_b`
and the lower compression `Gamma_2 ⪰ (3+h+c0)I`. With
`Q0=94101/1000000`, `A0=427443/500000`, `X0=99/1000` and
`B0=A0-Q0`, the check bounds the compression product by
`Q0 A0-B0 D`, gives `|T_J|² ≤ D X0`, and verifies
`|T_E| > 773/2500`. Cauchy–Schwarz bounds the sum of the first two
square-root caps by `sqrt(Q0 A0 (1+X0/B0)) < 302/1000`.
The determinant of `Gamma_2-(3+h+c0)I` is therefore strictly less
than `-81/1562500`. The argument covers all costs uniformly.

The ordered replay retains 211,691 total leaves and reports
177,416 excluded and 34,275 residual. The residual coordinate volume
is `34275/17592186044416` and its fraction of the coordinate root is
`34275/2199023255552`. The inclusive global threshold `19003/1000`
remains open.

## Upper Frobenius compression on parent 121

Use `--upper-frobenius-parent121` with the same relocated inputs to
replay the principal-angle candidate and then transfer three whole leaves.
The inclusive threshold is `19003/1000`. The input is a real PSD Gram on
`R^5 ⊗ R^5` with unit cap on all real unit product vectors. The score is
the sum of the leading five raw eigenvalues with multiplicities and zero
padding. Use the common real collision frame above for orthonormal
coefficient directions P and W, the contraction L for H, and
`KᵀK=(1-ell/2)UUᵀ` with `UᵀU=I_2` and `0≤ell<2`.
Write `Lambda=4-s²=lambda_1`, `h=3/1000+3s²`, `k=2t-r`,
`q=3+k-D`, `w2=||W||_F²`, and `C=tr(PH)`. The ordinary coefficient
trace estimate gives `x0=q+w2-7-h≥0`. The restriction of the
coefficient Gram to the two orthonormal directions has diagonal
`(q,w2)` and off-diagonal C, and is bounded above by `Lambda I`.

Parent 121 has integer endpoints
`[37785600000,37888000000,121241600000,121446400000,144076800000,144179200000]`
on the same grid. Under the relaxed assumption
`Gamma_2 ⪯ (Lambda+1/1000)I`, the diagonal and determinant give
`0≤D≤B_+` and `C²≤(A_++D)(B_+-D)`, using `x0≥0`, where
`A_+=1-k_lo-s_lo²+1/1000=7396936483/8388608000` and
`B_+=k_hi-h_lo-s_lo²+1/1000=225825571/2097152000`.
The product is decreasing on this interval because `A_+>B_+`.

The common completion yields the bound
`x0+ell+mu_i V_i/2+mu_B V_B/2+S_R+S_C≤R=epsilon-m_b`.
To derive it, expand the off-diagonal entries of H. For each j,k,
the coefficient of `L_jk²` in `2H_jk²` is `rho_j+gamma_k+g_jk/2`
after recording the square correction
`-sqrt(d_j d_k)(L_jk-L_kj)²/2`, where
`g_jk=(sqrt(d_j d_k)-p_j p_k)(1-sqrt(d_j d_k)-p_j p_k)`.
The weighted sum including the diagonal is `5-q-S_R-S_C`.
The i,B corrections give `F-m_b`, the B,B correction is zero,
and the J,J correction is nonpositive when `D<1`. The J,i and J,B
corrections are at most `-mu_i` and `-mu_B` respectively in the
directed coefficient corrections `g_jk). For J,i the needed endpoint
monotonicity follows from the increase of
`sqrt(1-r) sqrt(1-v)+sqrt(rv)` on `0≤v≤u<r`, where u is the upper
endpoint of the deficit band. Substituting
`||H||_F²=5-q+h+x0+ell` gives the shared budget.

The verifier covers D and `f=m_b/epsilon` with ten equal closed bands
each in `[0,B_+]` and `[0,1]`. It uses
`R_+=(1-f_lo)epsilon_hi`,
`m_+=f_hi epsilon_hi/(epsilon_hi+h_lo)` and
`z_+²=f_hi epsilon_hi/(2sqrt(dr)_lo)`, with
`epsilon_hi=17313999979373/16384000000000000`. It checks endpoint
monotonicity of F, positivity of `epsilon` and the penalty factors,
and the tail bounds by the balanced row and column argument.
In the B basis with n along `(L_Bi+(L_iB)ᵀ)/2`, it subtracts
`m_+ + z_+² + R_+ max(1/mu_B,1/(2rho_B),1/(2gamma_B))` from 1
to bound `L_n'n'²` below by `T_0`. Mixed row and column defects
give the error `e_s` on `|L_ii+L_nn|` and the (n,n') entry of
the symmetric B block of L. The trace floor is
`b_lo sqrt(T_0)-Delta_hi sqrt(m_+)-b_hi e_s`. The lower bound g
for the least singular value of `H_EE` uses the smaller of the
(i,n) block bound and the n' diagonal bound, less the coupling norm.

The completion gives `y²≤G(R-ell)` for `y=||H_EJ||_F` and
`G=max((1-j_*p_i)/mu_i,(1-j_*p_B)/mu_B)`, with
`j_* = sqrt(1-u)`. Averaging the two product-cap signs gives
`||HU||_F²≤ell`. The triangle inequality and shared budget yield
`tau=||U_E||_F²≤(1+G)R/g²`. The coordinate minors then yield
`|T_J|²≤D R_+ (1+(1+G)/g²)`. The resulting upper bounds for
`|T_J|` and `|C|` sum to less than the retained trace floor,
since `T_E=C-T_J` and all 100 outward band margins exceed
`1/200`. The minimum bracket is `[6685641849,6685641850]/10^12`
at zero-based band `(0,9)`.

Parent 1014 uses the strict lower compression at `3+h+c0`,
`c0=43/2000`, with a skew-cost band and the sharpened angle
constraint. Parent 121 uses the relaxed upper compression and the
coarser shared-budget estimate for tau and the trace. The lower
compression, the signed quartic cap, the extra R127 skew debit and
the sharpened principal-angle estimate are dispensable for this
parent. For comparison the unrelaxed upper shifted-diagonal product
exceeds the lower one by
`(Lambda-3-h-c0)(c0-s²-x0)`. Both factors are positive here since
`x0≤epsilon`. Adding the upper shift of `1/1000` further increases
the upper product under the inherited upper compression.

The replay matches tags 531, 532 and 546 to the unchanged R116
ancestry at addresses `100010`, `100110` and `110100`. It checks
that their interiors are disjoint from every other incoming leaf and that
the retained rows preserve their original order. The transfer moves
coordinate volume `3/17592186044416` and leaves 177,419 excluded
and 34,272 residual. The residual volume is
`34272/17592186044416` and its root fraction is
`34272/2199023255552`. The inclusive global threshold remains open.

### R133 boundary neighbor and upper Frobenius composition

Run the replay with `--boundary-plus-parent121` and the same pinned core and
overlay inputs. This mode starts from the principal-angle candidate, transfers
parent 121's three surviving leaves, and transfers boundary tag (8390, "") from
parent 1013. The [boundary proof](replay/flat-product-five-by-five-19003/boundary-neighbor-proof.md)
and directed arithmetic cover the full closed leaf. Tag 8391 was transferred by
the principal-angle pass. Its shared face with 8390 has zero volume.

The ordered replay removes tags 531, 532, 546 and 8390 exactly once. It retains
34271 leaves and records 177420 excluded leaves in the 211691-leaf partition.
The residual coordinate volume is 34271/17592186044416, or
34271/2199023255552 of the root. The global inclusive threshold remains open.

### R134 upper Frobenius compression on parent 124

Use `--boundary-plus-parent121-plus-parent124` with the same pinned core and
overlay inputs. The [parent 124 proof](replay/flat-product-five-by-five-19003/upper-frobenius-parent124-proof.md)
forces `lambda_max(Gamma_2) > 4 - s^2 + 1/200` on the whole closed R115
parent. All 100 directed rational band margins exceed `1/2500`. The minimum
is in `[440901012,440901013]/10^12` at zero-based band `(0,9)`. The physical
upper compression excludes the parent.

The replay checks the 32 R116 markers and transfers the ten surviving leaves
with tags 533, 534, 535, 536, 537, 547, 548, 549, 554 and 555. The exclusion
ledger has 177430 leaves and the ordered residual has 34261 in the same
211691-leaf partition. The residual coordinate volume is
`34261/17592186044416`, or `34261/2199023255552` of the root. The global
inclusive threshold remains open.

### R135 upper Frobenius compression on parent 127

Use `--boundary-plus-parent121-plus-parent124-plus-parent127` with the same
pinned core and overlay inputs. The [parent 127 proof](replay/flat-product-five-by-five-19003/upper-frobenius-parent127-proof.md)
forces `lambda_max(Gamma_2) > 4 - s^2 + 1/125` on the whole closed R115
parent. All 256 directed rational band margins exceed `1/2000`. The minimum
is in `[680978531,680978532]/10^12` at zero-based band `(0,15)`.

After parent 124 the replay transfers the single surviving tag (538, "") at
R116 address 100110. The partition has 177431 excluded and 34260 residual
leaves out of 211691. The residual coordinate volume is
`34260/17592186044416`, or `34260/2199023255552` of the root. The global
inclusive threshold remains open.


### R136 upper coefficient covariance on parent 129

Use `--boundary-plus-parent121-plus-parent124-plus-parent127-plus-parent129`
with the same pinned core and overlay inputs. The
[parent 129 proof](replay/flat-product-five-by-five-19003/upper-covariance-parent129-proof.md)
checks 256 closed bands with a uniform margin greater than `1/2000`. Under
the inherited collision and completion premises at the inclusive threshold
`19003/1000`, it forces `lambda_max(Gamma_2) > 4-s^2+1/125` on closed parent
129. The physical upper covariance is `Gamma_2 <= (4-s^2)I`.

The ordered transfer removes six leaves from the parent127 residual. The
partition still has 211,691 leaves, with 177,437 excluded and 34,254 residual.
Its first residual tag is `(147, "")`. The global inclusive threshold remains open.

### R137 upper Rayleigh bound on tag 542

Use `--boundary-plus-parent121-plus-parent124-plus-parent127-plus-parent129-plus-tag542`
with the pinned core and overlay inputs. The checker reproduces the directed
Rayleigh bound and its rational quadratic cross-check on 4,096 closed bands.
The smallest directed trace margin lies in `[610692927,610692928]/10^12`
at zero-based band `(0,63)`. See the [tag 542 proof](replay/flat-product-five-by-five-19003/upper-rayleigh-tag542-proof.md).

The portable replay moves just tag `(542, "")`, at R115 parent 112 and R116
address `110100`. It has 177,438 excluded and 34,253 residual leaves out of
211,691, with first residual tag `(147, "")`. In the ledger that also includes
the ten separately certified exclusions from R129 and parent 118, closing tag
542 changes the counts from 177,447 excluded and 34,244 residual to 177,448
excluded and 34,243 residual, with first residual tag `(557, "")`.
The global inclusive threshold remains open.

### R139 upper Rayleigh bound on tag 557

Use `--boundary-plus-parent121-plus-parent124-plus-parent127-plus-parent129-plus-tag542-plus-tag557`
with the pinned core and overlay inputs. The checker verifies the entire closed
leaf using 4,096 closed bands, with directed trace margin in
`[1262432861,1262432862]/10^12` and quadratic margin in `[95467,95468]/10^12`
at zero-based band `(0,63)`. See the [tag 557 proof](replay/flat-product-five-by-five-19003/upper-rayleigh-tag557-proof.md).

The portable replay transfers tag `(557, "")` at R115 parent 135 and R116
address `100100`. It has 177,439 excluded and 34,252 residual leaves out of
211,691, with first residual tag `(147, "")`. The ledger including the ten
separately certified exclusions has 177,449 excluded and 34,242 residual leaves,
with first residual tag `(558, "")`. The global inclusive threshold remains open.


### R141 upper Rayleigh bound on tag 558

Use `--boundary-plus-parent121-plus-parent124-plus-parent127-plus-parent129-plus-tag542-plus-tag557-plus-ten-cells-plus-tag558` with the pinned core and overlay inputs. The [tag 558 proof](replay/flat-product-five-by-five-19003/upper-rayleigh-tag558-proof.md)
covers the entire original closed leaf at R115 parent 137 and R116 address
`100100`. The minimum directed trace margin lies in
`[1672730356,1672730357]/10^12`. The minimum quadratic margin lies in
`[515285,515286]/10^12`. Both occur at zero-based band `(0,63)` of the
4,096 closed bands.

Run this mode after the ten-cell exclusion stage. The native input starts
at tag (558, "") and has 177,449 exclusions and 34,242 residuals.
Transferring tag 558 gives 177,450 exclusions and 34,241 residuals
out of 211,691 leaves. The next residual is tag (559, "").
The inclusive global threshold remains open.

## Upper covariance on closed tag 49179

In the registered common collision frame, physical upper compression
implies \(\Gamma_2\preceq(4-s^2+1/80)I\). The upper diagonal bound at
this shift gives \(D\le15235059/131072000<\min(t,r,1/2)\) throughout the
closed tag 49179. This preserves the domain of the inherited covariance
completion. A directed 16-by-16 cover of the closed deficit and cost
bands rules out this relaxed compression. The minimum directed affine
margin is in \([488756000,488756001]/10^{12}\). A fixed-vector bound
and a quadratic comparison also pass throughout the cell.

Append `-plus-tag49179` to the preceding tag 558 replay mode. The
ordered replay transfers this one leaf after checking its ancestry and
all partition intersections. The result has 177,451 exclusions and
34,240 closed residual cells, starting at tag 559. The global inclusive
threshold remains open.

## Upper covariance on closed tag 53420

Use the same relaxed upper compression with shift \(1/80\). On closed
tag 53420 the exact endpoint guards put the displacement and mixing
coordinates in the inherited covariance domain. The replay covers the
closed rectangle by \(64^2\) rational bands. Its weighted Young bound
keeps the negative quadratic in displacement and leaves a margin greater
than \(1/2000\) on each band. The replay also checks the direct sum of
square-root bounds on every band.

Append `-plus-tag53420` to the tag 49179 replay mode. The transfer gives
177,452 full-cell exclusions and 34,239 remaining closed cells. The first
remaining ordered tag is 559. The global inclusive threshold remains open.

## Common shifted covariance on 357 closed cells

The `--r148-closed-batch` mode follows tag 53420. The same shift
\(1/80\) and deficit domain apply to fourteen coordinate blocks.
The exact replay checks their closed cover, evaluates 764 rational
parameter bands, and transfers the 357 matching leaves from the
ordered residual. Its least lower margin lies in
\([439090,439091)/10^{12}\).

Use the same relocated input bundles and scratch directory documented
above. The replay reports 177,809 excluded cells and 33,882 remaining
closed cells. Tag 52768 is still in this mode's residual. The global
inclusive threshold remains open.

## Closed tag 52768 after the 357-cell batch

Run `replay.py --r148-closed-batch-plus-tag52768` with the same input
bundles and scratch options. The continuation reads the verified
[exact certificate](replay/flat-product-five-by-five-19003/upper-covariance-tag52768-certificate.json)
as a pinned input. It matches the whole leaf in the ordered residual
and original projection stream, then transfers that leaf under its own
exclusion pass.

The certificate uses the same physical frame and shift \(1/80\).
Its \(16\times16\) rational bands cover the entire closed displacement
and mixing rectangle and prove a strict positive margin greater than
\(1/5000\). The resulting covariance lower bound
\(\lambda_{\max}(\Gamma_2)>4-s^2+1/80\) contradicts the physical
compression on this cell at the inclusive score premise \(19003/1000\).
The composed partition has 177,810 excluded cells and 33,881 remaining
closed cells, beginning at tag 559. The global inclusive threshold
remains open.

## Closed tag 34466 after tag 52768

Use `replay.py --r148-closed-batch-plus-tag52768-plus-tag34466` with the
same pinned input bundles and scratch options. The continuation checks
the original projection and parent address of the whole closed leaf,
then verifies its membership in the ordered tag 52768 residual.

The [lower-compression proof](replay/flat-product-five-by-five-19003/lower-covariance-tag34466-proof.md)
uses the same leading-five collision frame, product cap, rank-two skew
witness and common contraction as the preceding local stages. Four
closed rational bands have a strict floor-minus-cap margin greater than
\(37/1000\) at the inclusive score premise \(19003/1000\).
The partition has 177,811 excluded leaves and 33,880 remaining closed
leaves, beginning at tag 559. The global inclusive threshold remains open.

## Fixed Rayleigh exclusion in R115 parent 143

The opt-in `--parent143-fixed-rayleigh` flag transfers the six closed tags
559, 560, 561, 908, 909 and 1180, with empty suffixes. The certificate uses
the physical leading-five covariance of the collision pair. Its uniform
Rayleigh bound contradicts the ambient upper compression throughout the
closed coordinate hull. The retained count is 33,876 after the 357-cell
stage, 33,875 through tag 52768, and 33,874 through tag 34466. See the
[parent 143 proof](replay/flat-product-five-by-five-19003/upper-rayleigh-parent143-proof.md).

## Closed tag 903 after tag 34466

Use the mode `--r148-closed-batch-plus-tag52768-plus-tag34466-plus-tag903`
with the same pinned input bundles and scratch options. The continuation
checks the exact original-projection row, R115 parent 241 and R116
address 000100, then selects the same row in the tag 34466 residual.

The [physical proof](replay/flat-product-five-by-five-19003/physical-tag903-proof.md)
supplies both covariance premises from the same actual collision
pair at the inclusive score \(19003/1000\). The replay verifies the
two closed covariance band covers and the separate Rayleigh bound at
the actual spectral ceiling. The exclusion includes the face
\(r=6125/32768\) shared with the retained tag 902 cell.

The partition has 177,812 exclusions and 33,879 residual leaves,
beginning at tag 559. The global inclusive threshold remains open.

## Closed tag 903 followed by the six closed parent 143 cells

Use the explicit mode
`--r148-closed-batch-plus-tag52768-plus-tag34466-plus-tag903-plus-parent143`
with the same pinned input bundles and scratch options. It checks the
closed tag 903 transfer first on the tag 34466 partition. It then checks the
six parent 143 leaves on that exact tag 903 partition. The six-cell hull
is closed-disjoint from the tag 903 and tag 902 cells. The two certificates
use their respective original physical premises and cutoff.

The sequential partition has 177,818 excluded leaves and 33,873 remaining
closed leaves. Its first surviving ordered tag is 562 with the empty
suffix, and tag 902 remains in the partition. The global inclusive
threshold remains open.

## Closed tag 902 after tag 903 and the six closed parent 143 cells

Use the mode
`--r148-closed-batch-plus-tag52768-plus-tag34466-plus-tag903-plus-parent143-plus-tag902`
with the same pinned input bundles and scratch options. The standalone
mode `--r148-closed-batch-plus-tag52768-plus-tag34466-plus-tag902`
transfers tag 902 directly after tag 34466.

The [tag 902 proof](replay/flat-product-five-by-five-19003/physical-tag902-proof.md)
uses the exact R101 floor on the ordered leading-five spectrum of the
same real product-capped PSD Gram matrix at the inclusive score
\(19003/1000\). It verifies 64 closed rational bands against the actual
spectral ceiling. The exclusion covers the entire closed tag 902 cell,
including \(r=6125/32768\), its common face with tag 903. The replay
rejects positive-volume overlap and transfers the whole tag 902 leaf
once, preserving the endpoint cover and the order of surviving tags.

The sequential partition has 177,819 excluded leaves and 33,872
remaining closed leaves, starting at tag 562 with the empty suffix.
The global inclusive threshold remains open.

## Closed parent 5958

The sequential mode
`--r148-closed-batch-plus-tag52768-plus-tag34466-plus-tag903-plus-parent143-plus-tag902-plus-parent5958`
removes the 63 remaining closed children of R115 parent 5958. The one
previously excluded child stays in the exclusion partition. A simultaneous
covariance bound applies to a common physical SVD frame on the entire
parent hull and includes all its boundary faces. See the
[proof](replay/flat-product-five-by-five-19003/physical-parent5958-proof.md).

The cumulative partition has 177,882 excluded and 33,809 retained closed
cells. The global inclusive threshold 19.003 remains open.

## Four closed covariance regions

The `--r148-closed-batch-plus-tag52768-plus-tag34466-plus-tag903-plus-parent143-plus-tag902-plus-parent5958-plus-four-hulls`
mode authenticates the next 116 closed residual cells and their predecessor
identities. The lower covariance endpoint in the same completion frame
excludes the local hulls with their faces included. The remaining partition
has 33,693 closed cells. [Rational proof](replay/flat-product-five-by-five-19003/physical-four-hulls-proof.md)

## Closed global threshold

Continue the four-region replay with the `-plus-covariance-batch-plus-wide-covariance-plus-polar-closure` suffix. The three added stages exclude 206, 6,083, and 27,404 further closed cells. They authenticate the predecessor partitions and move each new exclusion exactly once. The final ledger counts all 211,691 cells as excluded.

The polar stage applies a rotation-axis trace inequality to the three-dimensional block of the supported contraction. It combines the signed polar trace and the weighted contraction defect with the lower and upper covariance bounds in the same singular frame. The rational replay checks 111,744 closed bands from 1,746 parent cells with strict trace gap greater than \(1/20\). [Polar proof](replay/flat-product-five-by-five-19003/physical-polar-proof.md)

Thus a real symmetric positive semidefinite Gram operator on \(\mathbb R^5\otimes\mathbb R^5\) satisfying the universal cap on real unit-product vectors has raw leading-five eigenvalue sum strictly below \(19003/1000\). This is a classical proof with an exact arithmetic certificate for the stated finite model. The earlier stage counts describe the bounds available at those checkpoints.
