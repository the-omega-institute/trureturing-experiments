# Actual-zero aliases of five raw returns by polygon clipping

Use unit edge amplitudes in the original 19-site shell. At height `γ`, the observation `M(γ)` is the five real diagonal entries of `A(γ)^3` at sites 0, 6, 9, 11 and 14. The reference height `γ*` is the actual positive zeta-zero ordinate with multiplicity ordinal 2,852,211,511. Two closed observation boxes of coordinate radius `10⁻⁵` intersect exactly when `‖M(γ) − M(γ*)‖∞ ≤ ε = 2·10⁻⁵`. The triangle inequality gives necessity. The coordinatewise midpoint belongs to both boxes when the bound holds. All ordinals count positive nontrivial zeros in order of height with multiplicity. [Original five-site model](ch39-raw-moment-zero-id.md) · [Reference height and original gauge](ch39-outer-actual-zero-exact-gauge.md)

## Coverage by a rational polygon

The earlier full-torus certificate confines a distance of at most `6·10⁻⁵` to a relative phase box of radius `1/20000` in each coordinate. Use `θj = arccos(1−j/1734)`, `a = (θ724−θ244)/(2π)` and `b = (θ724−θ804)/(2π)`. If `u,d` are the reference phases in turns, take integers `k,j` so that the relative phases are `p = aγ−u−k` and `q = bγ−d−j`. The torus bound applies to `|p|, |q|` at tolerance `ε`. [Full-torus certificate](ch39-raw-moment-zero-id.json)

For a signed reading change `Fi(p,q)`, the published rational Jacobian row `(Ai,Bi)` gives a uniform bound `|Fi(p,q)−Ai p−Bi q| ≤ C R²+2RJ` when `|p|,|q| ≤ R`. Here `C = 20628962741/12500000` is the common Taylor bound and `J = 10⁻¹²` bounds each Jacobian entry error. The scanner checks both constants against the original coefficients and the reference ordinate. For real `t`, integrating the unit-modulus second derivative of `exp(it)` gives `|exp(it)−1−it| ≤ t²/2`. Apply this to the three arguments `2πp`, `2π(p−q)` and `2πq`. The middle term uses `|p−q| ≤ 2R`, giving its factor of four in the Taylor bound. It intersects the box with the ten half-planes `±(Ai p+Bi q) ≤ ε + C R²+2RJ`. The maximum absolute vertex coordinate, rounded upward to a multiple of `10⁻¹³`, is a valid radius for the next iteration. Three iterations give `R = 109259641/10000000000000`. The final polygon at this radius has four rational vertices. This uses the single convex outer polygon from the published density calculation. [Jacobian and rational Taylor construction](https://github.com/the-omega-institute/trureturing-experiments/commit/0ee5c918c43d36ef5a8f03be1100f849859e0884) · [Exact vertices and input digests](ch39-polygon-zero-alias-scan.json)

Let `r = b/a` and `s = q−rp`. The minimum and maximum of this linear functional occur at vertices, giving an outward Arb interval for `s`. The projection onto `p` and a strip’s height endpoints likewise enclose all feasible `k`. Set `P = −13177425`, `Q = 97536874`. The identity
```text
Pk−Qj = (P−Qr)k + Q(d−ru+s)
```
encloses the integer labels. The feasible `k` range has length less than `Q`. For each integer label in the enclosure there is at most one such `k` congruent to `P⁻¹(Pk−Qj) mod Q`, after which `j` is determined. All label endpoints are rounded outward before selecting integers. [Integer winding enumeration](ch39-shell-zero-alias-census.md)

For that label, `s = r(k+u)−(j+d)` is enclosed in Arb. Each rational half-plane `A p+B q ≤ C0` becomes `(A+Br)p ≤ C0−Bs`. A slope of certified positive or negative sign gives an upper or lower bound respectively via outward interval division. If its sign is unresolved, the constraint can discard a line only if the entire current `p` interval violates it. The resulting interval maps outward to `γ = (k+u+p)/a` and is intersected with the closed strip. Thus every admissible height survives through the polygon, the integer enumeration and the affine clipping.

## Counting and cross-check

Each surviving window goes out to the `2⁻⁵²` grid and then expands by one tick on each side. Arb evaluates `N(y)−N(x)` using FLINT’s count of positive ordinates with multiplicity in `(x,y]`. The extra lower tick ensures that a zero at a closed candidate endpoint is counted. The scanner checks disjointness within a strip, bisects the integer counts to isolate each candidate ordinal, and evaluates the true raw sup distance on the resulting height enclosure. A candidate overlapping a strip boundary or the distance threshold stops the scan if the comparison cannot be certified. The scan uses the actual-zero count directly and requires no Riemann hypothesis. [FLINT count contract](https://flintlib.org/doc/acb_dirichlet.html)

The scan schema is `ch39-polygon-zero-alias-scan/v1`. The polygon SHA-256 commits to the exact rational geometry in compact sorted-key JSON. The count trace starts with the schema, the polygon hash and the two integer strip endpoints on separate lines. Each following line is `x y N(x) N(y)` in increasing window order, with endpoints in integer ticks. Hits include both counts on the final adjacent ticks, signed difference-clock nanoturns and the signed prime-two phase in turns. The direct matrix reconstruction takes the shell edges and Berry factors from the original geometric construction, multiplies the 19×19 hopping matrix three times and checks all five signed differences against the reduced formula. [Direct matrix formalism](ch39-arc-relative-determinant.py) · [Certificate and box results](ch39-polygon-zero-alias-scan.json)

| Replay | Integer heights | Box windows | Polygon windows | Box endpoint counts | Polygon endpoint counts | Hits |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| Reference | [1,001,884,150, 1,001,884,151] | 1 | 1 | 2 | 2 | 2,852,211,511 |
| Strip 0 | [1,100,000,000, 1,350,000,000] | 1,743 | 380 | 3,486 | 760 | 0 |
| Strip 812 | [204,100,000,000, 204,350,000,000] | 1,745 | 382 | 3,490 | 764 | 0 |

All three complete alias lists agreed. The original scanner replayed the published strip 0 certificate field for field. Strip 812 is a separate full-strip check beyond the published contiguous prefix. The two full strips yielded 0 non-reference aliases. [Published box prefix](https://github.com/the-omega-institute/trureturing-experiments/commit/e96b1c4299e8f3daeb816586f973f72a20150140)

The reference height lies in `(4512085085374660267600152·2^(-52), 4512085085374660267600153·2^(-52)]`. The counts are 2,852,211,510 and 2,852,211,511 at those exact dyadic endpoints. The signed difference-clock reading is `[93.41523259 +/- 5.96e-9]` nanoturns and the prime-two phase is `[0.3781093632206010 +/- 2.62e-17]` turns. The JSON records all five directly reconstructed returns. [Dyadic and matrix evidence](ch39-polygon-zero-alias-scan.json)

Observed wall times for box and polygon respectively were 2.51 s and 2.17 s for the reference replay, 251.12 s and 49.05 s for strip 0, and 635.94 s and 798.77 s for strip 812. Measurements used one Arb thread per scan on a shared Apple M3 Ultra with concurrent load, Python 3.12.13, python-flint 0.9.0 and FLINT 3.6.0. For the strip 812 box replay, 10 local processes evaluated the two exact Arb endpoint counts per window from the pinned scanner. The pinned enumeration, trace order, bisection and hit predicate were used unchanged. The serial replay command recomputes the same certificate. The elapsed times include enumeration and counting and reflect the different execution schedules. The table reports endpoint calls only. Isolation calls are recorded separately for the polygon method.

## Replay

From the extracted replay package, run the first command for the reference window and direct matrix check. Each `--part` independently scans its closed strip. Parts run from zero through 1195 inclusive and cover `[1100000000, 300000000000]` with width 250,000,000 except at the upper end. A prefix claim requires all preceding strips to have succeeded and any reported hits to be ordered by ordinal. Add `--compare` to recompute the old box scan as well, including both full enumerations and endpoint counts for that part. Use the pinned toolchain for byte-for-byte certificate replay. [Replay package](../ch39-omega-math-replay.zip)

```sh
python3 -B ch39-polygon-zero-alias-scan.py
python3 -B ch39-polygon-zero-alias-scan.py --part 0
python3 -B ch39-polygon-zero-alias-scan.py --part 812
python3 -B ch39-polygon-zero-alias-scan.py --part 0 --compare
python3 -B ch39-polygon-zero-alias-scan.py --part 812 --compare
```
