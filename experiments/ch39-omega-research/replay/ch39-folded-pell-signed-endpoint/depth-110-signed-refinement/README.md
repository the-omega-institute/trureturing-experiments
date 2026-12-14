# #8453 · Conditional depth-110 parent screen

At the full accepted depth-tail crossing `τ`, the signed screen excludes
81 of the 87 positive-charge canonical length-75 parents. It removes
19,916,995,388,124,832 from the landed #3808 ceiling of
20,480,887,556,244,938, leaving **at most 563,892,168,120,106** depth-110
root-0 candidates for strict squared-score excess over `196/25`.
All remaining charge has physical tag 4. The six retained parents leave
the existence and count of strict exceedances open.

## Conditional proof

Use the #3808 and #3794 premises. The native seed has inlet
`(R,s,t,h) = (3/4,0,0,0)`. Each word has one fixed retention
`c = 1 − η`. For positive ratios the invariant box in `u = (s²,t,h)` is
`[0,1/16] × [0,137/10000] × [−137/10000,137/10000]`. Matching at each
positive terminal ratio is unique and differentiable. At `τ`, every
strict excess has terminal ratio in `J` and belongs to a stratum covered
by the landed length-76 ledger descended from the 58 canonical length-74 suffixes. The
exact closed strength bracket, `J`, native model, and comparator profiles
are in the pinned `screen-input.json`. The tight-gap and finite-100
reports pin the inherited `D` and `E` comparisons and finite-depth scope.

Write `H` for the eligible squared score
`4(1+R)²(1−s²)/[(1+R²)(1+t)²]`. At `τ` the full accepted
depth-tail maximum is `196/25`. The tracked DFA verifies the root
entries, repeatable loops, and accepted endings of `E` in both
orientations. Under the inherited all-tag tail realization, this gives
`H_E(τ,R) ≤ 196/25` for the ratios in scope. For tag 4, interchange rows
`1` and `2` to work in the canonical orientation. The row exchange
reverses `h` and preserves `R`, `s²`, `t`, and `H`.

Fix one `η` in the bracket and one terminal ratio `R` in `J`.
Track the last 45 periods and the ending of `E`, beginning with the
whole invariant box. The box contains the inlet of the admitted tail at
that cut, so the finite matched segment encloses its actual trajectory.
Likewise, starting the candidate's length-75 suffix with the whole box
encloses every older prefix reaching that suffix. The tracked
`matched_path` repeatedly divides backward by outward bounds on the
positive gains, then intersects the forward transverse images.

At the start of the longest shared suffix, let `u_E` and `u_w` be the
two exact inlets. At fixed terminal `R`, the log-score difference
equals the integral over `λ ∈ [0,1]` of
`g_R((1−λ)u_E + λu_w) · (u_w−u_E)`, where `g_R` is the matched
log-score gradient through the shared suffix. The box is convex, so all
exact interpolated inlets lie in its domain. The tracked adjoint checks
positive implicit denominators on each enclosed path. The tracked
`compare` encloses the integrand on each closed equal cell, then
averages the intervals. This gives an outward bound in units of
`10⁻¹⁰⁵` uniformly over the same fixed retention and terminal ratio for
both trajectories. The port uses four cells, followed by twelve when
the four-cell upper endpoint is nonnegative. It drops a parent only
when the resulting upper endpoint is strictly negative. Every
continuation of that parent in scope then has
`H_w(τ,R_w) < H_E(τ,R_w) ≤ 196/25`.

Each depth-110 word fixes its tag, length-76 suffix, and prefix center
count. Those ledger strata are disjoint. Group them by deleting the
first row of the canonical length-76 suffix, which assigns each to
exactly one length-75 parent. Summing the #3808 combined ceilings
bounds the charge of each parent. The 42 four-cell exclusions include
the positive control with charge 27,016,470,642,994. The twelve-cell
pass excludes another 39 parents. The largest upper numerator among
all 81 exclusions is `−60944527556648285011`. The sum of the six
retained parent charges gives the new ceiling.

The retained canonical parents consist of a five-row prepend from the
table followed by the common length-70 ending
`3132231132231132231132231131322311322311322311322311322312312312132132`.

| Prepend | Charge | Twelve-cell upper numerator |
| --- | ---: | ---: |
| `12311` | 175,677,254,439,570 | 7,549,992,278,593,112,076 |
| `21311` | 174,654,317,151,486 | 4,345,898,354,053,520,199 |
| `32311` | 87,961,180,823,062 | 3,527,509,314,725,025,355 |
| `31311` | 57,158,290,822,128 | 757,219,633,143,764,995 |
| `22311` | 34,248,283,734,992 | 8,011,569,988,057,815,775 |
| `11311` | 34,192,841,148,868 | 3,670,674,109,501,884,427 |

## Exact replay

Use Python 3.10 or later with assertions enabled. Run from the repository
root, or from an archive with the same replay tree. The script checks
the ten source and report digests from
[the landed depth-110 capacity certificate](https://github.com/the-omega-institute/trureturing-experiments/pull/3808).
It generates the ledger if needed, verifies the ledger digest, and
checks the complete exact output before printing it.

~~~sh
signed=experiments/ch39-omega-research/replay/ch39-folded-pell-signed-endpoint
python3 -IBS "$signed/depth-110-signed-refinement/replay.py" --ledger depth-110.json > all-screen.jsonl
printf '%s\n' 'bb2abcb46b62c8deb565d9bacf9295962fa9ba2684da8aa025935365ee1f1016  all-screen.jsonl' | sha256sum -c
~~~
