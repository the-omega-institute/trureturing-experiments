# Book #8453 · Depth 104, branch 20, prefix `33333`

At the R529 fixed-strength Pell crossing, no word in zero-based R533 branch 20, prefix group 242, has strict squared score `H > 196/25`. The certificate covers all **222,265,344** words in that cell, including **218,012,163** words still owned by the R534 residual after branch 19. The base is the landed branch-19 certificate at `f1d291adc2811c703698bb77e4469271ffab729f`. [Book #8453](https://github.com/the-omega-institute/trureturing-books/issues/8453) · [Merged #3809](https://github.com/the-omega-institute/trureturing-experiments/pull/3809)

## Scope

The chronological words are `33333 u s`. The 19 rows of `u` lie in `123` and contain exactly six threes. The fixed 80-row suffix `s` is

```text
21111111113231132231132231132231132232311322311322311322311321321321231231
```

The model uses the sheet `wwᵀ/10` for `w=(2,1,1,-2)`, physical root 0, terminal tag 4, all 64 native addresses, and fixed retention `1−τ` within each word. The updates use pinching and trace-normalized squaring. The sheet-blind readout is `ZZ+ZX+XZ−XX`. The proof inherits the signed and finite reductions, the strict-excess localization to the closed terminal ratio interval `J`, and the invariant chart `0 ≤ k ≤ 1/16`, `0 ≤ t ≤ 137/10000`, `|h| ≤ 137/10000`. The reference records `J`, its outward R533 enclosure, and the closed strength bracket as exact rational endpoints. [Exact reference](reference.json) · [Gap report #3794](https://github.com/the-omega-institute/trureturing-experiments/pull/3794) · [Finite report #3795](https://github.com/the-omega-institute/trureturing-experiments/pull/3795)

The replay propagates the native DFA from root 0 for 30 rows. The common last 74 rows send every one of the eight reachable states to tag 4. Two suffix cylinders intersect only if their suffixes are comparable by suffix inclusion. The reversed, sorted list of all 7,068 ledger suffixes passes the adjacent-prefix test, so the chosen scope is disjoint from every other branch, including the branch 19 closed by #3809.

## Interval exclusion

For each of the 27 possible three-row inlet histories, the landed supplier starts with broad chart coordinates and the outward terminal interval for `J`. A backward sweep divides the next ratio interval by an enclosing positive gain interval. A forward sweep intersects the enclosed chart image with the next box. Any trajectory with terminal ratio in `J` survives each sweep, since the divisor encloses its actual gain and the intersected boxes both enclose its coordinates. The seven sweeps give 81 boxes for each history, one at each suffix boundary. The supplier computes these boxes at scale `2^448` and projects them outward to `2^48`.

For each history, the replay starts with the broad transverse coordinate bounds and propagates `h` through that history, using the broad bound for `t`. The `h` update depends on the row, strength and transverse coordinates. This yields enclosing positive ratio gains for each history and next row. The replay checks all 120 contextual transitions and gains against the landed chart.

Let `C(d,b,q)` be the backward cover after `d` rows, with `b` threes and history `q`. At row 24, the cover at count 11 is the suffix inlet ratio box for `q` and all other counts have empty covers. At earlier rows, pull back each child cover by dividing its intervals outward by the matching gain interval. Form their union and merge touching or overlapping intervals. The child increments the count on row 3 and shifts the chosen row into the history. Backward induction now places the ratio of every target-reaching trajectory in its cover at each depth.

The optimized traversal starts at `(R,k,t,h)=(3/4,0,0,0)` and follows the fixed prefix. At a cover miss, every compatible completion is excluded. At a hit, intersecting with the hull of the cover retains every target-reaching trajectory before the next step. At row 24, surviving trajectories must also pass the closed intersections with the four suffix coordinates at each boundary before a row. All operations round outward, and a strict separation test preserves closed endpoint contact. The audit repeats the traversal with the hull intersection disabled and obtains identical detailed counts.

## Exact counts

Define `M(n,k)=2^(n−k) binom(n,k)` for `0 ≤ k ≤ n` and zero otherwise. A prefix at row `d` with `b` threes has `M(24−d,11−b)` compatible completions. Charging that mass to the first rejecting prefix gives a disjoint accounting of the entire cell.

The audit rebuilds the inherited R534 ratio gate for this group from the pinned ledger and removes the single compatible completion of the closed midpoint `333331111111111111`. Its seven nonzero surviving histogram bins, for counts 5 through 11, are `[5443, 43662, 145250, 285206, 364790, 329442, 192693]`, in agreement with the full landed branch-18 trace pinned by #3809. Their dot product with the six-row continuation weights `[1, 12, 60, 160, 240, 192, 64]` is `218,012,163`. The inherited ratio gate excludes `4,253,180` words. Summing the surviving midpoint weights below each prefix through row 18 and carrying the old membership of each midpoint into its descendants gives the residual mass of each first rejection. [Landed branch-18 certificate #3803](https://github.com/the-omega-institute/trureturing-experiments/pull/3803)

| First rejection in the cell replay | Gross words | R534 residual words |
| --- | ---: | ---: |
| Backward cover through row 18 | 60,689,648 | 56,436,467 |
| Backward cover after row 18 | 161,449,627 | 161,449,627 |
| Fixed suffix | 126,069 | 126,069 |
| Reached terminal comparison | 0 | 0 |
| **Total excluded** | **222,265,344** | **218,012,163** |

At the suffix, the first empty intersections occur before rows 26, 27, 28, 29, 30, 31 and 33, with counts `106254, 16753, 2596, 393, 57, 15, 1`. In each case the ratio coordinate supplies the separation. Zero words reach a terminal comparison.

## Reproduce

Use Python 3.11 and GNU C++20 with 128-bit integers and UBSan. Run from
the repository root. The verifier takes the same two pinned reports as
the depth-110 capacity certificate and regenerates the cuts for group
242. First recover the complete branch-18 trace.

~~~sh
signed=experiments/ch39-omega-research/replay/ch39-folded-pell-signed-endpoint
inputs="$signed/depth-110-capacity/input/inputs"
gap="$inputs/tight-gap-3794.json"
finite="$inputs/finite-100-3795.json"
python3 -IB "$signed/depth-104-branch-18/replay.py" "$gap" "$finite" --trace branch18.trace > branch18-receipt.json
mkdir -p evidence
python3 -IB "$signed/depth-104-branch-20-33333/replay.py" "$gap" "$finite" branch18.trace --evidence evidence > receipt.json
printf '%s\n' '1cedf330e7639355111a40288aa8250a9424908fe11df3f1252214d816c8b58f  receipt.json' | sha256sum -c
~~~

The program generates the cuts with the landed supplier and extracts the unchanged kernel from the landed scanner. The two drivers are the R546 compact traversal and R547 audit traversal. The optimized and UBSan compact traces both match R546, and the optimized and UBSan audit traces both match R547. Their SHA-256 values are `a0857dbf44a58bcc54aa700c72a705aafd0a5b86045b6adcab0434e2d2f8fd00` and `93ee40a1cbff5f381a680ec2063e1cac27dd7f29af1a852ffe99b8980749d16b`, respectively. The regenerated cuts have SHA-256 `56b5731b51f1d809398089a08d74eb02f2446139a83eed3988d24358a9305984`.
