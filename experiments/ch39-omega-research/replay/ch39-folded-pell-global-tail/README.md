# Closed cover for the accepted Pell depth-tail threshold

The calculation uses the definite-sheet seed `(2,1,1,-2)`, the 64 J.5
addresses, normalized squaring, common retention `c = 1 - eta` and the
fixed sheet-blind Bell readout. The squared threshold is `196/25`.

Run from the repository root with Python 3.10 or later and assertions
enabled.

```sh
python3 -EB experiments/ch39-omega-research/replay/ch39-folded-pell-global-tail/replay.py
```

The R520 calculation gives the open strength bracket
`(0.18710109666216353614423393549948123662834,
0.187101096662163536144233935499481236628394184)`. It has exact width
`5.4184e-41`. The witness lower excess is `164679545 × 10^-50` and
the transported upper excess is `-356776 × 10^-50`. At the crossing,
every maximizing profile lies in one of 62 length-38 cylinders at tag 10
or one of their 62 mirrors at tag 4. The backward itineraries attaining
the maximum and equality with the finite-word strict-excess supremum remain
open.

## Refined interval and cover

```sh
python3 -EB experiments/ch39-omega-research/replay/ch39-folded-pell-global-tail/replay.py --refined
```

The refined full accepted depth-tail threshold lies in the strict open interval

```text
(0.187101096662163536144233935499481236628340844468618,
 0.187101096662163536144233935499481236628346385448)
```

The exact width is `5.540979382e-42`. At the lower endpoint the periodic
profile with `223` prepended to the original suffix has squared excess in
`[149, 150] × 10^-51`. The original periodic profile has excess in
`[-2, -1] × 10^-51` there. At the upper endpoint the squared excess of
every eligible depth-tail profile is at most `-327 × 10^-50`. The interval
uses the same continuity and strict decrease of the depth-tail maximum.
Fixed-strength approximation gives a finite accepted word wherever the
depth tail has strict excess. The finite-word strict-excess supremum is
therefore at least the depth-tail crossing, and equality remains open.

The replay first verifies the original report hash and reuses the 62 root
bounds and the bound on their complement. It checks 26 reverse subtrees at
the original pin or the refined lower endpoint. Of those, 24 close by
strict upper bounds, leaving the conservative 38-pair cover. Transport to
the refined lower endpoint puts five of the untouched pairs strictly below
threshold, leaving 33 canonical length-38 cylinders at tag 10 and their
mirrors at tag 4. Each pair in the output includes both words and their
cut preimages. The five additional exclusions carry exact transported
margins. The surviving cylinders cover every maximizing backward itinerary
at the crossing, including any ties.

The supplement uses the R521 rational trials and the independent R522
seat 0 audit (flight `6b1f38323e3e38606512df71`, attempt 1). The audited
cover ledger has SHA-256
`e67763f7d33f5e45490290185117d52593324f95fb585ec257ddc3a2f1368564`.
The trial inlets use the same grid and traversal order as the original
replay. [Refinement trial inputs](refined-inputs.json)

## Inputs and traversal

- [inputs.json](inputs.json) records the exact checkpoints, witness inlets
  and rooted cycles, mirror permutation, and overlap masks. It includes
  hashes of the original five row sequences after sorting by word and
  serializing each sequence as compact JSON with sorted object keys.
- [inlets.txt](inlets.txt) records the exact 5,096 trial inlets as integer
  numerators over `10^60`. The replay reads these in the original checker’s
  depth-first order, visiting roots in reverse lexical order and adding
  rows 3, 2, 1 on the left. An inadmissible cylinder consumes no inlet.
- [interval_guide.py](interval_guide.py) extracts the outward arithmetic
  and pure-guide recurrence from the R517 kernel used by R520. The replay
  uses the tracked 16-state DFA, checks every mirror transition and checks
  rooted reachability. [Native DFA](../ch39-folded-pell-native-language.py)

The replay starts at suffixes `132` and `231`, treating their mirror
orbits together. For a cylinder it encloses the three componentwise
differences from the pure guide at a matched terminal ratio. It uses the
guide's score and slope at the saved rational inlet, with the curvature
bound to control maximization over the optimizer window. Each split
checks all three children. An outward upper excess strictly below zero
excludes a cylinder. At later checkpoints the integrated strength bound
transports previous upper bounds, with equality retaining a root.
The witness computation uses the archived weighted transfer bound and
checks both rooted period loops. The program checks each regenerated row
sequence and the final report hash before emitting the report.

## R525 adaptive cover through depth 44

```sh
python3 -EBS experiments/ch39-omega-research/replay/ch39-folded-pell-global-tail/replay.py --adaptive
```

The full accepted depth-tail crossing lies in this strict open strength interval.

```text
(0.1871010966621635361442339354994812366283408444686970436993084599703193,
 0.187101096662163536144233935499481236628340844486726034276229843177192744057248)
```

Its width is strictly below `1.803e-47`. The model uses the fresh seed
`wwᵀ/10` for `w = (2,1,1,-2)` on the definite sheet, the 64 native J.5
addresses, common fixed retention `c = 1 - eta` per history, and pinching
followed by trace-normalized squaring. The DFA starts at tag 0 and accepts
0, 2, 4 and 10. The sheet-blind Bell readout is `ZZ + ZX + XZ - XX` and
the squared comparison level is `196/25`. The strength is an external
parameter of this protocol.

The replay uses the proof dependencies below, the common guide optimizer
window `[1.00125, 1.00193]`, log-score curvature at most `−3/10` in
`log(R)` on `R ∈ [3/4, 4/3]`, and matched-strength log decay at most `−2/5`
in `e = eta/(2−eta)` on the relevant band. The signed transverse rectangle is
`[−1/4, 1/4] × [0, 137/10000] × [−137/10000, 137/10000]` and its graph
slope caps are `(23/100, 9/500, 1/200)`. Terminal separation limits
threshold-reaching profiles to the two reflected terminal classes. All-tag
realization and closure supply the fixed-strength lower witness and the
continuity and strict decrease of the full maximum near the crossing.

At the lower pin the guide has 38 remote copies of `113223`, then `323`,
then six further copies of `113223`, then `12312312132132`. The entry
`1112` reaches tag 14, where `113223` is a loop. The edited suffix finishes
at tag 10. The side-exchanged history enters tag 9 from `111` and finishes
at tag 4. Subtracting the weighted transfer bound
`5(5/8)^m(17/40)^n` for `m` side rows and `n` center rows gives a strict
positive lower excess. The witness is the resulting backward tail profile
with a periodic remote past and a finite edit.

The mode rebuilds both earlier covers at their original precision and
checks their report digests. It transports the strict complement of the
33 surviving pairs from the refined pin. At the new lower pin it reuses
the 708 R525 seat 3 rational trials, converting physical inlet ratios to
the compensated inlet coordinate by multiplying by `c^n / (1−e)^m`.
The existing guide, matched transfer and DFA traversal use a `10^-120`
outward grid for this stage. Strict cuts and the frontier together partition
all depth-44 prepends of the 33 inherited length-38 pairs. Every split
checks all three prepends, both orientations and all eligible cut tags.

| Depth | Pairs tested | Strict cuts | Pairs retained |
| ---: | ---: | ---: | ---: |
| 39 | 99 | 84 | 15 |
| 40 | 45 | 27 | 18 |
| 41 | 54 | 2 | 52 |
| 42 | 156 | 92 | 64 |
| 43 | 192 | 138 | 54 |
| 44 | 162 | 73 | 89 |

At the upper pin the inherited complement, adaptive cuts and depth-44
frontier all have strict negative transported upper excess. At the crossing
every maximum and every tie lies in the 89 surviving canonical/mirror
pairs at tags 10 and 4. The identity of the maximizing itineraries and
equality between the full tail crossing and the finite-word strict-excess
supremum remain open. The finite-word ceilings use their own endpoints
and replays. [R525 trial inputs](adaptive-inputs.json)

## Proof dependencies

The arithmetic replay consumes the archived mathematical bounds for the
signed state rectangle, all-tag closure and strict terminal separation,
guide slopes and curvature, matched-strength decay, and weighted transfer.
The tracked fixed-retention and closure references supply part of that
chain. Curvature, matched-strength decay, and weighted transfer are
separate archived proof dependencies at the staging base.
[Fixed retention](../ch39-folded-pell-fixed-retention.md) ·
[All-tag closure](../ch39-folded-pell-all-tags-closure.md) ·
[Terminal separation](../ch39-folded-pell-periodic-attainment.md)

## Rooted finite words at the closed upper endpoint

Write \(T=196/25\), \(B=0.187101096662163536144233935499481236628394184\)
and \(C=0.1871196\). No native word has squared Bell score greater
than \(T\) for \(B\le\eta\le1\). The empty word ties. The
calculation below covers the closed band \([B,C]\), equivalently
\(1-C\le c\le1-B\). The uniform ceiling covers \([C,1]\).
If \(\tau\) is the full accepted depth-tail threshold and \(\sigma\)
is the finite strict-excess supremum, fixed-strength approximation
and the finite exclusion give \(\tau\le\sigma\le B\). Whether
\(\sigma=\tau\) remains open.
[Uniform ceiling](../ch39-folded-pell-threshold.md#revised-uniform-ceiling)

~~~sh
python3 -EBS experiments/ch39-omega-research/replay/ch39-folded-pell-global-tail/finite.py
~~~

The structural comparison excludes depths 1 and 2 and confines any
threshold-reaching positive-depth word to suffix 132 at tag 2 or 10,
or 231 at tag 0 or 4. Vary the inlet ratio of a word over the positive
reals with zero inlet transverse coordinates. The resulting finite pure
guide contains the physical trajectory at inlet \(R=3/4\). Each row
acts on the guide's log ratio by a smooth increasing bijection. The
shape and derivative bounds apply to finite guides by induction from
the zero inlet, so for either suffix the optimizer lies in the common
window \([1.00125,1.00193]\).
[Structural comparison](../ch39-folded-pell-threshold.md) ·
[Guide curvature and optimizer](../ch39-folded-pell-profile-curvature.md)

The reverse cover is rebuilt from the five checked row sequences.
Each split contains every child with a nonempty native preimage. For a
suffix \(v\), the full guide and the pure \(v\)-guide are compared at a
common terminal ratio. Backward ratio intervals enclose the
predecessors of every ratio in the next interval for either guide.
Forward state bounds therefore hold for both guides throughout these
intervals. At the cut before \(v\) the componentwise difference is
bounded by \((1/4,M,M)\), with \(M=137/10000\). At each row, bound the
transverse Jacobian at the full guide's input ratio and use the pure
suffix guide's output log-ratio slopes to match the output ratio.
The side-row correction is bounded by \(e/(1\pm eh)\) times the
corresponding graph slope cap, where \(e=\eta/(2-\eta)\). The terminal
score gradient gives the error added to the pure guide's upper bound.

At fixed terminal ratio the log-score derivative in \(e\) is at most
\(-2/5\). Integrating and then maximizing on the common ratio window
transports an upper bound \(U\) at strength \(a\) to
\(U/[1+(2/5)(e(\eta)-e(a))]\) for \(\eta\ge a\) in the band. The
canonical complement has 3,151 leaves with transported upper excess
at most \(-10358425013\cdot10^{-50}\) at \(B\). Recompute the 62
remaining length-38 suffixes at \(B\) using rational trial inlets and
the same matched comparison on the \(10^{-60}\) grid. Their largest
upper excess is \(-226536882\cdot10^{-50}\). The row and DFA
conjugacies carry these bounds to the mirrored leaves. Every eligible
word of depth at least 38 reaches a closed leaf.
[Signed state bounds](../ch39-folded-pell-fixed-retention.md) ·
[Matched strength slope](../ch39-folded-pell-retention-slope.md)

At depths 3 through 37 the search permits a word to end at an internal
node, where its own pure-guide bound also applies. It tests both
orientations from native root 0. For each remaining word with bound
\(U>T\) at \(B\), strict excess requires
\(e(\eta)\le e(B)+(5/2)(U/T-1)\). Invert this bound and intersect
with \([B,C]\). The chart and homogeneous Pauli recurrences both
exclude strict excess on the resulting closed interval, including
at \(B\). The direct traversal covers all these depths using the
same reverse cover. Both recurrences check 137 rooted words, with
largest upper excess \(-1444632349\cdot10^{-15}\). The original R522
subset contains 2, 2, 2 and 6 words at depths 20, 23, 26 and 29,
respectively.

The JSON field named “r522_replay” reproduces the original R522 raw
report, including the original census metadata and all exact rational
trials and short-word interval endpoints. The checker verifies its
SHA-256 against the original report. The separate additional checks
record the direct replay for the other depths.
An observed Python 3.11.2 run took 71.274 seconds wall clock.

## Three to six consecutive blocks at the crossing

The R523 seat 3 result concerns every maximizing tagged backward itinerary at
the unique full accepted depth-tail crossing. At tag 10 its terminal word is
`12312312132132`, immediately preceded by three through six right-aligned
copies of `113223`. The tag-4 words are `21321321231231` and `223113`,
respectively. Words are written in chronological order, with the newest row
on the right.

```sh
python3 -EB experiments/ch39-omega-research/replay/ch39-folded-pell-global-tail/seven_blocks.py
```

This runs on the #3781 tree with the patch applied, using Python 3.10 or
later and the standard library. It uses the landed guide, matched transverse
transfer, DFA, and 62-pair certificate. The arithmetic grid has spacing
`1e-120`. The landed trial inlet encoding still has denominator `10^60`,
and the regenerated 62-pair report is checked against its original hash.
All new inlets come from a rational secant search. The proof of their
score bounds uses only the final outward intervals.

### Exact bracket and mathematical inputs

Let `T = 196/25` and let `eta_T` denote the full depth-tail crossing.
The open interval for this replay is `(a,b)`, where

```text
a = 0.1871010966621635361442339354994812366283408444686970436993084599703193
b = 0.187101096662163536144233935499481236628346385448
```

Here `a` is the R522 block separator verified by R523 seat 3. It
replaces the R521 lower endpoint ending in `844468618` with a larger
strict lower endpoint. The replay uses the R521 upper endpoint `b`.
It regenerates the global upper sign at `b` by closing the landed
62-pair cover there, with all three prepends at each split. The
complement is already strictly below threshold at the landed lower
endpoint and stays below by transport or terminal separation.

The mathematical inputs are the fixed definite-sheet seed `(2,1,1,-2)`,
the 64 J.5 addresses, normalized squaring after common retention
`c=1-eta`, and the fixed sheet-blind Bell readout. Use the band
`16257/20000 <= c <= 203233/250000` and the signed box
`[-1/4,1/4] x [0,M] x [-M,M]`, with `M=137/10000`. At terminal
ratio `R>0`, the squared score is
`H=4(1+R)^2(1-s^2)/((1+R^2)(1+t)^2)`.
The all-tag theorem identifies the positive fixed-strength and joint depth
tails with the same admissible tagged profiles and gives the uniform
matched-guide score error `5(7/10)^n` after `n` rows. It gives
fixed-strength approximation and joint profile continuity. The finite
DFA uses accepting tags `{0,2,4,10}`. The terminal separation theorem
leaves `132` at tags 2 or 10 and `231` at tags 0 or 4 as the only
threshold-eligible terminal triples. The optimizer for these profiles
lies in `[801/800,100193/100000]`, inside the common ratio range
`[5/6,6/5]` for the matched strength bound. The proof uses the guide
graph slope caps `(23/100,9/500,1/200)` in log ratio and the upper
curvature `-3/10` for the guide log score on `[3/4,4/3]`.
[Signed box](../ch39-folded-pell-fixed-retention.md) ·
[All-tag theorem](../ch39-folded-pell-all-tags-closure.md) ·
[Terminal separation](../ch39-folded-pell-periodic-attainment.md) ·
[Curvature and optimizer](../ch39-folded-pell-profile-curvature.md) ·
[Strength theorem](../ch39-folded-pell-retention-slope.md)

### Proof of the lower and upper block bounds

The verified landed cover at its lower endpoint includes every
threshold-reaching itinerary at every later strength in the comparison
band. Indeed, the strict cuts in the eligible terminal triples stay
strict under matched-strength transport, and terminal separation
applies throughout the band. Each of the 62 distinct canonical
length-38 words at tag 10 ends in the 32-row word
`(113223)^3 12312312132132`. The replay checks the right alignment in
every word and the swapped alignment at tag 4. Sixty-one pairs have
three copies visible in the cover and one pair has four. Thus every
maximizer at `eta_T` has at least three consecutive copies in its own
orientation.

At `a` a rooted edited itinerary has squared excess in
`[2092,2093] × 10^-65` in each orientation. At tag 10 it is a
left-infinite repetition of `113223` followed by
`323 (113223)^6 12312312132132`. The seed route `1112` reaches
the period's loop entry 14. At tag 4 the mirrored suffix is
`313 (223113)^6 21321321231231` and the route `111` reaches loop
entry 9. Each loop returns to its entry and each suffix reaches
its stated accepting tag. Thus every finite suffix of the itinerary
can be embedded in an accepted rooted word. The all-tag theorem then
realizes the profile at the trial ratio with the same strength.
The uninterrupted repeats have squared excess in
`[-781,-780] × 10^-65` at `a` and strict positive excess at the
earlier R521 lower endpoint. Their root routes are `111` to 9 at
tag 10 and `1112` to 14 at tag 4. The strict positive edited excess
and continuity imply `eta_T > a`.

For the seven-block upper bound, start with `(113223)^7 12312312132132`
and its mirror. The replay bounds the best score for each cylinder
at `a` over all older transverse states and the full optimizer
window. If the guide trial has upper score `G` and absolute log-ratio
slope bounded by `D`, curvature bounds the log score gain by
`5D^2/3`. Hence `G/(1-5D^2/3)` bounds the guide score throughout
the window. To bound the difference from a profile, the replay pulls
the ratio window back through positive row multipliers, propagates
componentwise differences from the pure guide using the signed-box
Jacobian, and applies the terminal score gradient. In the side-row
column for `h` it adds the guide graph slope times the absolute
log-multiplier derivative to rematch the output ratio.

Each of eight split nodes considers all three chronological
prepends. The 17 strict leaves cover all 27 three-row extensions
in each orientation without overlap. The exact cut tags agree under
the DFA mirror and the two closed-component parity classes
`{4,14}` and `{9,10}` swap at every row, making a compatible cut
available for each older prefix. The remainder of any older history
is covered by the uniform transverse error. The largest outward
leaf excess at `a` is at most `-540 × 10^-65`. At any greater
strength in the band, with `e(eta)=eta/(2-eta)`, the matched-strength
inequality bounds the score by the bound at `a` divided by
`1+(2/5)(e(eta)-e(a))`. It holds for the same itinerary and ratio,
and taking maxima preserves the bound. Thus the seven-block cylinders
stay strictly below threshold at `eta_T`, and every longer aligned
run contains one of those cylinders.

### Scope

The finite strict-excess supremum `eta_fin` is the supremum over
strengths admitting an accepted finite native word with `H>T`.
Fixed-strength approximation gives `eta_fin >= eta_T`.
Equality requires a finite-word upper bound for every allowed
`eta > eta_T`. Within the tail result the actual run length of
each maximizer remains open in `{3,4,5,6}), as do the maximizing
backward itineraries, ties and eventual periodicity after an edit.

## Rooted finite words at the refined upper endpoint

The R524 seat 3 supplement proves
\(S_w(\eta)^2<196/25\) for every nonempty finite native word \(w\)
and every \(\eta\in[B',1]\), where
\(B'=0.187101096662163536144233935499481236628346385448\).
The empty word attains \(196/25\) throughout. This calculation assumes the
same definite-sheet seed, 64 J.5 addresses, native pinching and normalized
squaring, and fixed sheet-blind \(ZZ+ZX+XZ-XX\) readout. Each word uses
one strength, with the physical inlet \(R=3/4\), \((s,t,h)=(0,0,0)\)
and chronological DFA root 0 accepting tags 0, 2, 4 and 10.

~~~sh
python3 -EBS experiments/ch39-omega-research/replay/ch39-folded-pell-global-tail/finite.py --refined
~~~

On the closed comparison band \([B',C]\), the common retention
\(c=1-\eta\) stays in \([16257/20000,203233/250000]\).
The structural restriction applies to equality as well as strict excess.
It excludes depths 1 and 2 and leaves the suffix/tag combinations
\(132\) at 2 or 10 and \(231\) at 0 or 4. Rejected DFA words have
\(|S|\le2\). The uniform ceiling is strict for nonempty words on \([C,1]\).
[Structural restriction and ceiling](../ch39-folded-pell-threshold.md)

The two finite modes use the same checkpoint arithmetic, reverse search and
guide comparison. The comparison uses the signed box
\([-1/4,1/4]\times[0,M]\times[-M,M]\), \(M=137/10000\), and the
matched guide log-ratio slope caps \((23/100,9/500,1/200)\).
The optimizer window is \([1.00125,1.00193]\). At the checked rational
inlets the terminal ratio is in \([3/4,4/3]\), where the log-score
curvature is at most \(-3/10\). An outward log-slope cap \(D\)
gives a log-score gain bound \(5D^2/3\). The fixed-terminal log-score
derivative in \(e=\eta/(2-\eta)\) is at most \(-2/5\) on
\(R\in[5/6,6/5]\), covering the common optimizer window.
[Signed state bounds](../ch39-folded-pell-fixed-retention.md) ·
[Curvature](../ch39-folded-pell-profile-curvature.md) ·
[Strength derivative](../ch39-folded-pell-retention-slope.md)

The refined mode verifies the archived bracket before using its upper
endpoint. It transports the five checkpoint trees to \(B'\) and
recomputes any unclosed depth-38 survivor and its unclosed descendants
using the shared guide and local Jacobian. Each open node splits into
every child with a nonempty native preimage. The mirrors exchange rows 1
and 2 and send \(h\) to \(-h\). The replay visits 2,254 canonical nodes,
closing 1,443 archived leaves and 60 new depth-39 leaves. Their upper
squared excesses are at most \(-327\cdot10^{-50}\) and
\(-2622685\cdot10^{-50}\), respectively. Independent forward counts
verify coverage at depth 39 from root 0 and from all cut tags. Every
longer eligible word has a depth-39 suffix in the checked partition.

Below depth 39, the search also allows a word to end at an internal
node and checks both orientations from root 0. A guide upper
\(U\ge196/25\) at \(B'\) confines a threshold-reaching strength to
\(e\le e(B')+(5/2)(U/(196/25)-1)\). The replay evaluates the resulting
closed strength interval from the physical seed in Pauli coordinates
\((x,a+b,a-b,z)\) on the \(10^{-75}\) grid. It checks 137 words in
137 rational cells. The largest upper squared excess is
\(-1444632349843104978909096\cdot10^{-30}\). Eighteen exact sample
trajectories check the Pauli recurrence against the native squaring
identities.

Writing \(L'\) for the refined lower endpoint, fixed-strength tail
approximation and the finite upper bound give
\(L'<\tau\le\sigma\le B'\) and
\(0\le\sigma-\tau<5.540979382\times10^{-42}\).
Equality \(\sigma=\tau\) remains open. A finite strict excess at
strength greater than \(\tau\) must occur in \((\tau,B')\).
[Fixed-strength approximation](../ch39-folded-pell-all-tags-closure.md)

The archived outputs have these SHA-256 hashes.

| Invocation | SHA-256 |
| --- | --- |
| `replay.py` | `08b6185fad1db60abfe55642ab7d49b110503a22ead4182c0efa0192ae9fb4b7` |
| `replay.py --refined` | `8f51c3b5a016d151cd4361b5fe523f8863144c236ca5c73fc0dace4ca82da333` |
| `finite.py` | `73cbe798192bdc6ce455e04113bdc80170e4da0fa1e0ce7a106a920c175de8c2` |

The comparison with the original R524 ledger removes its
`summary.r523_finite_original_result` field, which recorded a local
R523 result path. All mathematical rows and summary data have the same
serialization as the R524 ledger. R524 seat 3 joined batch flight
`6b1f3de4793501de6d9fdcc7`, attempt 1, supplied that ledger.
