# Positive period-26 returns in Pell class (5,1)

In the native model with definite-sheet seed `(2,1,1,-2)`, all 64 J.5
addresses and the fixed sheet-blind Bell readout, use one retention
\(c\) per history and strength \(\eta=1-c\). On the closed inherited
band \(c\in[0.812880400,0.812899099]\), 28 marked phases per
orientation have an actual positive return with \(L>14/5\) at their
individual fixed strengths. Every other phase is excluded at
\(L\ge14/5\). All 56 witnesses have least co-moving payload return
period and least payload-and-tag return period 26.

On the closed critical band
\[
c\in[0.812880400,0.8128989033378364638557660645006],
\]
there is no positive nonseed class (5,1) return at \(L\ge14/5\) in
either the fixed-strength accepted closure or the fiber of the
joint accepted word-graph closure. The exact marked orientations
are suffix `132` at tag 10 and suffix `231` at tag 4.

## Phase accounting

Class (5,1) has five cyclic row-3 runs and one direct switch between
the two side rows. Its 26 rows comprise 17 side rows and nine row-3
steps. At a closed-threshold nonseed point the physical suffix
comparison forces `132` or `231`. Positive predecessor decoding
recovers the marked chronology from the payload. The adjacent
row-3 repetitions in this class rule out tags 0 and 2. The row
exchange \(1\leftrightarrow2\) reflects the signed coordinate
\(h=d/v\), preserves \((c,R,W,t,L)\), and exchanges tags 10 and 4.
The same closed physical caps and return equations hold in the
joint graph fiber by continuity. [Threshold suffix comparison](../ch39-folded-pell-threshold.md#forced-three-row-suffix-near-the-threshold) · [Exact tags](../ch39-folded-pell-all-tags-closure.md#exact-tags-and-closure-transfer) · [Positive predecessor decoding](../ch39-folded-pell-periodic-attainment.md#return-structure-and-converging-cutoffs)

For the canonical orientation the ordinal orders the position of the
direct switch, the four positive gap lengths summing to eight, the
even-parity four-gap switch mask and the six positive side lengths
summing to 17. The final row-3 run has length one. This gives
\(5\binom{7}{3}2^3\binom{16}{5}=6{,}115{,}200\) marks before
the exclusions.

| Stage | New exclusions per orientation | Remaining per orientation | Remaining across both |
| --- | ---: | ---: | ---: |
| Census | | 6,115,200 | 12,230,400 |
| Uniform test | 4,704,871 | 1,410,329 | 2,820,658 |
| Station test | 69,812 | 1,340,517 | 2,681,034 |
| First interval cover | 1,227,241 | 113,276 | 226,552 |
| Strength-clipped interval cover | 113,236 | 40 | 80 |
| Directed return refinement | 12 | 28 | 56 |
| Closed critical band | 28 | 0 | 0 |

The first four exclusion stages use the accepted R515–R517
eliminations as premises. The replay joins the original station mask
and survivor rosters at exact ordinals, checks the counts by stratum
and reruns the complete final 40-phase refinement. It lifts all
11,872 inherited boxes from grid \(10^{12}\) to \(Q=10^{16}\).
The resulting trees have 135,959 closed splits, 9,817 strict leaves
and 138,014 open leaves per orientation. Each split keeps its shared
midpoint, and the score test rejects only when its outward upper
bound on \(25W(1+R)^2/(1+R^2)-49(1+t)^2\) is strictly negative.
The replay verifies the full tree, witness subbox containment
and all six original mathematical output digests. [Phase counts](inputs/phase-strata.tsv) · [Directed search](search.cpp) · [Tree audit](audit.py)

## Rooted witnesses at fixed strength

Write \(R=v/u>0\), \(W=u^2+v^2\) and \(h=d/v\). A witness
specifies an exact rational \(R\) and a rational box in
\((c,W,t,h)\) enclosing the unique zero of the four return
residuals. These are the block ratio multiplier minus one and
the final-minus-initial differences in \(W,t,|h|\). The block
returns the side sign as well. The retained payload is reconstructed
from \(u=\sqrt{W/(1+R^2)}\), \(v=Ru\), \(d=vh\) and
the tuple \((u,v+d,v-d,1-t)/(1+t)\). Its strength interval is
\([1-c_{\rm hi},1-c_{\rm lo}]\).

For the canonical boxes a nonsingular diagonal matrix \(D\)
makes the map \(x\mapsto x-DF(x)\) send each box into its own
interior. The minimum inward margin is \(118/Q\).
The replay also bounds the derivative norm of the map strictly
below one in the sup norm weighted by the four box widths.
The contraction theorem isolates a single actual root in each
box, and row exchange gives its signed mirror. The replay checks
the initial cone and disk, positivity and the signed cuts along
the whole orbit. Every root has \(L^2-196/25>3/10^{13}\).
[Root isolation](certify-roots.cpp) · [Physical and addressed checks](native_witness.py)

| Suffix | Exact tag | Stable image of block | Connector from tag 0 | Least payload and exact-tag return |
| --- | ---: | --- | --- | ---: |
| `132` | 10 | \(\{10,14\}\) | `112` | 26 |
| `231` | 4 | \(\{4,9\}\) | `11` | 26 |

The block fixes its stable image pointwise. At the root's own
\(c\), use steering at tag 0 followed by the connector and
\(j\) copies of the marked block \(b\). The steering words
`31`, `3231` and `21` lift to addressed loops at the identity
frame. The replay supplies a native lift of the connector and
first block to a positive Bell frame and an addressed 26-step
loop from that same frame. At each \(j\), fixed-strength
steering can match the terminal log ratio arbitrarily closely.
The periodic root and the steered word are each within
\((7/10)^{26j}/4\) transversely of their own matched guide.
Continuity of the guide for each finite suffix then gives
arbitrarily deep accepted approximations at exactly the root's
strength, tag and positive frame. The same sequence gives joint
depth-tail membership. The steered prefix can depend on \(j\).
Convergence along one finite-entry repetition remains open.
[Fixed-strength steering and matching](../ch39-folded-pell-all-tags-closure.md#exact-tags-and-closure-transfer)

The coprime row counts 17 and 9 force primitive chronology, and
all 56 marked words have distinct cyclic rotation classes.
Unique positive predecessor decoding makes every payload return
length a multiple of 26, and one addressed block returns the
payload and the exact tag. The boxes for ordinals 5961366 and
5965734 overlap. Their different backward itineraries exclude
a shared root at the same strength. The use of exact integers
preserves the ratio numerator 10012910034663437 for ordinal
5322344. [Return structure](../ch39-folded-pell-periodic-attainment.md#return-structure-and-converging-cutoffs)

## Closed exclusion and strength bounds

The smallest lower retention endpoint of the full open-leaf
cover is \(8128989061890714/Q\), at ordinal 5545221, inherited
root 73, binary node 24. This endpoint is strictly above the
critical band's upper retention by
\(0.0000000028512349361442339354994\). Thus every open leaf
is disjoint from the closed critical band, including at
\(L=14/5\). The earlier finite lower strength
\(0.1871010966621\) already gives a positive retention gap of
\(14255857/5000000000000000\) against the same complete cover.
[Earlier finite witness](../ch39-folded-pell-finite-excess.md)

The witness retention hull is
\([0.8128989082148880,0.8128990979977876]\), recording
existence at individual retentions. To bound the class strength
supremum on the inherited band, intersect the complete cover with
\(c\le0.8128989082000000\). The 140 intersecting canonical leaves
give 413 closed splits and 553 strictly excluded score leaves.
The minimum strict score-test margin is \(2811/Q\).
Compactness of the finite union of closed input boxes and
continuity of the return equations make the resulting class cap
\(\eta<0.1871010918000000\) strict even for the supremum.
Ordinal 6070213 gives a witness at a strength in
\([0.1871010917850504,0.1871010917851120]\), for
`22333322222223311311132132` at tag 10 and
`11333311111113322322231231` at tag 4.
Clipping at the upper retention endpoint of that witness leaves
only this ordinal per orientation. The exact class supremum is
open. [Closed refinement](refine.cpp)

Let \(\eta_{\rm fin}\) be the supremum over strengths that
admit a finite native word with \(L>14/5\). The replay checks
the six-row edited profile
`11322311322312312312132132` with left-infinite period `123`
and its mirror at strength \(a=0.1871010966621635361442339354994\).
The original direct-inlet endpoints straddle the prescribed
terminal ratio. Matching through 386 rows encloses
\(L^2-196/25\) in
\([1583689440795986105904,1583689440795986105905]/10^{52}\).
The rooted tags and fixed-strength closure give a sufficiently
close finite word with strict excess, and continuity of that
word gives \(\eta_{\rm fin}>a\). The inherited all-depth
ceiling at \(0.1871196\), the closed endpoint comparison
leaving only the seed at equality, and uniform seed isolation
give \(\eta_{\rm fin}<0.1871196\) by compactness. This open
finite-strength bracket yields the closed retention band used
here. [Exact edited input](inputs/edited-lower.json) · [Uniform ceiling](../ch39-folded-pell-threshold.md#revised-uniform-ceiling) · [Uniform seed isolation](../ch39-folded-pell-periodic-attainment.md#return-structure-and-converging-cutoffs)

The **full positive accepted depth-tail threshold** concerns the
crossing of the maximum squared tail score with \(196/25\).
The separately audited full-tail closed cover gives the open bracket
\[
(0.18710109666216353614423393549948123662834,\;
 0.187101096662163536144233935499481236628394184).
\]
Its positive left endpoint also gives a strict finite lower bound
by fixed-strength approximation and word continuity. The tail's
negative right endpoint leaves a finite-word upper-bound question
because the comparison at finite depth has a positive error.
Equality of the two global strengths, the exact full-tail
maximizing itinerary and finite attainment at the critical
strength remain open. The narrow bracket uses the separate
full-tail result. The class replay checks the wider closed
retention band above. [Depth-tail profiles and finite comparison](../ch39-folded-pell-all-tags-closure.md#suffix-profiles-and-a-finite-depth-score-envelope)

## Replay

From the repository root with Python 3.11+, GNU gzip and a
C++17 compiler supporting signed 128-bit integers and UBSan, run

```sh
python3 -B experiments/ch39-omega-research/replay/ch39-folded-pell-period26-class-5-1/replay.py
```

Add `--reference` to use independent signed rounding and
four-endpoint interval products. Both paths regenerate the
same certificate. The JSON reports phase accounting, closed
exclusion, each isolated box on grid \(10^{16}\), and every
marked word, exact tag, entry address sequence and return loop.
The replay uses the existing native address construction in
the repository, including the adjacent quantum-geometry replay
directory. The packaged inputs include the original exact
integer and rational data. Large branch trees are regenerated
and checked against the retained mathematical output digests.
