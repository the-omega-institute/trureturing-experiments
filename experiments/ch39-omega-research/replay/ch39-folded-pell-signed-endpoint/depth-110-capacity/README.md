# Depth-110 candidate ceiling for rooted Pell words

At the full accepted depth-tail crossing \(\tau\), the capacity screen
bounds the number of depth-110 candidates for strict rooted squared-score
excess over \(196/25\). The physical root is 0. The calculation inherits
the native seed, transverse invariant box, closed strength bracket, closed
terminal ratio interval \(J\), matched comparisons with admitted tails
\(D\) and \(E\), and signed reduction from the 58 length-74 suffixes to the
260 length-76 survivors. The exact scope and inherited premises are in the
pinned `screen-input.json`. The existence and count of strict exceedances
at depth 110 remain open.

| Center rows in the 34-row prefix | Archived ceiling | Combined ceiling |
| ---: | ---: | ---: |
| 8 | 1,218,432,249,586,816 | 49,399,283,436,698 |
| 9 | 17,599,466,295,121,920 | 787,915,892,131,932 |
| 10 | 90,197,486,020,801,280 | 3,271,400,892,353,790 |
| 11 | 211,195,156,516,655,104 | 6,878,402,251,623,798 |
| 12 | 202,394,569,074,753,536 | 6,896,668,835,809,625 |
| 13 | 62,220,861,554,876,416 | 2,597,100,400,889,095 |
| Total | 584,825,971,711,795,072 | 20,480,887,556,244,938 |

Every charged join has physical tag 4. The screen removes at least
564,345,084,155,550,134 joins from the archived charged population.

## Proof of the count

Fix one retention \(c=1-\eta\) for the entire word and put
\(e=(1-c)/(1+c)\). A center row multiplies \(R\) by \(c\). A side row
with sign \(\sigma\) multiplies it by \((1+\sigma eh)/(1-e)\), where
\(h\) is taken before that row. A length-34 prefix with \(k\) center rows
therefore has

\[
R=B_k(c)\prod_{\mathrm{side\ rows}}(1+\sigma eh),
\qquad
B_k(c)=\frac34 c^{2k-34}\left(\frac{1+c}{2}\right)^{34-k}.
\]

The derivative of \(\log B_k\) has numerator \(2k-34+kc\) and positive
denominator \(c(1+c)\). Evaluating \(B_k\) at the rational endpoints and
any interior zero of that numerator bounds the whole range. Every gain
is positive and at most \(6/5\) over the invariant box, so
\([0,(3/4)(6/5)^{34}]\) encloses all prefix ratios. For each nonempty
trailing context of up to five rows, propagate the landed transverse
recurrence from the invariant box using this ratio enclosure. For the
empty context use the exact transverse seed. Take each side correction
\(\log(1+\sigma eh)\) on an outward grid of denominator \(10^{24}\).
For \(u=1+\sigma eh\), the first 12 terms of the expansion of
\(\log u\) in \(x=(u-1)/(u+1)\) have an absolute remainder bounded by
\(2|x|^{25}/(25(1-|x|^2))\). The same log enclosure applies to the
necessary inlet divided by the range of \(B_k\). Both enclosures
contain the values obtained by each admissible fixed \(c\).

At each prefix length, partition words by physical DFA state, trailing
context, center count and the balance of consecutive side rows. The
balance adds \(+1\) on 11 or 22, \(-1\) on 12 or 21, and zero on every
other transition. Appending a labeled row partitions each destination
cell by predecessor cell and row. Add the incoming cardinalities and
take the hull of their shifted log intervals. Starting with the seed
gives the exact cardinality of each cell and an outward enclosure for
every word in it. The replay verifies this recurrence by enumeration
through length seven and checks the complete length-34 cardinalities
against \(\binom{34}{k}2^{34-k}\).

At a join, physical tag 4 uses the reflected suffix and the reflected
three-row trailing context when looking up an archived conditioned
inlet. The broad inlet applies where the report supplies no conditioned
one. The landed DFA supplies the physical preimages. In this census a
34-row prefix from root 0 ends in the even class, which accepts the
reflected suffixes at tag 4. The canonical suffixes reach tag 10 only
from the odd class.

A full word fixes its physical tag, its length-76 suffix, and its
prefix center count. Within that stratum its prefix fixes the cell.
Charge the whole cell if its log interval meets the necessary inlet
interval, including endpoint contact. If the archived charge is \(A\)
and the new charge is \(N\), a word surviving both screens belongs to
an intersection of size at most \(\min(A,N)\). Summing these minima
over the disjoint strata gives the ceiling in the table.

## Exact replay

Use Python 3.10 or later with assertions enabled. The replay checks the
SHA-256 digest of each of the four input reports and the existing native
census, signed recurrence, interval arithmetic and native transitions.

| Report | Source |
| --- | --- |
| [Screen scope and model](input/screen-input.json) | Depth-110 two-row screen |
| [Signed survivors and counts](input/previous/report.json) | Depth-110 two-row screen |
| [Tight-gap report](input/inputs/tight-gap-3794.json) | [Experiments #3794](https://github.com/the-omega-institute/trureturing-experiments/pull/3794) |
| [Finite-depth report](input/inputs/finite-100-3795.json) | [Experiments #3795](https://github.com/the-omega-institute/trureturing-experiments/pull/3795) |

The signed-survivor report and screen scope are pinned outputs of the
earlier two-row screen. The source paths recorded in that scope refer
to the earlier working directory. This replay starts with the four
reports in the table. Use the replay tree at this commit to obtain
the depth-110 files.

Run from this directory.

~~~sh
python3 -IBS replay.py input > depth-110.json
printf '%s\n' '2af8feeee5eb8bc1645b714272bdc81d07e2a78658f0a8453fa1f0c1cd22ac14  depth-110.json' | sha256sum -c
~~~
