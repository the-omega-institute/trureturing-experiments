# Exclusion at high spread and high smallest square

At trial $`3583/250`$, the least-spread pencil can be restricted to
$`y\lt87/200`$ and $`f\lt173/1250`$. Here $`f`$ is the smallest
undeleted square at the original mark $`5427/20000`$. Both excluded
tails include their threshold and cover every physical $`q,L`$. The
high-spread exclusion selects the separate reference mark $`2097/10000`$
in the same pencil.

## Marked cost and the two witness directions

Let $`a_0=167/1250`$, $`t`$ be the selected mark and $`R`$ be the sum
of the four undeleted squared singular values less two. Write
$`R=1-a_0-t-y+z`$, where the least-spread Rayleigh bound gives $`z\ge0`$.
The [latitude budget](orthogonal-latitude.md) is bounded above by
$`B(y)=(25/24)((4a_0)^2-y^2)`$. For $`y\ge3/10`$, the marked center
contributes at least $`F+kE`$ with $`k=100/3033`$. The weaker coefficient
$`20/621`$ holds down to $`y=0`$. Here $`F`$ is the trace defect and
$`E`$ the fourth-minor square sum from the latitude budget.

When every undeleted square is at least $`b`$, the ordered residual
spectrum is majorized by one of two vectors of the same sum. For
$`2b\le R\lt1`$ use $`(1,1,R-b,b)`$. Its first two partial sums
saturate the unit cap and its third saturates the lower bound on the
last square. For $`3b-1\le R\le2b`$ use $`(1,1+R-2b,b,b)`$.
Its first partial sum saturates the unit cap and the next two
saturate the lower squares. Making a pair of squares less equal at
fixed sum reduces each elementary symmetric polynomial. The
coefficient of the pair product is a nonnegative elementary
symmetric polynomial in the other squares. This gives a lower bound
on $`F+kE`$ for each branch.

The [rank and phase estimates](two-coupled-directions.md) supply two
orthogonal perpendicular directions with top-three deficit at least
$`D`$ after verifying the gap and a common lower bound on the fourth
marked singular square. The two pure fourth-power terms have disjoint
phase characters and contribute to the same latitude budget. If
$`z\le y`$ their combined credit is bounded below by

$$
\frac{12500}{21231}(1-D)
\left[-2a_0+\frac{y-z}{2}+2D-\sqrt{\frac54 z(2y-z)}\right]_+.
$$

The trace term follows by bounding the traceless perpendicular
compression of the centered coefficient Gram by
$`\sqrt{(5/4)z(2y-z)}`$ in Hilbert–Schmidt norm. The traceless part of
the rank-two projector in that four-dimensional space has norm one.

## Closed rational checks

- For $`y\ge87/200`$, the strict spectral count bounds and rank-three
  obstruction force a reference crossing. The marked and perpendicular
  spectral-gap inequalities hold throughout the tail. At
  $`y\ge447/1000`$ the marked cost alone exceeds the budget.
  On $`y\in[87/200,447/1000]`$, the marked budget caps $`z`$ at
  $`1184788819/86200680000`$. Splitting at $`z=9/1000`$, each strip
  first bounds the smallest undeleted reference square and then
  retains both perpendicular witnesses.
- For the original mark, setting $`b=173/1250`$ makes the two packed
  branches meet at $`R=2b`$. The left branch decreases and the right
  branch increases. Four closed $`y`$ intervals cover
  $`[0,87/200]`$. The marked budget permits the packed join in the
  narrow middle interval. There it forces $`z\lt1/50000`$ and the
  two-witness credit closes the remaining gap.

The replay checks the rational endpoint inequalities, the square-root
enclosures and the phase bounds. It reads the pinned harmonic
coefficients and comparison from the existing two-direction verifier.
The global trial remains open below both cuts.

~~~sh
set -o pipefail
python3 -IBS verify_high_spread_and_f_tail.py | cmp - high-spread-and-f-tail.exact.json
~~~

[Exact replay](high-spread-and-f-tail.exact.json)

[Lower reference crossing and the joined spread exclusion](reference-spread.md)
