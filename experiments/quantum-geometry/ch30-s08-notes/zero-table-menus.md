# Identifying a zero ordinate from four preturns when one pair is corrupt

This note supports the paragraph "A finite table of actual zero ordinates gives an error tolerance in the units of the readings" in section 30.8.3 of *Geometric Intuition for Quantum Computing*. The selection rule has a written proof. The comparison of all menus is a numerical certificate in ball arithmetic. Neither is a Lean verification.

## Model

For a prime $p$, a height $g>0$ and a preturn number $j\in\lbrace0,\dots,8\rbrace$ the reader returns the pair

$$
P_\pm=\frac{15\lvert\sin\tau\rvert}{34\pm16\cos\tau},\qquad\tau=2g\log p+j\beta,\qquad\cos\beta=-\tfrac7{25},\ \sin\beta=-\tfrac{24}{25}.
$$

A *menu* is a prime and four different preturn numbers. The hidden height is one of the twelve ordinates $\gamma_{643},\dots,\gamma_{654}$ of zeta zeros in $[992,1008]$. One of the four pairs of readings may be replaced by arbitrary numbers. Every coordinate of the other three pairs has error at most $\varepsilon$.

## When two candidates share a report

For heights $g,g'$ let $D_j$ be the larger of the two coordinate differences at preturn $j$, and let $D_{(2)}$ be the second smallest of the four numbers $D_j$ of the menu.

**Lemma.** The heights $g$ and $g'$ can produce the same report exactly when $D_{(2)}\le2\varepsilon$.

*Proof.* If both explain a report, each excludes at most one pair as corrupt. At least two pairs are honest for both, and there $D_j\le2\varepsilon$ by the triangle inequality. Conversely take two preturns with $D_j\le2\varepsilon$. Report the coordinatewise midpoint at these two. At a third preturn report the reading of $g$, at the fourth that of $g'$. Each height then explains the report with one corrupt pair. $\square$

So a menu identifies the zero for all $\varepsilon$ below its *critical radius*, the minimum of $D_{(2)}/2$ over the 66 pairs of zeros, and fails at that value.

If each candidate may also move its height by at most $\delta$, one shift per candidate shared by its four preturns, the critical radius is the minimum of $D_{(2)}/2$ over all shifts as well.

## Results

The program works with 192-bit balls and refuses to continue when a comparison is undecided.

- The zero counts at 992 and 1008 are 642 and 654, counted with multiplicity, so the ordinates in the window are numbers 643 to 654. The twelve computed ordinates are separated.
- For the primes $2,3,5,7,11,13$ and all $\binom94=126$ sets of four preturns, 756 menus in total, the critical radius is computed over all 66 pairs.
- The largest critical radius is $0.02318143427\ldots$. It is reached by $p=2$ with preturns $\lbrace0,1,6,8\rbrace$ and with $\lbrace1,5,6,8\rbrace$ and by no other menu. In both cases the deciding zeros are 645 and 651, and the deciding difference is the one at preturn 6. Hence the two radii are the same number. The remaining 754 menus stay below $0.022267924$.
- With height shifts $\delta=0.001$ the critical radius of both menus is $0.02277449154\ldots$. The other 754 menus are already below this value without shifts, and shifts can only lower a radius.
- Half the gap between zeros 643 and 644 is $0.242942310355\ldots$, the smallest among neighbours in the table. The following paragraph of the book uses this value.

*The case with shifts.* For the pair 645, 651 the reading difference at preturn 6 has, for one label, a fixed sign over the whole box of shifts. It is monotone in both heights and least when both are shifted down by $0.001$. This gives a lower bound for $D_6$ on the box, equal to $D_6$ at that corner. At least two of the other three preturns have larger differences on the whole box. Therefore $D_{(2)}$ is bounded below by the corner value, and at the corner it equals that value. For the other 65 pairs the box is cut into smaller boxes until the enclosures show a larger $D_{(2)}$.

The computation of the ordinates and of the zero counts relies on the ball-arithmetic routines of FLINT.

## Replay

~~~sh
python -B experiments/quantum-geometry/ch30-s08-notes/zero-table-menus.py
~~~

Needs python-flint 0.9.0. About one second, 14 checks.

First posted as a discussion comment on the book repository.
