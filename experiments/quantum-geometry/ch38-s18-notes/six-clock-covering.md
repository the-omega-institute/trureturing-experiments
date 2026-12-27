# How well 380 zeta zeros can set six clocks

Section 38.18.4 prescribes the readings of six prime clocks and asks how close the zeros number 270 to 649 of the zeta function can come to them. This note proves the three covering radii. `six-clock-covering.cpp` proves that finitely many cubes cover the torus, with exact integers. `six-clock-covering.py` computes the phases with interval arithmetic, checks the hardest targets, and identifies the exact values.

## 1. Statement

Let $\Phi(g)=\bigl(\frac{g\log p}\pi\bmod1\bigr)_{p=2,3,5,7,11,13}$. For a finite set $F$ of points of the torus, the covering radius is the maximum over all targets of the distance to the nearest point of $F$. The distance is the largest of the six circular distances, in turns. Braces denote the fractional part.

| available readings | number | covering radius |
| --- | ---: | --- |
| $\Phi(\gamma_j-\gamma_{i_0})$, fixed $i_0$ | 380 | $\frac12\{(\gamma_{638}-\gamma_{400})\frac{\log2}\pi\}=0.30008512564247557\ldots$ |
| $\Phi(\gamma_j-\gamma_i)$, all ordered pairs | 144400 | $\frac12\{(\gamma_{272}-\gamma_{334}+\gamma_{353}-\gamma_{466})\frac{\log7}\pi\}=0.15187541187740421\ldots$ |
| $\Phi(\gamma_j-\gamma_i)$ with $i\le j$ | 72390 | $\frac12\{(\gamma_{437}+\gamma_{541}-\gamma_{370}-\gamma_{594})\frac{\log7}\pi\}=0.17343098644700273\ldots$ |

In the first line the choice of $i_0$ only translates the set $F$.

## 2. Critical radii

**Lemma.** Twice the covering radius of $F$ is the length of a directed arc between two coordinates $x_d,y_d$ of points $x,y\in F$ in the same direction $d$.

*Proof.* The closed cubes of radius $r$ around the points of $F$ cover the torus if and only if they cover every open box that the faces of the cubes cut out, because a finite union of closed cubes is closed. As long as no two opposite ends of the intervals $[x_d-r,x_d+r]$ meet, the cyclic order of all ends in each direction does not change with $r$, nor does the set of cubes that contain a given box. So the property changes only at a value of $r$ for which $x_d+r=y_d-r$ modulo 1. $\square$

**From integers to zeros.** Let $Q=2^{48}$ and round all phases $\gamma_n\log p/\pi$ down to multiples of $1/Q$. Each coordinate of a point of $F$ changes by less than $1/Q$, so the covering radius also changes by less than $1/Q$. For the rounded sets the radii are $C/(2Q)$ with
$$C=168932907502861,\qquad 85498256042227,\qquad 97632965742152.$$

*Upper bound.* The torus is divided into $32^6$ closed cells. The program marks the cells that lie in a single cube, first with a grid that includes the rounding to nodes, then with the exact integers. For the remaining cells it chooses a cube that meets the cell, removes the common part and continues with at most twelve boxes. All comparisons use integers. This settles all cells. In the second case 9949434 cells remain after the first step, of which 157930 need more than one cube.

*Lower bound.* The program contains a target for each case. All rounded points have at least the distance $C/(2Q)$ from it.

*Exact value.* By the lemma twice the true radius is the length of a directed arc between two points in one coordinate. The corresponding rounded arc has a length of $C/Q$ with an error of less than $4/Q$. A search over all pairs of points in all six directions finds only arcs with one common formula in $\gamma_n$. This is the formula in the table. $\square$

## 3. The hardest targets

For ordered pairs a hardest target is approximately
$$(0.52332737,\ 0.72381534,\ 0.63780118,\ 0.25772117,\ 0.14012588,\ 0.19161433).$$
Only the pairs $(272,466)$ and $(334,353)$ reach the distance $0.151875\ldots$ They do so from both sides of the clock 7, and the other five clocks have a margin.

If the start must not come after the end, only $(370,541)$ and $(437,594)$ reach the distance $0.173430\ldots$ of a hardest target, again in the clock 7. For the negative of this target the nearest pair is $(274,275)$, with the distance $0.09951176742037\ldots$

If a target $x$ and its negative $-x$ count as the same observation, the attainable error is $\min(d(x,F),d(-x,F))=d(x,F\cup(-F))$, because $x\mapsto-x$ is an isometry. For the pairs with $i\le j$, $F\cup(-F)$ is the set of all ordered pairs. So the radius is again $0.151875\ldots$

First posted as discussion comments on the book repository.
