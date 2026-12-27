# The shortest strip window that excludes vertical shifts up to 495 rows

This note supports the paragraph "Reading the route from a finite strip window (MODEL)" in Section 30.9.2 of *Geometric Intuition for Quantum Computing*. Part A checks the detector bound. Part B checks the word lengths 1360 and 1361. The strip words of part B are also used in [strip-total-count-fit.md](strip-total-count-fit.md) and [strip-row-fault-window.md](strip-row-fault-window.md).

## A. One row has one route

**Clock gap.** The one-turn waist route has legs with half-angle tangents $1/3,3/14$, the two-turn route has $1/18,1/21,11/24$. Both have total half-angle tangent $23/39$, so equal length. The product of the leg cosines is $748/1025$ for one turn. For two turns the end overlap is the product of the three cosines plus the product of the first and third sines, and it is $748/1025$ as well. A normal clock that is reset with unit gain at each join reads $-\sum\log\cos$ over the legs. The two readings differ by the logarithm of the ratio of the cosine products, $\Delta=\log(3757/3325)$.

**Model.** The ray angle at the prime $p$ is $\theta_p=\gamma(c+b)\log p+\phi$ with $\gamma\in[43.327072,43.327074]$ and $\lvert b\rvert\le0.0018$. The two analyzers give $e^{4i\theta_p}$ (see section 4 of [strip-direction-xor.md](strip-direction-xor.md)). The recovered angle $4\theta_p$ has circular error at most $0.6$ in each fit. The biases $b$ and the mounting angles $\phi$ of the two fits are chosen independently, and each is shared by the primes $7,11,19,29$. One prime may be missing.

**Claim.** No report can be fitted by both routes.

*Proof.* Let two fits, one for each route, match the same report. At every surviving prime both centres lie within $0.6$ of the recovered angle, so they differ by at most $1.2$ on the circle. The difference of the centres is $4\gamma(\Delta+t)\log p$ plus a constant that does not depend on $p$. Here $t$ is the difference of the biases, $\lvert t\rvert\le0.0036$. So the points $4\gamma(\Delta+t)\log p$ for three surviving primes lie in a closed arc of length $2.4$.

Put $\kappa=4\gamma(\Delta+t)$. For three primes the shortest covering arc has length $2\pi$ minus the largest cyclic gap. For each triple and for the whole interval of $\kappa$, the program encloses the number of full turns of each $\kappa\log(p/p_0)$, where $p_0$ is the smallest prime of the triple. The number of turns is constant and the three residues stay in one strict cyclic order. Each gap is then a linear function of $\kappa$, and its enclosure bounds the arc from below:

| surviving primes | arc longer than |
| --- | --- |
| 7, 11, 19 | 3.0032 |
| 7, 11, 29 | 2.7159 |
| 7, 19, 29 | 3.3507 |
| 11, 19, 29 | 2.40478 |

All four exceed $2.4$, a contradiction. $\square$

The enclosure of $\gamma$ is an input of the model. It contains the eighth positive zero ordinate $43.327073\ldots$; the program does not compute this ordinate.

## B. The strip word and its periods

Write 0 for $S$ and 1 for $M$. The substitution is $\sigma(0)=0^71$, $\sigma(1)=0^61$. Put $a=4-\sqrt{15}$, so $a+a^{-1}=8$.

**Lemma 1.** The infinite word $w_i=\lfloor(i+1)a\rfloor-\lfloor ia\rfloor$, $i\ge0$, satisfies $\sigma(w)=w$. Its finite factors are exactly the factors of the words $\sigma^k(0)$.

*Proof.* The number of ones among the first $n$ letters is $\lfloor na\rfloor$. So the $j$-th one has the (one-based) position $\lceil j/a\rceil=\lceil8j-ja\rceil=8j-\lfloor ja\rfloor$. The images of the first $j$ letters of $w$ have total length $8j-\lfloor ja\rfloor$, because a letter 1 gives one tile less. Each image ends with its only one. So the $j$-th one of $\sigma(w)$ is at the same position, and $\sigma(w)=w$. The word $w$ starts with 0. Hence every $\sigma^k(0)$ is a prefix of $w$, and the lengths tend to infinity. $\square$

**Lemma 2.** $w$ has at most $n+1$ factors of length $n$.

*Proof.* The factor at position $i$ depends only on the fractional part $t$ of $ia$. It is constant for $t$ in the intervals into which the points $-ja\bmod1$, $0\le j\le n$, cut the circle. There are $n+1$ points. $\square$

**Claim.** A stack of rows whose signs are $d$-periodic can contain a window with the signs $v$ of length $n>d$ if and only if $v_{i+d}=v_i$ for $0\le i<n-d$. Among the factors of length 1360 one satisfies this for $d=433$, and no other pair of factor and $1\le d\le495$ does. For length 1361 no factor and no $1\le d\le495$ satisfy it.

*Proof.* The criterion is immediate: a $d$-periodic word satisfies it, and conversely $v$ is continued periodically from its first $d$ letters. The program writes out $\sigma^5(0)$, with 30744 letters, and compares it with the floor formula. It finds 1361 factors of length 1360 and 1362 factors of length 1361. By Lemma 2 these are all factors. The program then tests the criterion for each factor and each $d\le495$. The witness of length 1360 starts at the zero-based position 2977. $\square$

In the strip model a vertical shift by $d$ rows is a symmetry of the stack if and only if the signs are $d$-periodic. This follows from the lack of translation periods and reflection symmetry of the row, which is proved in the section. So a clean window of 1361 rows excludes all periods from 1 to 495, and 1360 rows do not suffice.

## C. Checks

`python3 experiments/quantum-geometry/ch30-s09-notes/strip-short-period-window.py` uses rational enclosures of the logarithms and of $\pi$ for part A and exact integers for part B.

First posted as a discussion comment on the book repository.
