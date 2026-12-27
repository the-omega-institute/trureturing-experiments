# Worst height error in a closed window with one corrupt block

This note supports the first sentences of the paragraph "The two menus lose accuracy in different ways" in section 30.8.3 of *Geometric Intuition for Quantum Computing*: the exact error of the triple $(2,3,5)$ and the quadruple $(2,3,5,7)$ just past their thresholds, the formula with coordinate noise, and the jump of the small-noise amplification. The proofs are written by hand. The numbers are certified in ball arithmetic. This is not a Lean verification.

## Model

For a prime $p$ put $h_p=\pi/(2\log p)$. The block of $p$ returns

$$
F_p(g)=\left(\frac{15\lvert\sin\tau\rvert}{34+16\cos\tau},\frac{15\lvert\sin\tau\rvert}{34-16\cos\tau}\right),\qquad\tau=2g\log p=\pi g/h_p .
$$

A *menu* is a set of $N$ primes. The unknown height $g$ lies in $I=[c-r,c+r]$ with $0 < r < c$. One block may be replaced by arbitrary values. The coordinates of the other blocks have error at most $\varepsilon\ge0$. Let $R(\varepsilon)$ be the least possible worst-case error of a rule that estimates $g$ from the report.

The points $jh_p$ with integer $j$ are the *folds* of $p$.

## Reduction to pairs of heights

Put $m=N-2\ge1$. For $g,z\in I$ let $D_{(m)}(g,z)$ be the $m$-th smallest of the $N$ numbers $\lVert F_p(g)-F_p(z)\rVert_\infty$.

**Proposition 1.** $R(\varepsilon)=\frac12\max\lbrace\lvert g-z\rvert:g,z\in I,\ D_{(m)}(g,z)\le2\varepsilon\rbrace$.

*Proof.* Two heights that explain one report share at least $N-2$ honest blocks, and each of these has $\lVert F_p(g)-F_p(z)\rVert_\infty\le2\varepsilon$. Conversely, if $m$ blocks satisfy this, report the coordinatewise midpoints there, the reading of $g$ in one remaining block and that of $z$ in the other. Both heights explain this report. No rule can be closer than $\lvert g-z\rvert/2$ to both, which gives the lower bound. For the upper bound, the heights in $I$ that explain a given report form a compact set. Estimate the midpoint of its least and greatest element. These two elements are an admissible pair, so the error is at most half their distance. The set of admissible pairs is compact and contains the diagonal, so the maximum exists. $\square$

For four primes $m=2$, which is the form used in the book.

## Exact honest readings

**Lemma 2.** $F_p(g)=F_p(z)$ for $g,z>0$ exactly when $g-z\in2h_p\mathbb Z$, or $g+z\in2h_p\mathbb Z$, or both $g$ and $z$ are folds of $p$.

*Proof.* If the readings are nonzero, their ratio determines $\cos\tau$, hence $\tau$ up to sign modulo $2\pi$, and $\cos\tau$ determines the readings. They vanish exactly at $\tau\in\pi\mathbb Z$. $\square$

For different primes $h_p/h_q=\log q/\log p$ is irrational.

**Proposition 3 ($m=1$, $\varepsilon=0$).** Let $\delta_p$ be the distance from $c$ to the nearest fold of $p$. Then $R(0)$ is the maximum over the menu of

$$
\max\left\lbrace0,\ h_p\Bigl\lfloor\frac r{h_p}\Bigr\rfloor,\ r-\delta_p,\ \frac{h_p}2\Bigl(\Bigl\lfloor\frac{c+r}{h_p}\Bigr\rfloor-\Bigl\lceil\frac{c-r}{h_p}\Bigr\rceil\Bigr)\right\rbrace .
$$

*Proof.* The three nonzero terms are the largest half-distances in $I$ for the three cases of Lemma 2: a shift by $2kh_p$ with $kh_p\le r$, a reflection in a fold, where the best fold is the nearest one, and two folds of $p$ in $I$. $\square$

For $(2,3,5)$ and $c=1000$ the nearest folds have distances $\delta_5=r_3=1025h_5-1000=0.390398738475\ldots$, $\delta_3>0.56$ and $\delta_2>0.61$. For $r\le r_3+0.01$ also $r < h_p/2$ for all three primes, so no window contains two folds of one prime and no shift fits. Hence $R(0)=r-r_3$ for $r_3\le r\le r_3+0.01$.

**Proposition 4 ($m=2$, $\varepsilon=0$).** Let $g < z$ be positive with $F_p(g)=F_p(z)$ and $F_q(g)=F_q(z)$ for different primes. Then, after exchanging $p$ and $q$ if necessary, $g,z=jh_q\mp kh_p$ with integers $j,k\ge1$. Conversely every such positive pair agrees on both blocks. Hence $R(0)=\max kh_p$ over $p\ne q$, $k\ge1$, $j$ with $kh_p+\lvert c-jh_q\rvert\le r$, and $R(0)=0$ if there are none.

*Proof.* If the difference $z-g$ were a nonzero integer multiple of both $h_p$ and $h_q$, the ratio would be rational. The same holds for the sum. In each case of Lemma 2 the difference or the sum is a multiple of the half-wave; for two folds both are. If both $g,z$ are folds of $p$, then neither difference nor sum can be a multiple of $h_q$, a contradiction. So one block, say $p$, has $z-g=2kh_p$ and the other has $g+z=2jh_q$. The converse is Lemma 2. Both heights lie in $I$ exactly when $kh_p+\lvert c-jh_q\rvert\le r$, and $r < c$ makes them positive. $\square$

For $(2,3,5,7)$ and $c=1000$ the smallest onset is $(p,q,k)=(5,7,1)$ with $j=1239$. It occurs at $r=h_5+1239h_7-1000=1.133500394459\ldots$. The window is closed, so the error is 0 below this value and $h_5=0.97599063\ldots$ at it.

## Amplification of small noise

Let $R(0)=0$ and $m=2$. The speed of block $p$ at $g$ is

$$
s_p(g)=30\log p\max_{\sigma=\pm1}\frac{\lvert34\cos\tau+16\sigma\rvert}{(34+16\sigma\cos\tau)^2},
$$

the maximum norm of the one-sided derivative of $F_p$. It is positive, since $34\cos\tau$ cannot equal both $16$ and $-16$. At a fold of $p$ in the *interior* of $I$ replace the value by 0. Let $\kappa$ be the minimum over $I$ of the second smallest of these modified speeds.

**Theorem 5.** $\lim_{\varepsilon\downarrow0}R(\varepsilon)/\varepsilon=1/\kappa$.

*Proof.* A positive height is a fold of at most one prime. So the second smallest modified speed is positive everywhere. It is continuous except for downward jumps at finitely many folds, so it attains its minimum and $\kappa>0$.

Take worst pairs $(g_n,z_n)$ for $\varepsilon_n\to0$. By compactness and $R(0)=0$ both converge to a common point $g_*$ along a subsequence. For a block without an interior fold at $g_*$ the difference divided by $\lvert g_n-z_n\rvert$ tends to $s_p(g_*)$. If $g_*$ is an endpoint of $I$ and a fold, this still holds, because all heights lie on one side. For a block with an interior fold the quotient is at least 0. Therefore $2\varepsilon_n\ge D_{(2)}\ge(\kappa-o(1))\lvert g_n-z_n\rvert=(\kappa-o(1))2R(\varepsilon_n)$.

Conversely take a point where $\kappa$ is attained. Use short chords symmetric about it if it is an interior fold, and one-sided chords otherwise. The symmetric chord has difference 0 in the folding block, and all other quotients tend to the speeds. So for each $\xi>0$ a chord of length $2\varepsilon/(\kappa+\xi)$ is admissible for small $\varepsilon$. Let $\xi\to0$. $\square$

*The quadruple around 1000.* Let $1/4\le r\le1/2$. The program covers $[999.5,1000.5]$ by 1024 closed cells. On each of them at least three speeds exceed $2/5$, so without folds the second smallest speed exceeds $2/5$. The only folds in this interval are number 1239 of prime 7, at $1000.1575\ldots$, and number 1025 of prime 5, at $1000.390398738475\ldots$. At both, the slowest of the other three blocks is that of prime 2, with speeds $0.38684\ldots$ and $0.33742\ldots$. Hence the amplification is

$$
2.58500002\ldots\quad\text{for }\tfrac14\le r\le1025h_5-1000,\qquad2.96365061\ldots\quad\text{for }1025h_5-1000 < r\le\tfrac12 .
$$

At $r=1025h_5-1000$ the fold of prime 5 is an endpoint, and the smaller value holds.

## Replay

~~~sh
python -B experiments/quantum-geometry/ch30-s08-notes/closed-window-height-error.py
~~~

Needs python-flint 0.9.0. About 4 seconds when run on its own (2 seconds of CPU time), 12 checks. It also compares Proposition 3 with an exhaustive maximum on rational grids in 276 cases.

First posted as a discussion comment on the book repository.
