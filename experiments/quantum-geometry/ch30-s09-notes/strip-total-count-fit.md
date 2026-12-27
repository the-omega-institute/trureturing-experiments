# How well periodic strips can imitate the total count of two-turn rows

This note supports the paragraphs "Reading the total count (MODEL, hand derivation)" in Section 30.9.2 of *Geometric Intuition for Quantum Computing*. It proves the two exact distances for the windows of 488 and 3842 rows, the general formula behind them, and the error bounds quoted there.

## 1. Setting

Put $a=4-\sqrt{15}$, so $a+a^{-1}=8$. The target word is $b_j=\lfloor(j+1)a+U\rfloor-\lfloor ja+U\rfloor$ with $U$ uniform on $[0,1)$; the letter 1 marks a two-turn row. In a window of $n$ rows only the count $C$ of ones is kept. A competitor is a binary word of period $p\le s$ read from a uniformly random starting point of its period, or any mixture of such laws. The total variation distance is half the sum of the absolute differences of the probabilities.

The substitution $S\mapsto S^7M$, $M\mapsto S^6M$ changes (number of letters, number of $M$) by $(q,u)\mapsto(8q-u,q)$. Let $(q,u)$ be the level-$k$ counts from $(1,0)$, the letter $S$, and $(s,v)$ those from $(2,1)$, the word $SM$. The levels 1 to 3 are

| $k$ | $q$ | $u$ | $s$ | $v$ | $n=4q+2s$ | $K=4u+2v$ |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 8 | 1 | 15 | 2 | 62 | 8 |
| 2 | 63 | 8 | 118 | 15 | 488 | 62 |
| 3 | 496 | 63 | 929 | 118 | 3842 | 488 |

Put $x=K-na$ and $\ell=2/q$.

**Theorem.** Let $k\ge1$. The smallest total variation distance between the law of $C$ and the mixtures of laws of period at most $s$ is

$$
d_k=\ell-x\quad(k\text{ even}),\qquad d_k=\frac{3q}{2s}(\ell-x)\quad(k\text{ odd}).
$$

For $k=2$ this is $0.015873082527\ldots$, for $k=3$ it is $0.001614639507\ldots$.

## 2. Arithmetic of the counts

All four sequences satisfy $x_{k+1}=8x_k-x_{k-1}$, and $u_{k+1}=q_k$, $v_{k+1}=s_k$. Comparing initial values gives, by induction,

1. $qv-su=1$ (the update has determinant 1);
2. $s=2q-u$;
3. $3q<2s<4q$ for $k\ge1$, because $2s=4q-2u$ and $0<2u<q$;
4. $qa-u=a^{k+1}$ (both sides satisfy the recurrence, and they agree for $k=0,1$ since $8a-1=a^2$);
5. $q=(a^{-(k+1)}-a^{k+1})/(a^{-1}-a)$.

From 1 and 4, $q(v-sa)=1+su-qsa=1-sa^{k+1}$. So

$$
qx=2q(v-sa)-4q(qa-u)=2-2(2q+s)a^{k+1}=2-2(4q-u)a^{k+1}.
$$

By 5 and $a^{-1}-a=2\sqrt{15}$, $4-a=\sqrt{15}$, $4-a^{-1}=-\sqrt{15}$, one gets $2(4q-u)a^{k+1}=1+a^{2k+2}$. Hence $qx=1-a^{2k+2}$ and $0<x<1/q<\ell$.

**Law of the target.** The count of a window is $\lfloor na+t\rfloor-\lfloor t\rfloor$ with $t$ uniform on the circle. Since $na=K-x$, it equals $K-1$ with probability $x$ and $K$ with probability $1-x$.

**The lower mechanical word.** The word $\lfloor(j+1)u/q\rfloor-\lfloor ju/q\rfloor$ has period $q$. Its window counts take only the two integers around $nu/q$. By 1, $Kq-nu=2(qv-su)=2$, so the mean count is $K-\ell$. The count is $K-1$ with probability $\ell$ and $K$ with probability $1-\ell$. Its distance from the target is $\ell-x$.

## 3. Which words have more mass at $K$

Take a word $b$ of period $p\le s$ with $w$ ones per period, and let $C_j$ be the count of the window that starts at $j$ modulo $p$. Let $D$ be the number of $j$ with $C_j\ne K$. Suppose $D/p<\ell$. Then $D<2s/q<4$, so $D\le3$. Moreover $D<p$.

Neighbouring counts satisfy $C_{j+1}-C_j=b_{j+n}-b_j\in\lbrace-1,0,1\rbrace$. So $\lvert C_j-K\rvert$ is at most the distance from $j$ to the nearest index with count $K$, and the sign of $C_j-K$ does not change inside a run of nonzero values. With at most three nonzero values, the sum $Z=\sum_j(C_j-K)=nw-Kp$ satisfies $\lvert Z\rvert\le4$, and $\lvert Z\rvert=4$ only for a single run $\pm(1,2,1)$.

By 1 there are integers $A,B$ with $(p,w)=A(q,u)+B(s,v)$. Since $nu-Kq=-2$ and $nv-Ks=4$, $Z=4B-2A$. Put $e=Z/2=2B-A$, so $\lvert e\rvert\le2$ and $p=(2q+s)B-eq$. The condition $0<p\le s$ reads $eq<(2q+s)B\le s+eq$. As $q<s<2q$, the possible cases are the following.

- $e=-2$: the interval $(-2q,s-2q]$ contains only negative numbers above $-(2q+s)$. No $B$.
- $e=-1$: $B=0$, $A=1$, so $p=q$ and $Z=-2$.
- $e=0$ and $e=1$: the interval lies above 0 and below $2q+s$. No $B$.
- $e=2$: $B=1$, $A=0$, so $p=s$, $w=v$ and $Z=4$.

In the second case $D<\ell q=2$, so $D\le1$ and $\lvert Z\rvert\le1$, a contradiction. There remains the last case: $p=s$, $w=v$, and after a shift of the index

$$
C_{-1}=K+1,\quad C_0=K+2,\quad C_1=K+1,\quad\text{all other }C_j=K .\tag{E}
$$

## 4. Parity decides whether (E) exists

(E) means that $b_{j+n}-b_j$ is $+1$ at $j=-2,-1$, is $-1$ at $j=0,1$, and is 0 otherwise. Modulo 4 the pairs $(s,v)$ run through $(2,1),(3,2),(2,3),(1,2)$. As $\gcd(q,s)=1$, $\gcd(n,s)=\gcd(4q,s)=\gcd(4,s)$.

*Even $k$.* Here $s\equiv2$ modulo 4 and $v$ is odd. Adding $n$ on $\mathbb Z/s$ has two cycles, the even and the odd indices. The even cycle carries the jumps at $-2$ and $0$, the odd cycle those at $-1$ and $1$. The shift by one maps the first pattern to the second. Each cycle has a jump, so its letters are determined by the jumps. The two cycles therefore contain the same number of ones, and $w$ is even. This contradicts $w=v$. For the window of 488 rows, $v=15$.

*Odd $k$.* Here $s$ is odd, $v\equiv2$ modulo 4, and there is one cycle. Put $h=(v+2s)/4$, an integer. By 1, $4qh\equiv qv\equiv1$ modulo $s$, so $h$ is the inverse of $n$. From $0<3v<2s$ one gets $s/2<h<2s/3$. Number the cycle by $j=-2+in$. The jumps at $j=-2,0,-1,1$ have the numbers $i=0,\,2h-s,\,h,\,3h-s$, which increase in this order and are below $s$. Set $b=1$ for the numbers $1,\dots,2h-s$ and $h+1,\dots,3h-s$, and $b=0$ otherwise. This word has the required jumps and $4h-2s=v$ ones. Its counts are $c+(1,2,1)$ at the three indices and $c$ elsewhere. The mean count is $nv/s=K+4/s$, so $c=K$, and (E) holds. For $k=3$ the counts 488, 489, 490 occur at 926, 2 and 1 starting points.

## 5. The distance

For a function $f$ with values in $[0,1]$, the distance between two laws is at least the difference of the means of $f$.

*Even $k$.* By sections 3 and 4 every competitor has mass at least $\ell$ outside $K$. With $f=1$ outside $K$ and $f(K)=0$ the distance is at least $\ell-x$. The lower mechanical word attains it.

*Odd $k$.* Put $r=3/s<\ell$. Let $f(K)=0$, $f(K-1)=r/\ell$ and $f=1$ elsewhere. A word with mass at least $\ell$ outside $K$ has mean at least $r$, because $f\ge r/\ell$ there. A word of type (E) has mean $3/s=r$. So every mixture has mean at least $r$. The target has mean $xr/\ell$. The distance is at least $r(\ell-x)/\ell=\frac{3q}{2s}(\ell-x)$. Take the lower mechanical word with weight $x/\ell=qx/2$ and the word (E) with the remaining weight. The mass at $K-1$ is then exactly $x$, and the mass above $K$ is $(1-x/\ell)r$. The distance equals this number, which is the bound. $\square$

The lower mechanical word alone has distance $\ell-x$, which is $0.00201612917\ldots$ for $k=3$. Both counts $K-1$ and $K$ of the target also occur for the periodic words, so no single count excludes a periodic word.

The argument used only $0\le x\le\ell$. It therefore holds for every law with mass $x$ at $K-1$ and $1-x$ at $K$ as long as $0\le x\le2/q$.

## 6. Error of the shares

Let both squared shares be reported with absolute error at most $\varepsilon$. Their absolute difference, clipped to $[0,1]$, has error at most $2\varepsilon$. The value $2h^2-1$ then has error at most $2\cdot2\varepsilon\cdot2=8\varepsilon$. The vector $(\cos4\theta,\sin4\theta)$ has error at most $8\sqrt2\,\varepsilon$. If this is below 1, the angle has error at most $\arcsin(8\sqrt2\,\varepsilon)$. For $\varepsilon=0.049$, $128\varepsilon^2=0.307328<(0.6-0.6^3/6)^2\le\sin^2 0.6$, so the error is below $0.6$ radians. The bound of [strip-short-period-window.md](strip-short-period-window.md), part A, applies.

## 7. Starting phases taken from the zeros

Let $\gamma'$ be drawn uniformly, with multiplicity, from the ordinates in $(0,T]$, and let $U$ be the fractional part of $\gamma'\log2/(2\pi)$. By the classical Riemann hypothesis (frozen as `D5/S3/Zeros/GRH.riemannHypothesis`), $\rho=\tfrac12+i\gamma'$ for every counted zero, so $\sum e^{2\pi imU}=2^{-m/2}\sum2^{m\rho}$. Apply the estimate of Appendix C.1 of *Omega Unification* ([fixed revision](https://github.com/the-omega-institute/trureturing-books/blob/f04267c2f5d621fd8e78449435de9baca3a35388/books/omega-unification/en/appendix-c.md#the-landau-sum-with-a-sharp-height-cutoff)) with $x=2^m$. Here $2^m$ is itself a prime power with $\Lambda(2^m)=\log2$, and

$$
\Bigl\lvert\sum_{0<\gamma'\le T}e^{2\pi imU}\Bigr\rvert\le\frac{T\log2}{2\pi}2^{-m/2}+O\Bigl(2^{m/2}\log^2(3\cdot2^mT)+2^{-m/2}\frac{\log(2T)}{m}\Bigr).
$$

Let $H=\lfloor\frac12\log_2T\rfloor$, so $2^{H/2}\le T^{1/4}$. The sum over $1\le m\le H$ with the weights $1/m$ is $O(T)$ for the main terms and $O(T^{1/4}\log^2T+\log T)$ for the others. The inequality of P. Erdős and P. Turán (*On a problem in the theory of uniform distribution* I, II, Indagationes Mathematicae 10 (1948), 370–378 and 406–413; original not checked for this note) bounds the discrepancy of the values $U$ by a constant times

$$
\frac1H+\frac1{N(T)}\sum_{m=1}^H\frac1m\Bigl\lvert\sum_{0<\gamma'\le T}e^{2\pi imU}\Bigr\rvert .
$$

With $N(T)\asymp T\log T$ this is $O(1/\log T)$. The mass of $[0,x)$ under these phases replaces $x$ in the two formulas while it lies in $[0,2/q]$, by the last remark of section 5. The constant in $O(1/\log T)$ is not computed.

## 8. Checks

`python3 experiments/quantum-geometry/ch30-s09-notes/strip-total-count-fit.py` works with exact integers and a rational enclosure of $\sqrt{15}$. For $k=1,\dots,4$ it computes the counts, solves the jump conditions (E) on the cycles and compares the histograms. For $k=1$ it also goes through all 65534 binary words of period at most 15.

First posted as a discussion comment on the book repository.
