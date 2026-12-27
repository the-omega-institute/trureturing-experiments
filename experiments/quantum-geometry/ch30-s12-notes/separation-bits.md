# How many bits separate the two candidate frames?

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph on the number of binary digits $T$ needed to tell whether the margin falls or rises from $64^jL_q$. With each distinct $L_q$ weighted once, $\sup_{s\ge6}\mathbb E_s[2^{\eta T}]<\infty$ exactly when $\eta<1$; with each cutoff integer $q$ weighted once, the same bound holds for $\eta<0.475$ by the published estimate of Baker, Harman and Pintz, and for $\eta<0.48$ with the short-interval estimate of a preprint of R. Li; on the bit lengths $s=8\cdot64^k-2$ both means tend to $3.53290545746\ldots$; over all full-frame depths the upper limit of both means is $3.56689921147\ldots$.

## Setting

Let $s\ge6$, $Y=2^s$, $Y\le q<2Y$, $L_q=\operatorname{lcm}(1,\dots,q)$, $j=\lceil\log_{64}s\rceil-1$, and let $Q_j(q)$ be the ratio of the divisor gain to the ruler gain of one more frame from $64^jL_q$. With $C=e^\gamma$, $h=\ln64$, $\psi=\ln L_q$ and $d_q$ the divisor ratio $\sigma(n)/n$ of the odd part of $L_q$,
$$Q_j(q)=\frac{63\,d_q}{64\cdot2^s\,64^j\,C\ln\bigl(1+h/(\psi+jh)\bigr)}$$
([lcm-endpoint-frame-switch.md](../ch22-s04-notes/lcm-endpoint-frame-switch.md), §1). Put $v=\ln Q_j$ and let $T$ be the least $b\in\mathbb Z_{\ge0}$ with $|v|>2^{-b}$, capped at $s+3$ (ties also give $s+3$). Then $T>b$ iff $|v|\le2^{-b}$ (for $b<s+3$).

Between consecutive prime powers $L_q$ is constant, so the band splits into plateaus, one for each prime power $p^e\in[Y,2Y)$ (the first being $Y$ itself). There are $\asymp Y/s$ plateaus: at least the primes in $[Y,2Y)$, at most the prime powers below $2Y$ (Chebyshev's bounds or the prime number theorem).

## Lemma 1 (plateau jumps)

From one plateau to the next, $v$ increases by more than $1/(4Y)$. If the new plateau starts at a prime $p$, it increases by at least $c\,s/Y$ for an absolute $c>0$.

*Proof.* The step multiplies $L_q$ by an odd prime $p$, where $p^e\in(Y,2Y)$ is the new prime power. The odd divisor ratio gains the factor $1+\frac{p-1}{p(p^e-1)}\ge1+\frac{2/3}{2Y}$, so $\ln d_q$ grows by more than $1/(4Y)$. The ruler part of $v$ is $F(z)=-\ln\ln(1+h/z)$ with $z=\psi+jh$; since $\ln(1+x)\le x$, $F'(z)=\frac{h}{z(z+h)\ln(1+h/z)}\ge\frac1{z+h}>0$. So $v$ increases, by more than $1/(4Y)$. At a prime $p\ge Y$, $z$ grows by $\ln p\ge s\ln2$, and $z+h\le\psi(2Y)+(j+1)h\ll Y$ by Chebyshev's bound $\psi(x)\ll x$; so $F$ grows by at least $c\,s/Y$. $\square$

## Theorem 2 (each distinct $L_q$ weighted once)

$\sup_{s\ge6}\mathbb E_s[2^{\eta T}]<\infty$ for $0\le\eta<1$, and not for $\eta\ge1$.

*Proof.* The plateaus with $|v|\le2^{-b}$ lie in a $v$-interval of length $2^{1-b}$, and $v$ increases along the band. By Lemma 1 at most $1+2^{1-b}Y/(cs)$ of them start at primes, and at most $\min\bigl(O(\sqrt Y),\,1+2^{3-b}Y\bigr)$ start at proper prime powers (there are $O(\sqrt Y)$ proper prime powers below $2Y$). Dividing by the $\asymp Y/s$ plateaus,
$$\mathbb P_s(T>b)\ll2^{-b}+\frac sY+s\min\bigl(Y^{-1/2},2^{-b}\bigr)\qquad(0\le b<s+3).$$
Since $\mathbb E2^{\eta T}\le1+\sum_{b<s+3}2^{\eta(b+1)}\mathbb P(T>b)$, the three terms contribute $O_\eta(1)$, $O(s\,2^{(\eta-1)s})$, and, splitting the last sum at $b=s/2$, $O_\eta(s\,2^{-(1-\eta)s/2})$. All are bounded for $\eta<1$. For $\eta\ge1$ the limit law of Theorem 4 gives $\mathbb P(T>b)\to(64/21)\sinh(2^{-b})\ge(64/21)2^{-b}$ for each fixed $b\ge2$ along the bands $s=8\cdot64^k-2$, so $\mathbb E_s2^{\eta T}\ge\sum_{b\le B}2^{\eta b}\,\mathbb P(T=b)$ grows without bound as $B$ and then $s$ grow. $\square$

## Theorem 3 (each cutoff integer weighted once)

$\sup_{s\ge6}\mathbb E_s[2^{\eta T}]<\infty$ for $0\le\eta<0.475$.

*Proof.* Since $v$ increases with $q$, the integers with $|v|\le2^{-b}$ form an interval of some length $L$. By Baker, Harman and Pintz ("The difference between consecutive primes, II", *Proc. London Math. Soc.* 83 (2001), 532–562, [doi:10.1112/plms/83.3.532](https://doi.org/10.1112/plms/83.3.532), last display on p. 562), $\pi(x)-\pi(x-x^{0.525})>\frac{9}{100}\,x^{0.525}/\ln x$ for all large $x$. Cut the interval from the right into pieces of length $(2Y)^{0.525}$; a piece ending at $x<2Y$ contains $[x-x^{0.525},x]$. So each full piece contains $\gg Y^{0.525}/s$ primes, each starting a plateau with $|v|\le2^{-b}$, and by Lemma 1 there are at most $1+2^{1-b}Y/(cs)$ such primes. So $L\ll Y2^{-b}+Y^{0.525}$, $\mathbb P_s(T>b)\ll2^{-b}+Y^{-0.475}$, and
$$\mathbb E_s2^{\eta T}\ll\sum_{b<s+3}2^{\eta b}\bigl(2^{-b}+2^{-0.475s}\bigr)=O_\eta(1)\quad(\eta<0.475).$$
$\square$

R. Li, "The number of primes in short intervals and numerical calculations for Harman's sieve" ([arXiv:2308.04458v8](https://arxiv.org/abs/2308.04458v8), Theorem 2, a preprint), gives $\pi(x)-\pi(x-x^{0.52+\epsilon})>0.004\,x^{0.52+\epsilon}/\ln x$ for every $\epsilon>0$ and all large $x$. The same argument with pieces of length $(2Y)^{0.52+\epsilon}$ gives $\mathbb P_s(T>b)\ll2^{-b}+Y^{-0.48+\epsilon}$, hence the bound for every $\eta<0.48$.

## Theorem 4 (limit means)

Let $v_s=s/64^j\in(1,64]$. Uniformly in the band, $Q_j=\frac{21}{256}v_s\,\frac qY\,(1+o(1))$ as $s\to\infty$. Indeed $\psi(q)+jh=q(1+o(1))$ by the prime number theorem, $\ln(1+x)=x(1+O(x))$, and $d_q=\frac C2\ln q\,(1+o(1))$: Mertens' theorem gives $\prod_{2<p\le q}(1-1/p)^{-1}=\frac C2\ln q\,(1+o(1))$, and the factors $1-p^{-a_p-1}$ with $p^{a_p}\le q<p^{a_p+1}$ multiply to at least $(1-1/q)^{\pi(q)}\to1$. With $\ln q=s\ln2+O(1)$ the formula of the setting becomes $\frac{63\,s\ln2}{128\ln64}\cdot\frac{q}{Y64^j}(1+o(1))$, and $\frac{63\ln2}{128\ln64}=\frac{21}{256}$. Under both weightings $q/Y$ tends in law to the uniform distribution on $[1,2]$; for the plateau weighting this is the prime number theorem for prime powers in $[Y,xY]$. If $v_s\to v_0$ along a subsequence, put $a=256/(21v_0)$. For each fixed $b$,
$$\mathbb P_s(T>b)\to f_b(a)=\bigl|[1,2]\cap[a\,e^{-2^{-b}},\,a\,e^{2^{-b}}]\bigr| .$$
The uniform bound $\sup_s\mathbb E_s2^{\eta T}<\infty$ for some $\eta>0$ (Theorems 2 and 3) makes $T$ uniformly integrable, so $\mathbb E_sT\to F(a)=\sum_{b\ge0}f_b(a)$.

*Full-frame bands.* For $s=8\cdot64^k-2$ we have $j=k$ and $v_s\to8$, so $a=32/21$. For $b=0,1$ the window $[a e^{-2^{-b}},a e^{2^{-b}}]$ contains $[1,2]$; for $b\ge2$ it lies inside $[1,2]$ and has length $(64/21)\sinh(2^{-b})$. So both means tend to
$$2+\frac{64}{21}\sum_{b\ge2}\sinh(2^{-b})=3.53290545746\ldots$$

*All full-frame depths.* Here $s=6t$, and the values $v_s$ accumulate on all of $[1,64]$, since within one $j$ consecutive values differ by $6/64^j$. So the set of limit means is $\{F(a):a\in[4/21,256/21]\}$. On $[1,2]$ each $f_b$ is a minimum of linear functions minus a maximum of linear functions, hence concave; for $a<1$ every $f_b$ is nondecreasing and for $a>2$ nonincreasing. At $a_*=2e^{-1/4}$ the terms $b=0,1$ equal $1$ nearby, the term $b=2$ touches the right end $2$, and the terms $b\ge3$ lie inside. So the left and right derivatives of $F$ at $a_*$ are $D=2\sum_{b\ge2}\sinh(2^{-b})\in(1.00596,1.00598)$ and $D-e^{1/4}\in(-0.27807,-0.27804)$. By concavity $a_*$ is the unique maximum, and
$$\limsup_t\mathbb E\,T=F(a_*)=2+4e^{-1/4}\sum_{b\ge2}\sinh(2^{-b})=3.56689921147\ldots,$$
approached when $s/64^j\to256/(21a_*)=7.8264406350\ldots$ $\square$

## What the program checks

`separation-bits.py` (python-flint 0.9.0, under a second) walks all prime powers below $2^{17}$ and checks Lemma 1 on the bands $s=8,\dots,16$ (every plateau step raises $v$ by more than $1/(4Y)$, and a new prime $p$ by more than $\ln p/(\psi(2Y)+h)$). It checks the windows at $a=32/21$, the two limit means with $180$-bit balls (the sums run to $b=150$, with tail below $2^{-149}$), the one-sided derivatives at $a_*$, the direct sum at $a_*$, and $F\le F(a_*)$ on a grid of $4001$ points of $[4/21,256/21]$. It prints `PASS 12 checks`.
