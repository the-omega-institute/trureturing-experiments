# Records with erased frames that keep a common-factor candidate

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the three paragraphs on records that miss a run of frames (uniqueness of the candidate, the counts $217/4096$ and $13/64$ at depth three, the exponent $\ln H=(2-\alpha+o(1))d$ with the bound $\min(1,H\kappa_\eta^J)$, and the depth-two probabilities $11/64$, about $0.15594746$ and about $0.19244332$).

## Setting

A record of depth $s$ is a word of $s$ frames $g_1,\dots,g_s\in\{0,\dots,63\}$. Its address with the sentinel is $q=64^s+\sum_i g_i64^{s-i}$, so $X\le q<2X$ with $X=64^s$. Fix $w\ge1$ consecutive frames to erase and keep the other $J=s-w$. Let the kept part before the window have value $P$ (with the sentinel), and the kept part after it have $j$ frames and value $T$. The completions of the record are

$$
q=(P\,64^w+x)\,64^j+T,\qquad 0\le x\le Z:=64^w-1 .
$$

Let $n$ be the largest product $3\cdot5\cdot7\cdots p$ of consecutive odd primes with $n\le X$. Put $b(q)=n/\gcd(q,n)$. A completion *passes* when $Z\,b(q)^2<n$, that is, when $b(q)<e^d$ with $d=\tfrac12\ln(n/Z)$. Let $H$ be the number of records that have a passing completion.

## Lemma 1. At most one completion passes

Let $L\equiv P\,64^w+T\,64^{-j}\pmod n$, which is defined because $n$ is odd. Then $q\equiv64^j(L+x)\pmod n$ and $64$ is a unit, so $\gcd(q,n)=\gcd(L+x,n)$. Write the reduced fraction $(L+x)/n=a/b$ with $b=b(q)$.

Suppose $x_1\neq x_2$ both pass, with reduced fractions $a_1/b_1\neq a_2/b_2$. Then

$$
\frac{1}{b_1b_2}\le\Bigl|\frac{a_1}{b_1}-\frac{a_2}{b_2}\Bigr|=\frac{|x_1-x_2|}{n}\le\frac Zn .
$$

But $b_1b_2\le\max(b_1,b_2)^2<n/Z$, so $1/(b_1b_2)>Z/n$, a contradiction. $\square$

The proof also shows how to find the candidate. A passing $a/b$ lies within $Z/(2n)<1/(2b^2)$ of the midpoint $(2L+Z)/(2n)$, so by Legendre's theorem it is a convergent of the continued fraction of the midpoint. Checking the convergents takes time polynomial in $s$.

## Corollary 2. $H$ does not depend on the place of the window

Whether $q$ passes depends only on $q$. Each passing address gives exactly one record when the window is erased, and by Lemma 1 no record comes from two passing addresses. So $H$ is the number of addresses $X\le q<2X$ with $b(q)<e^d$, for every place of the window. $\square$

## Proposition 3. Probabilities

Let each frame be prepared independently in $I_8/8$ and read with the tetrahedral measurement of [the companion note](tetrahedral-gate-weights.md). By its Lemma 2 the $64$ gates are equally likely, independently across frames. So

- the probability that the $J$ kept frames form a record with a candidate is $H/64^J$;
- given such a record, the erased frames are uniform and independent of the kept ones, so the actual address is the candidate with probability $64^{-w}$;
- unconditionally, the actual address is the candidate with probability $H/64^s$.

Now allow an arbitrary state $\rho$ on all frames, entangled across frames. Fix a record. Summing the effects of the erased frames over all their gates gives the identity on those frames. So the probability of the record is $\operatorname{Tr}\bigl(\rho\,\bigotimes_{\text{kept}}M_{g_i}\otimes I\bigr)\le\kappa_\eta^J$, since the operator norm of a tensor product of positive matrices is the product of their norms. Summing over the $H$ records with a candidate gives at most $\min(1,H\kappa_\eta^J)$. $\square$

## Theorem 4. The number of records with a candidate

Write $h=\ln64$ and $Y=sh=\ln X$. Fix $0<\alpha<1$ and take any sequence of depths and window lengths with $d=Y^{\alpha+o(1)}$. Then

$$
\ln H=(2-\alpha+o(1))\,d,\qquad \frac{H}{64^J}=\exp\bigl[-(\alpha/2+o(1))\,Jh\bigr].
$$

*Proof.* Let $p$ be the last prime in $n$ and $p'$ the next prime. Then $n\le X<np'$. By the prime number theorem $\ln n=\vartheta(p)-\ln2\sim p$, and $p'\le2p$ by Bertrand's postulate. So $p\sim Y$ and $K:=X/n$ satisfies $1\le K<p'=O(Y)$.

*Counting by the denominator.* Since $n$ is squarefree, the addresses with $b(q)=b$ for a divisor $b\mid n$ are $q=(n/b)\,a$ with $\gcd(a,b)=1$ and $Kb\le a<2Kb$. An interval of length $Kb$ contains between $\lfloor K\rfloor\varphi(b)$ and $\lceil K\rceil\varphi(b)$ integers prime to $b$. Hence

$$
\sum_{b\mid n,\ b<e^d}\varphi(b)\;\le\;H\;\le\;(K+1)\sum_{b\mid n,\ b<e^d}\varphi(b).
$$

*Upper bound.* Take $0<\delta<\alpha$ and $u=1-\alpha+\delta$. By Rankin's trick,

$$
\#\{b\mid n: b<e^d\}\le\sum_{b\mid n}\Bigl(\frac{e^d}{b}\Bigr)^{u}=e^{ud}\prod_{\ell\mid n}(1+\ell^{-u}).
$$

The logarithm of the product is at most $\sum_{\ell\le p}\ell^{-u}=O(p^{1-u}/\ln p)=O(Y^{\alpha-\delta})$, which is $o(d)$. Each $\varphi(b)<e^d$, and $\ln(K+1)=O(\ln Y)=o(d)$. So $\ln H\le(2-\alpha+\delta+o(1))d$. Since $\delta$ is arbitrary, $\ln H\le(2-\alpha+o(1))d$.

*Lower bound.* The primes in $(p/2,p]$ all divide $n$. There are $m\sim p/(2\ln p)$ of them. Let $r=\lceil d/\ln p\rceil-1$. Since $d=Y^{\alpha+o(1)}$ and $p\sim Y$, $r\to\infty$ and $r=o(m)$. A product $b$ of $r$ of these primes satisfies $b\le p^r<e^d$ and

$$
\ln\varphi(b)\ge r\ln(p/2-1)\ge\Bigl(\frac d{\ln p}-1\Bigr)(\ln p-\ln 2-o(1))=d-o(d).
$$

The number of such $b$ is $\binom mr\ge(m/r)^r$, and

$$
r\ln\frac mr=\frac{d}{\ln p}\,(1+o(1))\bigl(\ln Y-(\alpha+o(1))\ln Y\bigr)=(1-\alpha+o(1))\,d .
$$

So $\ln H\ge(2-\alpha-o(1))d$.

*The probability.* $\ln n=Y-O(\ln Y)$ and $\ln Z=wh+O(1)$, so $2d=Jh+O(\ln Y)$, and $O(\ln Y)=o(d)$. Therefore $\ln(H/64^J)=(2-\alpha)d-2d+o(d)=-(\alpha+o(1))d=-(\alpha/2+o(1))Jh$. $\square$

*Example.* For $\alpha=3/4$ the bound of Proposition 3 is $H\kappa_\eta^J=\exp[(5/8+o(1))Jh]\,\kappa_\eta^J=(64^{5/8+o(1)}\kappa_\eta)^J$. It decays exponentially in $J$ when $1/\kappa_\eta>64^{5/8}\approx13.454$. Full dephasing gives $1/\kappa_1\approx16.308$ by the companion note.

## Finite cases

The program `erased-frame-candidates.py` checks the following by exhaustion.

- Depth two: $n=3\cdot5\cdot7\cdot11=1155$, and with one erased frame the passing condition $63b^2<1155$ means $b\in\{1,3\}$. The passing addresses are $385k$ for $11\le k\le21$. Keeping the first frame, the record gates are $2,8,\dots,62$; keeping the last frame, they are $11,\dots,21$. Both give $H=11$, so independent uniform frames give $11/64$ in both cases.
- Depth three: $n=255255$. One erased frame gives $H=217$ at each of the three places, so $217/4096$. Two erased frames give $H=13$ at both places, so $13/64$. At every place no record has two passing completions.

## One direction measurement

Measure one spin-coherent direction $v$ on the sphere. For an input Bloch vector $r$ the density of $v$ is $(1+r\cdot v)/(4\pi)$. The frames are the base-four branches of the octant subdivision, with the children order of the replay program `../replay/first-frame-qubit-minimum.py` (three digits per frame). A region $A$ has probability $(\Omega_A+r\cdot V_A)/(4\pi)$, where $\Omega_A$ is its area and $V_A=\int_Av\,d\Omega$. Condition on the positive octant $O$.

At depth two with one erased frame, let $H_1$ be the union of the 11 first-frame cells listed above and $T_1$ the union of the 704 cells whose last frame is one of $11,\dots,21$. The program computes both with 140-bit Arb balls:

- for $r=0$, $\Pr(H_1\mid O)\in(0.15594745,0.15594747)$ and $\Pr(T_1\mid O)\in(0.19244331,0.19244333)$;
- for the pure state $r=(0,-1,0)$, $\Pr(T_1\mid O)-\Pr(H_1\mid O)\approx-0.0201689<0$, so the first frame is more likely to leave a candidate.

The two arithmetic counts are equal, so the difference comes from the geometry of the cells.

## Sources

The convergent property is Legendre's theorem: if $|\xi-a/b|<1/(2b^2)$ then $a/b$ is a convergent of $\xi$ (see G. H. Hardy and E. M. Wright, *An Introduction to the Theory of Numbers*, Theorem 184; not checked against the original here). The prime number theorem and Bertrand's postulate are standard. Rankin's trick is the bound $\#\{b\le N\}\le\sum_b(N/b)^u$.

First posted as a discussion comment on the book repository.
