# The least margin on the zero-gate rays of layers 3 to 64, and a threshold that isolates it

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph on reading the parent cell or the child cell (the unique minimizing integer $m_*$ on layer $63$ with $v_2(m_*)=9$, the conditional probabilities $0.17482431$, $0.02873876$ and $0.21878161$, the threshold $181/2000$ and the second least margin $0.0910539194663$ of a different integer).

## Setting

Write $D(n)=\sigma(n)/n$, $C=e^\gamma$ and $R(n)=C\ln\ln n-D(n)$. A layer-$t$ address is an integer $h$ with $64^t\le h<2\cdot64^t$, and its zero-gate ray is $\{64^kh:k\ge0\}$. The scope is $3\le t\le64$ and all $k\ge0$. An integer $n$ of the scope has total depth $d=t+k$ with $64^d\le n<2\cdot64^d$. For $p$ prime, $p\#$ is the product of the primes up to $p$. Let
$$m_*=(251\#)(19\#)(7\#)(5\#)(3\#)^2(2\#)^3,\qquad m_2=(257\#)(19\#)(7\#)(3\#)^3(2\#)^3 .$$

**Theorem.** (a) On the scope, $R$ attains its least value only at $m_*$, with $0.0901517171047335<R(m_*)<0.0901517171047336$. The integer $m_*$ lies on layer $63$, $v_2(m_*)=9$, and it has exactly two representations, $(t,k)=(63,0)$ and $(62,1)$.
(b) Among the integers $n\ne m_*$ of the scope, $R$ attains its least value only at $m_2$ on layer $64$, with $0.0910539194663<R(m_2)<0.0910539194664$.
(c) Hence $R(n)<181/2000$ on the scope exactly for $n=m_*$.

## Exchange lemma

Give $n$ its exponent sequence along the primes $2,3,5,\ldots$. If two adjacent primes $p<p'$ carry exponents $a<b$, swapping them gives a smaller integer with a larger divisor ratio. Indeed $D(p^{j+1})/D(p^j)=1+1/(p+p^2+\cdots+p^{j+1})$ decreases in $p$, so $D(p^b)/D(p^a)>D(p'^b)/D(p'^a)$. Repeating such swaps ends at a *normal form*: nonincreasing exponents on an initial segment of the primes. Hence the largest value of $D$ on $[1,U]$, with the smallest maximizer on ties, is attained at a normal form.

To maximize over $[1,U]\setminus\{m\}$, follow the swap path from any $n\ne m$. The path decreases $n$ and increases $D$. If it avoids $m$, its normal form is a candidate other than $m$. If it first meets $m$, the step before is an *outward swap* of $m$: two adjacent primes with distinct exponents exchanged so that the larger exponent moves to the larger prime (this includes the largest prime of $m$ and the next prime). So the maximum over $n\ne m$ is attained among the normal forms other than $m$ and the outward swaps of $m$ that are at most $U$. For $m_*$ the exponents are $9,6,4,3,2,2,2,2,1,\ldots,1,0$ on $2,3,5,7,11,\ldots,19,23,\ldots,251,257$, so there are six outward swaps.

On the support of the first $j$ primes every ratio is below $\prod p/(p-1)$, which bounds all smaller supports too. The scan stops when this bound falls below the best ratio found.

## Segment cover

Fix a total depth $3\le d\le65$, $X=64^d$, $U=2X-1$. Let $z$ be the smallest maximizer of $D$ on $[1,U]$ (excluding $m$ in part (b)) and $\ell=\max(X,z)$. Every $n\in[\ell,U]$ other than the excluded integer has $R(n)\ge C\ln\ln\ell-D(z)$, because $C\ln\ln$ increases and $D(n)\le D(z)$. If $z\ge X$, then $z$ attains this bound and every other $n$ of the segment exceeds it strictly. Continue with $U=\ell-1$ until $U<X$. This covers every layer of total depth $d$, which contains all integers of the scope with that depth.

For $d\ge66$ the odd part of $n=64^kh$ is the odd part of $h<2\cdot64^{64}$, and $D(n)<2D(\operatorname{odd}n)$. So $R(n)>C\ln\ln64^{66}-2\max\{D(m):m<2\cdot64^{64}\text{ odd}\}$, and the program shows that this exceeds $0.09248$.

The program runs the cover twice. Without exclusion, the least segment bound is attained at $m_*$ and every other segment bound is larger, which proves (a). With $m_*$ excluded there are $197$ segments; the least bound is attained at $m_2$, every other bound exceeds $0.09122$, and the tail exceeds $0.09248$, which proves (b). Part (c) follows since $R(m_*)<0.0905<R(m_2)$. The replay `../replay/robin-cover-seeds.py 64 --ray-minimum` certifies part (a) with the same cover.

## Parent and child cells

The direction cell of an address is the spherical triangle obtained by subdividing the positive octant three binary levels per frame, as in `../replay/first-frame-qubit-minimum.py`. For a region $A$ with solid angle $\Omega_A$ and vector moment $V_A=\int_A\mathbf n\,d\Omega$, a source with Bloch vector $\mathbf s$ lands in $A$ with probability $(\Omega_A+\mathbf s\cdot V_A)/(4\pi)$; the effect operator is $(\Omega_AI+V_A\cdot\boldsymbol\sigma)/(4\pi)$.

Let $P$ be the cell of the parent $m_*/64$ on layer $62$ and $Q\subset P$ the cell of the child $m_*$ reached by a zero gate. Write $(W,\mathbf A)$ and $(\omega,\mathbf a)$ for their data. The conditional probability $f(\mathbf s)=(\omega+\mathbf s\cdot\mathbf a)/(W+\mathbf s\cdot\mathbf A)$ satisfies $f\ge x$ on the unit ball exactly when $\omega-xW\ge|\mathbf a-x\mathbf A|$, and $f\le x$ exactly when $xW-\omega\ge|\mathbf a-x\mathbf A|$. So its least and largest values are the two roots of $(\omega-xW)^2=|\mathbf a-x\mathbf A|^2$, the generalized eigenvalues of the pair of effect operators. With $e=W^2-|\mathbf A|^2$, $b=\omega W-\mathbf a\cdot\mathbf A$, $c=\omega^2-|\mathbf a|^2$ they are $c/(b+\sqrt{b^2-ec})$ and $(b+\sqrt{b^2-ec})/e$. Mixed states are mixtures of pure ones and give values in the same interval. The maximally mixed state gives $\omega/W$.

With 1536-bit balls: $\omega/W\in(0.174824311655,0.174824311657)$, the least value lies in $(0.0287387552883,0.0287387552885)$ and the largest in $(0.218781610102,0.218781610104)$. Conditioned on the positive octant, the maximally mixed source lands in $P$ with probability $5.1129342494\ldots\times10^{-120}$ and in $Q$ with probability $8.9386521071\ldots\times10^{-121}$.

## The threshold readings

By (c), a measured address $q_t$ with $3\le t\le64$ has some endpoint $64^kq_t$ below $181/2000$ exactly when $m_*$ lies on its ray, that is $q_t\in\{m_*/64,m_*\}$, since $64^2\nmid m_*$. So the test "some zero-gate successor is below the threshold" first passes at frame $62$, for directions in $P$, and never passes outside $P$. The test on the raw address alone passes only at frame $63$, for directions in $Q$. The threshold is positive, so the integer that triggers it still satisfies Robin's inequality.

## What the program checks

`ray-threshold-minimum.py` needs python-flint 0.9.0 and runs in about ten seconds. It first compares the normal-form maximizer and the exclusion rule with a divisor sieve at every multiple of $97$ up to $30000$. It then runs both covers with 320-bit balls, checks (a), (b), (c), the tail bound and the representations of $m_*$, and computes the two cells and the three conditional probabilities with 1536-bit balls.
