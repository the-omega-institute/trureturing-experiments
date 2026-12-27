# Frame switches of the endpoints $\operatorname{lcm}(1,\dots,q)$

Supports two passages of section 22.4 of *Geometric Intuition for Quantum Computing*:

- "within one bit length $Q$ strictly increases, so the lowest point can switch only once, between the two adjacent frames selected by the bit length; for $256\le q<512$ it stays at the endpoint up to $q=361$, moves one frame at $367$, and returns to the endpoint at $q=512$";
- "for the 85-frame record the ratio $Q$ at one more step from $64L_q$ lies in $(0.79712,0.79713)$ and $(1.15602,1.15603)$; hence $J(L_{q_-})=1$ and $J(L_{q_+})=2$".

## 1. Definitions

$C=e^\gamma$, $h=\ln64$, $D(n)=\sigma(n)/n$, $R(n)=C\ln\ln n-D(n)$. For a real cutoff $q\ge11$ let $L_q=\operatorname{lcm}(1,\dots,\lfloor q\rfloor)$, $\psi(q)=\ln L_q$ (Chebyshev's function), $s=\lfloor\log_2q\rfloor=v_2(L_q)$ and $d_q=D(L_q/2^s)$. For $n>5040$ let $J(n)$ be the number of zero frames from $n$ to the first lowest margin on the ray $64^kn$. Note $L_{11}=27720>5040$.

On the ray $n_j=64^jL_q$ we have $v_2(n_j)=s+6j$, so $D(n_j)=(2-2^{-s-6j})d_q$. The divisor gain and the ruler gain of the next step are $\tfrac{63}{64}2^{-s-6j}d_q$ and $C\ln(1+h/(\psi(q)+jh))$. Their ratio is

$$
Q_j(q)=\frac{63\,d_q}{64\cdot2^s\cdot64^j\,C\ln\bigl(1+h/(\psi(q)+jh)\bigr)} .
$$

## 2. The first lowest frame

**Lemma 1.** $J(L_q)$ is the first $j\ge0$ with $Q_j(q)\le1$.

*Proof.* $R(n_{j+1})-R(n_j)$ has the sign of $1-Q_j$. As in the [first-extremum note](first-extremum-order.md), $Q_j/Q_{j+1}=64\ln(1+h/(y+h))/\ln(1+h/y)>64y/(y+2h)>32$ with $y=\psi(q)+jh\ge\ln27720>2h$. So $R$ strictly decreases while $Q_j>1$ and strictly increases after the first $j$ with $Q_j\le1$. $\square$

## 3. One switch per bit length

**Theorem 2.** Fix $s\ge3$. On the prime powers $q\ge11$ with $2^s\le q<2^{s+1}$, $J(L_q)$ is nondecreasing in $q$ and takes at most two values, which are adjacent.

*Proof.* Let $q<q'$ be in the band. Then $L_{q'}/L_q$ is odd, $\psi(q')>\psi(q)$, and $d_{q'}\ge d_q$, since $d$ gains the factor $(p^{a+1}-1)/(p(p^a-1))>1$ at each odd prime power $p^a$. So $Q_j(q')>Q_j(q)$ for every $j$, and $J$ is nondecreasing by Lemma 1. Next we show $Q_j(q')/Q_j(q)<32$. Then, with $j_0=J(L_q)$, $Q_{j_0+1}(q')<Q_{j_0}(q')/32<Q_{j_0}(q)\le1$, so $J(L_{q'})\le j_0+1$.

Since $y\ln(1+h/y)$ increases in $y$, $\ln(1+h/(\psi+jh))/\ln(1+h/(\psi'+jh))\le(\psi'+jh)/(\psi+jh)\le\psi'/\psi$. Each odd prime power $z=p^a$ in $(q,q']$ multiplies $d$ by $1+(p-1)/(p(p^a-1))\le1+1/(z-1)$. Write $X=2^s$. Then

$$
\frac{Q_j(q')}{Q_j(q)}\le\frac{\psi(2X)}{\psi(X)}\exp\Bigl(\frac{N}{X-1}\Bigr),
$$

where $N$ is the number of prime powers in $(X,2X)$. We use two classical Chebyshev bounds.

- Upper: $\prod_{p\le x}p<4^x$, that is $\theta(x)<x\ln4$ (P. Erdős, 1932; see G. H. Hardy and E. M. Wright, *An Introduction to the Theory of Numbers*, Theorem 415; original not checked). Hence $\psi(x)=\sum_{k\ge1}\theta(x^{1/k})\le\ln4\,(x+\sqrt x\log_2x)$.
- Lower: for an integer $r\ge1$, $\binom{2r}{r}$ divides $L_{2r}$, because its exponent at a prime $p$ is $\sum_i(\lfloor2r/p^i\rfloor-2\lfloor r/p^i\rfloor)$ with every term in $\lbrace0,1\rbrace$ and zero once $p^i>2r$. As $\binom{2r}{r}\ge4^r/(2r+1)$, $\psi(x)\ge(x-1)\ln2-\ln(x+1)$ for $x\ge2$.

Every prime in $(X,2X)$ contributes more than $\ln X$ to $\psi(2X)$, and there are at most $\sqrt{2X}\,(s+1)$ higher prime powers below $2X$, so $N\le\psi(2X)/\ln X+\sqrt{2X}(s+1)$. Inserting these bounds gives an explicit function of $s$. The program evaluates it for $8\le s\le20000$; its largest value is $25.98$, at $s=8$. For $s\ge20000$ the first factor is below $4.0001$ and the exponent below $0.001$, and both decrease further. So the ratio is below 32 for all $s\ge8$. For $3\le s\le7$, and in fact for every band below $2^{20}$, the program computes $J(L_q)$ for every prime power and confirms the statement directly. $\square$

## 4. The band $256\le q<512$

The program finds $J(L_q)=0$ for the prime powers $256\le q\le361=19^2$ and $J(L_q)=1$ for $367\le q<512$. The switch values are $0.9850<Q_0(361)<0.9851$ and $1.0037<Q_0(367)<1.0038$. At $q=512$ the bit length grows: $L_{512}=2L_{511}$, the odd divisor ratio is unchanged, $2^s$ doubles and $\psi$ grows only by $\ln2$, so $0.7403<Q_0(512)<0.7404$ and $J(L_{512})=0$.

## 5. The 85-frame cutoffs

Take $q_-=78\cdot64^{84}=39\cdot2^{505}$ and $q_+=113\cdot64^{84}=113\cdot2^{504}$. Both lie in $[2^{510},2^{511})$, so $s=510$. Their own rays rise from the first step, $J(q_\pm)=0$: the odd parts are 39 and 113 and the 2-adic valuations are huge.

Here $L_q$ cannot be written out, so we need explicit prime estimates. They depend on the Riemann hypothesis, which the book takes from the frozen theorem `D5.S3.Zeros.GRH.riemannHypothesis`.

**Prime powers.** Under RH, for $x\ge101$, $\lvert\psi(x)-x\rvert\le\sqrt x\ln x\,(\ln x-\ln\ln x)/(8\pi)\le\sqrt x\ln^2x/(8\pi)$ (E. S. Lee and P. Nosal, arXiv:2312.05628, 2023, Theorem 1.2; original not checked).

**The Mertens product.** Let $S(x)=-\sum_{p\le x}\ln(1-1/p)$ and $E(t)=\psi(t)-t$. Then $S(x)=\sum_{n\le x}\Lambda(n)/(n\ln n)+T(x)$, where $T(x)=\sum_{p\le x}\sum_{k:\,p^k>x}1/(kp^k)$. For $p\le\sqrt x$ the inner sum is at most $2/x$; for $p>\sqrt x$ it is at most $1/p^2$. So $0\le T(x)\le2/\sqrt x+1/(\sqrt x-1)<4/\sqrt x$. Partial summation gives
$$
\sum_{n\le x}\frac{\Lambda(n)}{n\ln n}=\ln\ln x+K+\frac{E(x)}{x\ln x}-\int_x^\infty\frac{E(t)(\ln t+1)}{t^2\ln^2t}\,dt
$$
for a constant $K$. Mertens' third theorem, $S(x)-\ln\ln x\to\gamma$, forces $K=\gamma$. With the bound on $E$ and $\int_x^\infty(\ln t+1)t^{-3/2}dt=(2\ln x+6)/\sqrt x$,
$$
\Bigl\lvert S(x)-\ln\ln x-\gamma\Bigr\rvert\le\varepsilon_M(x)=\frac{3\ln x+6}{8\pi\sqrt x}+\frac4{\sqrt x}.
$$
So $\prod_{p\le x}(1-1/p)^{-1}=C\ln x\cdot e^{\eta}$ with $\lvert\eta\rvert\le\varepsilon_M(x)$. This is our own derivation from Theorem 1.2; it is weaker than the Mertens bound of Corollary 1.3 in the same paper, which is not used here, but it suffices.

**Finite exponents.** $d_q=\tfrac12\prod_{p\le q}(1-1/p)^{-1}\cdot P$ with $P=\prod_{3\le p\le q}(1-p^{-a_p-1})$ and $a_p=\lfloor\log_pq\rfloor$. Each $p^{a_p+1}>q$; for $p\le\sqrt q$ the term is below $1/q$, for $p>\sqrt q$ it is $1/p^2$. So $1-3/\sqrt q\le P\le1$.

Hence
$$
Q_j(q)=\frac{63\,\ln q\;e^{\eta}\,P}{128\cdot2^{s}\,64^j\ln\bigl(1+h/(\psi(q)+jh)\bigr)},\qquad \psi(q)\in q\,[1-\tfrac{\ln^2q}{8\pi\sqrt q},\,1+\tfrac{\ln^2q}{8\pi\sqrt q}].
$$
With $\sqrt q\approx10^{76}$ all error terms are below $10^{-70}$. Arb balls give $Q_0(q_-)\approx51.016$, $0.79712<Q_1(q_-)<0.79713$, and $Q_0(q_+)\approx73.985$, $1.15602<Q_1(q_+)<1.15603$, $Q_2(q_+)\approx0.0181$. By Lemma 1, $J(L_{q_-})=1$ and $J(L_{q_+})=2$.

## 6. What the program checks

`lcm-endpoint-frame-switch.py` (python-flint 0.9.0) walks all prime powers below $2^{20}$, keeping $\psi$ and $d_q$ exactly as Arb balls, and computes $J(L_q)$ by Lemma 1. It confirms Theorem 2 on every band below $2^{20}$, evaluates the analytic bound of section 3 for $8\le s\le20000$, checks the band $256\le q<512$ and the three switch values, and encloses $Q_0,Q_1,Q_2$ at $q_\pm$ with the error terms of section 5. It prints `PASS 13 checks`.

First posted as a discussion comment on the book repository.
