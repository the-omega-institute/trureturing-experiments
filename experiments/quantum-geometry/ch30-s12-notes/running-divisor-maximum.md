# Running maxima of the divisor ratio along one direction

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*, the paragraphs on reading the address of one measured direction modulo a least common multiple and on the running maxima: "take $a>0$, $z=(\ln t)^a$, $L_z=\operatorname{lcm}(1,\dots,\lfloor z\rfloor)$ ... on almost every path the lower limit of $D(q_t)/D(g_t)$ is $1$ and the upper limit is $\max(1,1/a)$ ... for every $\delta>0$, $\sum_{p\mid q_t,\ p>(\ln t)^{1+\delta}}1/p\to0$ ... $\lim_{T\to\infty}\max_{3\le t\le T}X_t/(C\ln\ln T)=1$", for every initial Bloch state.

## Setting

$C=e^\gamma$, $D(n)=\sigma(n)/n$, $R(n)=C\ln\ln n-D(n)$. One direction is measured in the root octant and its cells are subdivided; $q_t$ is the address after $t$ frames from the sentinel $1$, so $64^t\le q_t<2\cdot64^t$. Put $H_t=2D(\operatorname{odd}q_t)$, $A_t=C\ln(t\ln64)$ and $m_t=\min_{k\ge0}R(64^kq_t)$. "Almost every" refers to normalized plane area $\lambda$ on the root section; by the Setting of [the lemma note](direction-ergodic-lemmas.md), it then holds for the conditioned Born law of every qubit state. Lemma numbers refer to that note.

**The ray minimum.** Every endpoint satisfies $\ln\ln(64^kq_t)\ge\ln(t\ln64)$ and $D(64^kq_t)=(2-2^{-6k-v_2(q_t)})D(\operatorname{odd}q_t)<H_t$, so $A_t-m_t\le H_t$. At $k=\lceil2\log_{64}(t+1)\rceil$ the ruler moves by $O((\ln t)/t)$ and $H_t-D(64^kq_t)=O(H_t/t^2)$. Since $H_t=O(\ln t)$ by Robin's unconditional bound,
$$A_t-m_t=H_t+O((\ln t)/t)\quad\text{for every address.}\tag{0}$$

## 1. Large prime factors

**Proposition A.** For every $\delta>0$, almost surely $V_t=\sum_{p\mid q_t,\ p>z_t}1/p\to0$, where $z_t=(\ln t)^{1+\delta}$.

*Proof.* Fix $c>0$ below the frequency of the blueprint gates $\{0,1\}$, so that $G_R=\{J_r\ge cr\text{ for all }r\ge R\}$ increases to a full-measure event (Lemma 5). By Lemma 6 from the root, for odd $d\ge64^R$,
$$\lambda(G_R\cap\{d\mid q_t\})\le C_0d^{-\alpha};$$
the event is empty when $d>q_t$, so $r=\lfloor\log_{64}d\rfloor\le t$. Fix $\varepsilon>0$ and put $s=3\ln t/\varepsilon$. For large $t$, $z_t>\max(s,64^R)$, so $e^{s/p}\le1+2s/p$ for $p>z_t$, and expanding the product over the primes of $q_t$ above $z_t$,
$$\mathbb E\bigl[\mathbf1_{G_R}e^{sV_t}\bigr]\le\sum_{d}\frac{(2s)^{\omega(d)}}{d}\lambda(G_R\cap\{d\mid q_t\})\le C_0\prod_{p>z_t}\Bigl(1+\frac{2s}{p^{1+\alpha}}\Bigr)\le C_0\exp\Bigl(\frac{4s\,z_t^{-\alpha}}{\alpha}\Bigr),$$
the sum running over squarefree $d$ whose primes exceed $z_t$. Here $s\,z_t^{-\alpha}=O((\ln t)^{1-(1+\delta)\alpha})=o(\ln t)$. By Markov's inequality $\lambda(G_R\cap\{V_t>\varepsilon\})\le e^{-s\varepsilon}t^{o(1)}=t^{-3+o(1)}$, which is summable. Borel–Cantelli over $t$, and a union over countably many $R,\varepsilon,\delta$, give the claim. $\square$

## 2. Hitting a full least common multiple in every scale

**Proposition B.** Let $T_j=100^j$, $y_j=\lfloor\ln T_j/10\rfloor$ and $L^{(j)}=\operatorname{lcm}(1,\dots,y_j)$. Almost surely, for all large $j$ there is a frame $t\in[T_j/100,T_j]$ with $L^{(j)}\mid q_t$.

*Proof.* Write $T=T_j$, $L=L^{(j)}$, $r=\lceil\log_{64}L\rceil$.

*Balanced boundaries have positive lower density.* Segment lengths $J_i$ satisfy $\Pr(J_i>h\mid\text{past})\le27/(h+3)^2$ (Lemma 2), so their conditional means are below $8.67$ and their conditional $3/2$-moments are bounded. By Chow's strong law for martingale differences and Kronecker's lemma, $\limsup_m m^{-1}\sum_{i\le m}J_i\le8.67$ almost surely. So eventually at least $n/3$ segments end in the first $3n$ substeps; moving each end to the next frame boundary (Lemma 2.4) gives at least $n/9$ of the first $n$ frame boundaries with $\kappa\le5$. Hence eventually $[T/100,T-r]$ contains at least $T/12$ such boundaries.

*Trials.* Starting at $T/100$, take the first boundary with $\kappa\le5$ and run a trial of the next $r$ frames; start the next trial at the first such boundary after it ends. At a trial start $\tau$, the next $r$ frames can write any arithmetic value $w\in[0,64^r)$, so $q_{\tau+r}=64^rq_\tau+w$; one blueprint word gives $w\equiv-64^rq_\tau\pmod L$, since $64^r\ge L$ and each arithmetic word comes from exactly one blueprint word at the given offset. The cell $W$ of that word has $\lambda(\Delta_W)\ge2^{-9r}$, because each substep at most doubles every column sum and $\det W\ge1$. By Lemma 3 its conditional probability is at least $p_T=2^{-9r}/125$. With $\ln L=\psi(y_j)\le1.04\,y_j$ (Rosser–Schoenfeld), $2^{-9r}\ge T^{-0.3}$ for large $T$. Trial starts are stopping times and each outcome is known before the next start, so conditioning step by step,
$$\Pr\bigl(\text{at least }n\text{ trials, all fail}\bigr)\le(1-p_T)^n .$$
Take $n=\lfloor T/(12(r+1))\rfloor$; the bound is $\exp(-T^{0.7-o(1)})$, summable over $j$. Since eventually there are at least $n$ trials, Borel–Cantelli gives a success in every large scale. $\square$

At a success, $D(q_t)\ge D(L)$, and
$$D(L)=\prod_{p\le y}\frac p{p-1}\bigl(1-p^{-1-\lfloor\log_py\rfloor}\bigr)\ge\Bigl(1-\frac1y\Bigr)^{\pi(y)}\prod_{p\le y}\frac p{p-1}=(1+o(1))\,C\ln y\tag{1}$$
by Mertens, since $p^{1+\lfloor\log_py\rfloor}>y$ and $\pi(y)/y\to0$.

## 3. Running maxima

**Theorem.** Almost surely, for $X_t=D(q_t)$, $X_t=H_t$ and $X_t=A_t-m_t$,
$$\lim_{T\to\infty}\frac{\max_{3\le t\le T}X_t}{C\ln\ln T}=1 .$$
In particular $m_t=C\ln(t\ln64)-O(\ln\ln t)\to\infty$.

*Proof.* Upper bound: write $z=z_t$. Then
$$D(\operatorname{odd}q_t)\le\prod_{2<p\le z}\frac p{p-1}\cdot\exp\Bigl(\sum_{p\mid q_t,\,p>z}\frac1{p-1}\Bigr)=\tfrac12(1+o(1))C\ln z\cdot e^{(1+o(1))V_t},$$
so by Proposition A, $H_t\le(1+\delta+o(1))C\ln\ln t$; let $\delta\downarrow0$. Also $D(q_t)<H_t$, and (0) handles $A_t-m_t$. Lower bound: for $T_j\le T<T_{j+1}$, Proposition B and (1) give a frame $t\le T_j$ with $D(q_t)\ge(1+o(1))C\ln y_j=(1+o(1))C\ln\ln T$; then $H_t\ge D(q_t)$ and (0) again. $\square$

## 4. Reading the address modulo a least common multiple

**Theorem.** Fix $a>0$, $z=(\ln t)^a$, $L_z=\operatorname{lcm}(1,\dots,\lfloor z\rfloor)$, $g_t=\gcd(q_t,L_z)$. Almost surely
$$\liminf_{t\to\infty}\frac{D(q_t)}{D(g_t)}=1,\qquad\limsup_{t\to\infty}\frac{D(q_t)}{D(g_t)}=\max(1,1/a),$$
and the same holds for $D(\operatorname{odd}q_t)/D(\operatorname{odd}g_t)$. For $a=1$ the ratio tends to $1$, so by (0) $2D(\operatorname{odd}g_t)$ estimates $A_t-m_t$ with relative error tending to zero; $q_t\bmod L_z$ determines $g_t$ and has $\log_2L_z=\psi(z)/\ln2=(1+o(1))\log_2t$ bits.

*Proof.* Since $g_t\mid q_t$, the ratio is at least $1$. At a prime $p\le z$, $v_p(L_z)=e$ with $p^{e+1}>z$, so the local loss is at most $(p/(p-1))/D(p^e)=(1-p^{-e-1})^{-1}<(1-1/z)^{-1}$, and the total small-prime loss is at most $(1-1/z)^{-\pi(z)}=1+o(1)$. Hence
$$\frac{D(q_t)}{D(g_t)}=(1+o(1))\prod_{p\mid q_t,\ p>z}D(p^{v_p(q_t)}).$$
*Upper limit, upper bound.* The product is at most $\prod_{z<p\le z_t}\frac p{p-1}\cdot e^{(1+o(1))V_t}$, which by Mertens and Proposition A tends to at most $(1+\delta)/a$ when $a<1+\delta$, and to at most $1$ otherwise. Let $\delta\downarrow0$.
*Upper limit, attained.* For $a<1$, at the successes of Proposition B every prime $z<p\le y_j$ divides $q_t$, and $\prod_{z<p\le y_j}(1+1/p)\sim\ln y_j/\ln z\to1/a$.
*Lower limit.* Along $t_k=\lceil\exp(2^k)\rceil$, Lemma 6 gives $\mathbb E[\mathbf1_{G_R}\sum_{p\mid q_t,\,p>z}1/p]\le C_0\sum_{p>z}p^{-1-\alpha}\le2C_0z^{-\alpha}/\alpha$, and $z_{t_k}^{-\alpha}=2^{-ka\alpha}$ is summable. By Markov and Borel–Cantelli the sum tends to $0$ along $t_k$, so the product tends to $1$ there.
The prime $2$ cancels in the odd version. For $a=1$, $\psi(z)\sim z=\ln t$ by the prime number theorem. $\square$

## What the program checks

`running-divisor-maximum.py` (python-flint 0.9.0, under a second) checks the finite inequalities the proofs use and the size of the explicit products:

- $e^x\le1+2x$ on $[0,1]$;
- $\psi(z)\le1.04z$ at nine points up to $10^6$;
- $9r\ln2\le0.3\ln T$ for $\ln T\ge44$, which gives $2^{-9r}\ge T^{-0.3}$;
- the small-prime loss lies between $1$ and $(1-1/z)^{-\pi(z)}$, which is $1.08166$ at $z=10^6$;
- $D(\operatorname{lcm}(1,\dots,z))/(C\ln z)$ for $z=10^3,\dots,10^6$, within $0.002$ of $1$ at $10^6$;
- the Mertens ratio between $10^3$ and $10^6$;
- $\psi(10^6)/10^6$.

It prints `PASS 7 checks`.
