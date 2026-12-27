# Robin readings when every gate of the record is lost

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the two paragraphs on a record of which only the depth $t$ is known. The first gives the least distance between the readings $R(64^{k_t}q)$ of the two promise classes, $[b-a-(B-a)/(2\cdot64^{k_t})]_++O_{a,b,J}(B^{-J})$, and the three-frame numbers for $a=1/2$, $b=2$. The second gives the precision $b_t=6t+\log_2t+O(1)$ needed to recover the parent itself, reached by the two readings at $2t$ and $3t$, the lower bound from bounded prime gaps, and the examples $332640$ and $524219$, $524221$.

## Setting

Notation as in [erased-window-readers.md](erased-window-readers.md): layer $t$, $Y=t\ln64$, $h=\ln64$, $C=e^\gamma$, $D(n)=\sigma(n)/n$, $H(n)=2D(\operatorname{odd}n)$, $R(n)=C\ln\ln n-D(n)$, $m(q)=\inf_kR(64^kq)$, $\beta_j=1-2^{-j-1}$, and its Lemma 1: $D(64^kq)=\beta_{A+6k}H(q)$ for $A=v_2(q)$, and $m(q)=C\ln Y-H(q)+O(\ln Y/Y)$ uniformly on the layer. Put $B=C\ln Y$ and $z_t=2^{-6k_t-1}=1/(2\cdot64^{k_t})$.

## Lemma 1 (calibrated reading)

Subtract the known term $C\ln(1+k_t/t)$ from $R(64^{k_t}q)$ and call the result $Z(q)$. Then, uniformly in $k_t\ge0$ and $q$,
$$Z(q)=m(q)+2^{-A}z_t\big(B-m(q)\big)+O(\ln Y/Y).$$

*Proof.* $C\ln(\ln q+k_th)=C\ln Y+C\ln(1+k_t/t)+O(1/Y)$ because $\ln q\in[Y,Y+\ln2)$, and $D(64^{k_t}q)=H(q)-2^{-A}z_tH(q)$. Substitute $H(q)=B-m(q)+O(\ln Y/Y)$. $\square$

## Lemma 2 (addresses with a prescribed margin and valuation)

Let $s$ range over a compact subset of $(0,\infty)$, $J>0$ and $0\le A\le c\ln B$. For all large $t$ there is $q$ in layer $t$ with $v_2(q)=A$ and $m(q)=s+O_J(B^{-J})$, uniformly in $s$ and $A$.

*Proof.* Let $w=\lfloor e^{-s/C}Y\rfloor$, $L=\operatorname{odd}\operatorname{lcm}(1,\ldots,w)$ and $X=64^t/(2^AL)$, which is $e^{\Omega(Y)}$ because $\ln L=\psi(w)+O(1)\le(1-\varepsilon)Y$. Take a prime $P\in[X,2X)$ and $q=2^ALP$. Since $P>w$, $H(q)=2D(L)(1+1/P)$. The prime number theorem with the classical error term gives, by partial summation, $\prod_{p\le w}(1-1/p)^{-1}=C\ln w\,(1+O(e^{-c\sqrt{\ln w}}))$, and truncating the exponents of $\operatorname{lcm}(1,\ldots,w)$ costs a relative $O(w^{-1/2})$ (Lemma 3(b) of the companion note). So $H(q)=C\ln w+O_J(B^{-J-2})$, and $m(q)=C\ln(Y/w)+O_J(B^{-J-2})=s+O_J(B^{-J-2})$. $\square$

## Theorem 3 (the least distance between the two classes)

Fix $0<a<b$. Let $\Delta_t$ be the least $|R(64^{k_t}q_\ell)-R(64^{k_t}q_h)|$ over $q_\ell,q_h$ of layer $t$ with $m(q_\ell)\le a$ and $m(q_h)\ge b$. For every fixed $J>0$, uniformly in $k_t\ge0$,
$$\Delta_t=\big[b-a-z_t(B-a)\big]_++O_{a,b,J}(B^{-J}).$$

*Proof.* Both classes are nonempty by Lemma 2. Since $B-m=H+O(\ln Y/Y)>0$, Lemma 1 gives $Z\ge b-O(\ln Y/Y)$ on the high side. On the low side $Z\le m+z_t(B-m)\le a+z_t(B-a)+O(\ln Y/Y)$, because $m\mapsto(1-z_t)m+z_tB$ increases. As $\ln Y/Y=O(B^{-J})$, this is the lower bound.

For the upper bound let $\varepsilon_t=B^{-J-1}$ and $s_\ell=a-\varepsilon_t$. If $z_tB\le2(b+2)$, take the low address with $A=0$ and the high address with target $s_h=\max(b+\varepsilon_t,\,s_\ell+z_t(B-s_\ell))$, which is bounded, and $A$ the least integer $\ge(J+4)\log_2B$, so that its correction $2^{-A}z_tB\le B^{-J-3}$. Lemma 2 makes both promises strict, and Lemma 1 gives $|Z_h-Z_\ell|=[b-a-z_t(B-a)]_++O(B^{-J})$. If $z_tB>2(b+2)$, take the low address with $A=\lfloor\log_2(z_tB/(b+1))\rfloor$, so that $2^{-A}z_tB\in[b+1,2(b+1))$ and $Z_\ell=s_\ell+2^{-A}z_t(B-s_\ell)$ is bounded and larger than $b$; take the high address with target exactly that value and a large valuation as before. Then $|Z_h-Z_\ell|=O(B^{-J})$, and the formula gives $0$ because $z_t(B-a)>b-a$. $\square$

A reading with error at most $\delta$ decides the side when $\Delta_t>2\delta$; when some pair is closer than $2\delta$, both members allow a common rational answer.

## The three-frame example

Take $t=3$, $a=1/2$, $b=2$ and read $k=1$. The replay `../replay/robin-erased-end-radius.py` certifies that layer three has $71$ parents with $m\le1/2$ and $221888$ with $m\ge2$. The largest reading on the low side is $0.98304171\ldots<0.983042$, at $282240$; the smallest on the high side is $2.0000059\ldots>2.000005$, at $499689$; the least gap is $1.01696427\ldots$. With error $1/2$, the bit "the reading exceeds $3/2$" is therefore correct on the whole layer. Reading both $k=0$ and $k=1$, the least over low–high pairs of the larger of the two coordinate differences is $1.50206651849996\ldots$, attained only by $504000$ and $377124$.

## Theorem 4 (precision for recovering the parent)

Each query $k$ returns $R(64^kq)$ with an error in $[-2^{-b},2^{-b}]$ chosen arbitrarily at each query. Let $b_t$ be the least $b$ for which some reader recovers every parent of layer $t$. Then $b_t=6t+\log_2t+O(1)$, and the two queries $2t$ and $3t$ suffice.

*Upper bound.* Let $U=64^t$, $x=\log_{64}q\in[t,t+1/6)$, $A=v_2(q)$ and $d=H(q)2^{-A-1}$. By Lemma 1 of the companion note,
$$R(64^{3t}q)-R(64^{2t}q)=G(x)-d(U^{-2}-U^{-3}),\qquad G(x)=C\ln\frac{x+3t}{x+2t}.$$
Here $d\le D(\operatorname{odd}q)\le1+\ln(2U)\le5t$. $G$ decreases with $|G'(x)|=Ct/((x+2t)(x+3t))$, and consecutive parents differ in $x$ by $\log_{64}(1+1/q)\ge1/(2hU)$, so consecutive values of $G$ differ by more than
$$D_t=\frac{Ct}{2hU(3t+1/6)(4t+1/6)} .$$
The observed difference lies in $[G-5t/U^2-2\delta,\,G+2\delta]$, and these intervals are disjoint for distinct parents when $5t/U^2+4\delta<D_t$. That holds for $\delta=2^{-b}$ with $b=6t+\log_2t+O(1)$.

*Lower bound.* Maynard's sieve with an admissible $105$-tuple of diameter $600$ gives, for every large $N$, some $n\in[N,2N)$ for which two of $n+h_1,\ldots,n+h_{105}$ are prime ([Maynard 2015](https://doi.org/10.4007/annals.2015.181.1.7), §§2 and 4: the sieve sum is positive for all large $N$). Take $N=U/4$; this gives primes $N\le p<p'\le2N+600$ with $p'-p\le600$. With $m=\lceil5U/(4p)\rceil\le5$, both $mp$ and $mp'$ lie in $[U,2U)$, since $5U/4\le mp<5U/4+p$ and $mp'-mp\le3000$. For $z\in\{p,p'\}$ and every $k$,
$$R(64^kmz)=C\ln(\ln(mz)+kh)-D(64^km)(1+1/z),$$
and the right side, as a function of real $z$, has derivative at most $C/(z\ln U)+D(64^km)/z^2$ in absolute value, with $D(64^km)\le2D(\operatorname{odd}m)\le8/3$ and $z\ge U/4$. Hence $|R(64^kmp)-R(64^kmp')|\le600[4C/(U\ln U)+128/(3U^2)]$ for every $k$. If $2^{1-b}$ exceeds this bound, a common rational answer exists at every query, so no reader, adaptive or not, separates the two parents. Thus $b_t\ge\log_2(U\ln U)-O(1)=6t+\log_2t-O(1)$. $\square$

## The examples of Theorem 4

At $t=3$ the radius $5.4384\times10^{-9}$ satisfies $5t/U^2+4\delta<D_3$. The readings $2179996593/2^{30}$ and $2727137898/2^{30}$ are within this radius of $R(64^6\cdot332640)$ and $R(64^9\cdot332640)$, so they recover $332640$.

The primes $p=524219$ and $p'=524221$ lie in layer three. Both are odd, so with $A=1/p-1/p'$,
$$R(64^kp')-R(64^kp)=C\ln\frac{\ln p'+kh}{\ln p+kh}+(2-64^{-k})A,$$
both terms positive. Half of it is $2.57987897476060\ldots\times10^{-7}$ at $k=0$; for $k\ge1$ it is at most half of the first term at $k=1$ plus $A$, which is below $1.96075\times10^{-7}$. So an error bound of $2.58\times10^{-7}$ per reading lets the two parents receive the same answer at every endpoint.

## What the program checks

`blind-readings.py` needs python-flint 0.9.0, loads `../replay/robin-erased-end-radius.py` and runs in about ten seconds. It reuses the replay's certified classification of layer three, checks the extreme readings at $k=1$, their gap and the bit at $3/2$, finds the closest pair for the two probes by a double-precision search over all $71\times221888$ pairs and certifies it and every pair within $10^{-9}$ of it with 124-bit balls. It then checks the depth-three recovery example and the two primes with 200-bit balls.
