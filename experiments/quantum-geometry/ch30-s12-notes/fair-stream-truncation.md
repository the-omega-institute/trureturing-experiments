# Truncating the divisor ratio of a fair gate stream

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph on independent frames prepared in $I_8/8$, where the divisor ratio of the depth-$t$ address is read from its residue modulo $L_z=\operatorname{lcm}(1,\ldots,\lfloor z\rfloor)$ with $z=c\ln t$. It states that almost surely the additive error has lower limit $0$ and that, for every fixed $\rho>1$, its maximum over $T\le t\le\rho T$ tends to $e^\gamma\ln(1+1/c)$; the same holds for $2D(\operatorname{odd}q_t)$; and $c=1$, a modulus of about $\log_2t$ bits, gives $e^\gamma\ln2$.

## Setting

The gates $g_i$ are independent and uniform on $\{0,\ldots,63\}$, $q_0=1$, $q_i=64q_{i-1}+g_i$, so $q_t$ is uniform on $[64^t,2\cdot64^t)$. Write $C=e^\gamma$, $D(n)=\sigma(n)/n$, $H(n)=2D(\operatorname{odd}n)$, $P(x)=\prod_{p\le x}(1-1/p)^{-1}=C\ln x+O(1/\ln x)$ ([Rosser–Schoenfeld 1962](https://doi.org/10.1215/ijm/1255631807)). For $c>0$ put $z=c\ln t$, $u_t=\gcd(q_t,L_z)$ and $E_F(t)=F(q_t)-F(u_t)\ge0$ for $F\in\{D,H\}$.

**Fact.** $\Pr(d\mid q_t)\le3/d$ for every $d\ge1$: the layer has at most $64^t/d+1$ multiples of $d$, none if $d\ge2\cdot64^t$, and $64^{-t}<2/d$ otherwise.

## Theorem

On one event of probability one, for every $c>0$ and $\rho>1$ and both $F$,
$$\liminf_{t\to\infty}E_F(t)=0,\qquad\lim_{T\to\infty}\max_{T\le t\le\rho T}E_F(t)=\limsup_{t\to\infty}E_F(t)=C\ln(1+1/c).$$

## Proof of the upper bound

*Large primes.* Let $y=K\ln t$, $V=\sum_{p>y,\,p\mid q_t}1/p$ and $s=y\ln y/2$. Expanding $e^{sV}=\prod_{p\mid q_t,\,p>y}(1+(e^{s/p}-1))$ over squarefree $d$ and using the Fact,
$$\ln\mathbb Ee^{sV}\le\ln3+\sum_{p>y}\frac{e^{s/p}-1}p\le\ln3+s\sqrt y\sum_{m>y}m^{-2}=O(1+s/\sqrt y),$$
since $e^{s/p}-1\le(s/p)e^{s/p}\le(s/p)\sqrt y$ for $p>y$. Markov's inequality with $\Pr(V>v)\le e^{-sv}\mathbb Ee^{sV}$ and $\sum_tt^{-3}<\infty$ give, almost surely, $V\le(3\ln t+O(1))/s+O(y^{-1/2})$, which is $6/(K\ln y)+o(1/\ln y)$ with $\ln y\sim\ln\ln t$; so $P(y)V=O(1/K)$ with an absolute constant.

*Small primes to high powers.* $u_t$ keeps $p^{\min(v_p(q_t),e_p)}$ with $p^{e_p}\le z<p^{e_p+1}$. Restoring the higher powers multiplies $F$ by at most $\prod_{p\le z}(1-p^{-e_p-1})^{-1}=1+O(z^{-1/2})$, because $\sum_{p\le z}p^{-e_p-1}<3/\sqrt z$.

*Primes between $z$ and $y$.* Fix $\delta>0$ and $K>c+1+2\delta$. The interval $(z,K\ln t]$ has $O_K(\ln t/\ln\ln t)$ primes, so it has $t^{o(1)}$ subsets. By the Fact, the probability that $q_t$ is divisible by a product of such primes exceeding $t^{1+\delta}$ is at most $t^{o(1)}\cdot3t^{-1-\delta}$, which is summable; so eventually the primes of $(z,K\ln t]$ dividing $q_t$ have $\sum\ln p\le(1+\delta)\ln t$. Let $w=(c+1+2\delta)\ln t$; by the prime number theorem $\vartheta(w)-\vartheta(z)>(1+\delta)\ln t$. A set of primes above $z$ with total logarithm at most that has no more elements than $(z,w]$ has primes, and $p/(p-1)$ decreases, so its product of $p/(p-1)$ is at most $P(w)/P(z)$.

*Combination.* Since $u_t\mid L_z$, $F(u_t)\le P(z)$. Altogether, eventually,
$$F(q_t)\le F(u_t)\,\frac{P(w)}{P(z)}\,(1+O(z^{-1/2}))\,e^{2V},\qquad E_F(t)\le P(w)-P(z)+O(1/K)+o(1)=C\ln\frac{c+1+2\delta}c+O(1/K)+o(1).$$
Let $K\to\infty$ along the integers and then $\delta\downarrow0$.

## Proof of the lower bound in every window

Fix $0<a<1$, put $\Lambda=\ln T$, $v=\Lambda/\ln\Lambda$ and
$$M=L_v\prod_{c\ln(\rho T)<p\le(c+a)\Lambda}p .$$
The two factors are coprime for large $T$, and $\ln M=(a+o(1))\Lambda$. Let $r=\lceil\log_{64}M\rceil$. Whatever the history, the next $r$ frames give $64^r$ consecutive endpoints $64^rq+g$, among which at least one is a multiple of $M$, each with conditional probability $64^{-r}\ge1/(64M)$. The window $[T,\rho T]$ holds $\gg_\rho T/r$ disjoint such blocks, so conditioning block by block, no block hits with probability at most $\exp(-T^{1-a+o(1)})$, which is summable over $T$. At a hit depth $t\le\rho T$ we have $v\le z$, so $L_v\mid u_t$ and $F(u_t)\ge D(L_v)=(C+o(1))\ln\ln T$; the primes of the product are larger than $z$, divide $q_t$ and not $u_t$, so
$$\frac{F(q_t)}{F(u_t)}\ge\prod_{c\ln(\rho T)<p\le(c+a)\Lambda}\Big(1+\frac1p\Big)=1+\frac{\ln(1+a/c)+o(1)}{\ln\ln T}.$$
Hence $\max_{[T,\rho T]}E_F\ge C\ln(1+a/c)-o(1)$; let $a\uparrow1$.

## Proof of the lower limit

$D(q_t)-D(u_t)=\sum1/d$ over divisors $d$ of $q_t$ that do not divide $L_z$; each such $d$ exceeds $z$. By the Fact its mean is at most $3\sum_{d>z}d^{-2}=O(1/\ln t)$, and the same holds for $H$ with odd divisors. Along $t_j=\lceil e^{j^2}\rceil$ the means are summable, so $E_F(t_j)\to0$ almost surely.

## Uniformity in $c$ and $\rho$

Intersect the events over rational $c$ and $\rho$. $E_F$ decreases as $c$ grows, the maximum grows with $\rho$, and $C\ln(1+1/c)$ is continuous, so the statements hold for all $c>0$ and $\rho>1$ on the same event. For $c=1$, $\ln L_z\sim z=\ln t$, a modulus of about $\log_2t$ bits, and the peak is $C\ln2=1.23455\ldots$. $\square$

## What the program checks

`fair-stream-truncation.py` needs python-flint 0.9.0 and runs in about two seconds. It checks the Fact on the first three layers, the identity for $D(q)-D(u)$ and the bound $F(u)\le P(z)$ on samples, that $64^r\ge M$ consecutive endpoints contain a multiple of $M$, and the value $C\ln2$.
