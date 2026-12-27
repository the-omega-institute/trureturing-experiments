# Gate-41 endpoints whose lowest steps differ by any prescribed number

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the sentence that, for every integer $A\ge1$, if the last $s$ of $t$ corner or centre frames are free and $2^s/\ln\ln t\to\infty$, then for every large $t$, every prescribed first $t-s$ frames and either parity of the number of corner frames, two extensions ending in gate $41$ keep the exact exponents $13,8,7,6$ at $3,5,7,11$, have strictly positive Robin margin along their whole rays, and have unique lowest points whose numbers of appended zero gates differ by exactly $A$.

## Setting

A corner frame writes the gate $21$ and a centre frame the gate $0$. From the sentinel $1$, a word $e_1,\ldots,e_t\in\{0,1\}$ gives $P=64^t+21\sum_je_j64^{t-j}$, and the endpoint is $N=64P+41$. Write $h=\ln64$, $C=e^\gamma$, $D(n)=\sigma(n)/n$, $R(n)=C\ln\ln n-D(n)$ and $H=3^{13}5^87^711^6$. The prescribed prefix fixes $e_1,\ldots,e_{t-s}$; put $S=\sum_{j<s}e_{t-j}64^j$ for the free tail.

Because $64\equiv1\pmod{21}$, $P\equiv1$ and $N\equiv105\equiv0\pmod{21}$, and
$$N/21=64S+c,$$
with $c$ fixed by the prefix. $N$ is odd. The condition on the exponents is a congruence on $N/21$ modulo $3^{13}5^97^711^7$: valuations $12,8,6,6$.

## Lemma 1 (residues and parity)

For a fixed odd $q$, uniformly in the prefix,
$$\Pr\big(S\equiv r\ (\mathrm{mod}\ q),\ \textstyle\sum_{j<s}e_{t-j}\equiv\pi\ (\mathrm{mod}\ 2)\big)=\frac1{2q}+O(\rho_q^s),\qquad\rho_q=\cos\frac\pi{2q}<1 .$$

*Proof.* The Fourier coefficient at a frequency $a$ modulo $q$ and a parity sign $\zeta=\pm1$ is $\prod_{j<s}\frac12(1+\zeta e(a64^j/q))$, whose factors have absolute value $|\cos(\pi a64^j/q)|$ or $|\sin(\pi a64^j/q)|$. If $a\not\equiv0$, then $a64^j/q$ is a fraction $k/q$ with $q\nmid k$, so $|\cos|\le\cos(\pi/q)$, and $|\sin|\le\cos(\pi/2q)$ because $q$ is odd. If $a\equiv0$ and $\zeta=-1$, the coefficient is $0$. Fourier inversion gives the claim. $\square$

## Lemma 2 (primes above a fixed bound)

Over the $2^s$ tails with all weights equal,
$$\mathbb E\sum_{p\mid N,\ p>y}\frac1{p-1}\le25y^{-1/6}+O\Big(\frac{1+\ln\ln t}{2^s}\Big),$$
uniformly in the prefix, for $y\ge13$.

*Proof.* Let $13\le p\le64^s$ and $r=\lfloor\log_{64}p\rfloor\le s$. Fix every free frame except the last $r$. Their $2^r$ subset sums $S'$ are distinct and less than $64^r\le p$, and $64$ is invertible modulo $p$, so at most one makes $p\mid N$. Hence $\Pr(p\mid N)\le2^{-r}\le2p^{-1/6}$, and these primes contribute at most $\sum_{p>y}4p^{-7/6}\le25y^{-1/6}$.

Two tails give endpoints that differ by $21\cdot64$ times a nonzero number below $64^s$, so a prime above $64^s$ divides at most one of the $2^s$ endpoints. Let $Q_*$ be their product; $\ln Q_*\le2^s(t+2)h$. With $X=\max(64^s,\ln Q_*)$, the primes in $(64^s,X]$ give at most $\ln(\ln X/(sh))+O(1/s)\le\ln(1+\ln((t+2)h))+O(1)$ by Mertens' theorem, and those above $X$ number at most $\ln Q_*/\ln X$, giving at most $2/\ln X$. Dividing by $2^s$ gives the second term. $\square$

## Lemma 3 (prescribed divisor ratios)

Let $\Lambda\ge1$. For each $x\in[1,\Lambda]$ there is a finite set $S$ of primes above $11$ with $\prod_{p\in S}(1+1/p)\in(2x,2.2x)$, and finitely many such sets serve all of $[1,\Lambda]$.

*Proof.* Start the product at primes above $10$: its factors are below $1.1$ and $\sum1/p$ diverges, so the partial products pass from below $2x$ into $(2x,2.2x)$. The set of $x$ served by one $S$ is open; compactness gives finitely many. $\square$

## Theorem

Let $A\ge1$ and $2^s/\ln\ln t\to\infty$. For all large $t$, every prefix of length $t-s$ and each parity there are two tails, with endpoints $N_1,N_2$ ending in gate $41$, such that $v_3,v_5,v_7,v_{11}$ of each are $13,8,7,6$, $R(64^kN_i)>0$ for all $k\ge0$, and $k\mapsto R(64^kN_i)$ has a unique minimum, at $k_0$ for $N_1$ and at $k_0+A$ for $N_2$.

*Proof.* **Thresholds.** Since $N$ is odd, $D(64^kN)=(2-64^{-k})D(N)$ and
$$R(64^{k+1}N)-R(64^kN)=C\ln\Big(1+\frac h{\ln N+kh}\Big)-\frac{63}{64}64^{-k}D(N).$$
It is positive when $D(N)<\theta_k$ and negative when $D(N)>\theta_k$, where $\theta_k=\frac{64}{63}64^kC\ln(1+h/(\ln N+kh))$. By concavity $\ln(1+h/(y+h))\ge\frac y{y+h}\ln(1+h/y)$, so $\theta_{k+1}/\theta_k\ge64(\ln N+kh)/(\ln N+(k+1)h)>1$: the margins decrease strictly up to the first index $k$ with $D(N)<\theta_k$ and increase strictly after it.

Choose $k$ with $b=\frac{64C}{63}64^k/t\in[D(H),64D(H))$; then $k=O(\ln t)$. As $\ln N=(t+1)h+O(1)$, $\theta_{k+i}=64^ib(1+o(1))$ uniformly for $0\le i\le A+1$. So if $D(N_1)\in[2.0001b,2.9999b]$, then $\theta_k<D(N_1)<\theta_{k+1}$ for large $t$ and the unique minimum is at $k_0=k+1$; if $D(N_2)\in64^A[2.0001b,2.9999b]$, it is at $k+1+A$.

**Positivity.** $D(N_i)\le3\cdot64^{A+1}D(H)$, so $R(64^kN_i)\ge C\ln\ln N_i-2D(N_i)>0$ for large $t$.

**Existence.** With exact exponents, $D(N)=D(H)D(M)$, $M=N/H$. Apply Lemma 3 with $\Lambda=64^{A+1}$, shrinking the target window slightly so that every $x\in[1,\Lambda]$ has a set $S$ with $\prod_{p\in S}(1+1/p)\in(2.0001x,2.2x)$. Fix one of the finitely many $S$, and $y\ge13$. Let $E$ be the event that $N/21$ has valuations $12,8,6,6$ at $3,5,7,11$, that $p\,\|\,N$ for $p\in S$, and that $p\nmid N$ for the other primes $13\le p\le y$. It is a congruence modulo a fixed odd $q$ of density $\kappa_S\prod_{13\le p\le y,\,p\notin S}(1-1/p)\gg_S1/\ln y$. By Lemma 1, together with the parity, $\Pr(E)\ge c_S/(2\ln y)$ for $s\ge s_0(S,y)$. On $E$, $D(M)=\prod_{p\in S}(1+1/p)\,D(M')$, where all primes of $M'$ exceed $y$, so $\ln D(M')\le\sum_{p\mid N,\,p>y}1/(p-1)$. By Lemma 2,
$$\mathbb E\big[\ln D(M')\mid E\big]\le\frac{2\ln y}{c_S}\Big(25y^{-1/6}+O\Big(\frac{1+\ln\ln t}{2^s}\Big)\Big).$$
Choose $y$ so that the first part is below $0.1$; the second tends to $0$. By Markov's inequality some tail in $E$ with the prescribed parity has $\ln D(M')<0.3$, so $D(M)\in(2.0001x,2.2e^{0.3}x)\subset(2.0001x,2.9999x)$. Taking $x=b/D(H)\in[1,64)$ gives $N_1$, and $x=64^Ab/D(H)\in[64^A,64^{A+1})$ gives $N_2$. All constants depend only on $A$, so the bound on $t$ is uniform over prefixes and parities. $\square$

## What the program checks

`gate41-endpoint-steps.py` needs python-flint 0.9.0 and runs in about a second. It checks $21\mid N$ and $N/21=64S+c$ for all words of length at most $7$, the distinctness of the $2^r$ residues for every prime $13\le p<64^3$, the shape of differences between tails, the exact law of $(S\bmod q,\text{parity})$ for $q=15$ and $33$ against $\rho_q^s$, the growth $1<\theta_{k+1}/\theta_k<64$, and, with 200-bit balls at $t=2860$, $10^4$ and $10^6$, that divisor ratios at the ends of the windows $(2b,3b)$ and $64^A(2b,3b)$ put the minimum at $k+1$ and $k+1+A$ for $A=1,2,3$ over the whole layer.
