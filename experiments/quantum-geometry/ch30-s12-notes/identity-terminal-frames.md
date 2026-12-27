# Lowest frames of two rays that end at the identity

Supports two paragraphs of §30.12.1 of *Geometric Intuition for Quantum Computing*. The first: "at $t=69$ gate $1$ needs two frames and gate $63$ one; at $t=7236$ gate $1$ needs two and gate $63$ three ... along multiples of three, $\limsup G_t/H_t=7/8$ and $\liminf G_t/H_t=-35/192$ ... the densities $7/8$ and $35/192$ ... both lowest margins are $e^\gamma\ln t+O(\ln\ln t)$." The second: "the lower limit of $C_X$ exceeds $0.00331$ frames, upper minus lower limit exceeds $0.0211$ frames ... the limits form a closed interval ... on half of the depths the parent of gate $1$ is divisible by $65$, with divisor ratio at least $84/65$ ... with weights $1/s$ the mean converges to a constant above $0.05014712$ frames."

## Setting

$C=e^\gamma$, $h=\ln64$, $\lambda=63/(64C)$, $D(n)=\sigma(n)/n$, $R(n)=C\ln\ln n-D(n)$. For $3\mid t$, gates $1$ and $63$ written $t$ times give the parents $A_t=(64^{t+1}-1)/63$ and $B_t=2^{6t+1}-1$. $J_d(t)$ is the first $k\ge0$ at which $R(64^kq)$ is minimal, $G_t=J_1(t)-J_{63}(t)$, $H_t=\log_{64}\ln\ln t$, and $o_p=\operatorname{ord}_p2$.

Sources:

- P. Erdős, "On the sum $\sum_{d\mid2^n-1}d^{-1}$", *Israel J. Math.* 9 (1971), 43–48, [doi:10.1007/BF02771618](https://doi.org/10.1007/BF02771618). Its proof splits $\sum_{p\mid2^n-1}1/p$ by $d=o_p$: $\Sigma_1$ over $d\le(\log n)^{16}$, which has fewer than $(\log n)^{32}$ terms; $\Sigma_2$ over $d>(\log n)^{16}$, $p<n$, bounded by an absolute constant in (26); and $\Sigma_3$ over $p\ge n$, less than $1$ by (27).
- P. Moree, "On primes $p$ for which $d$ divides $\operatorname{ord}_p(g)$", [arXiv:math/0407421](https://arxiv.org/abs/math/0407421). Theorem 1 (due to Wiertelak) gives the count of primes $p\le x$ with $d\mid\operatorname{ord}_p(g)$ as $\delta_g(d)\operatorname{Li}(x)+O_{d,g}(x(\log\log x)^{\omega(d)+1}/\log^3x)$. Theorem 2 gives $\delta_g(d)$.
- Linnik's theorem: the least prime in a coprime residue class modulo $m$ is at most $m^{O(1)}$ (T. Xylouris, "On Linnik's constant", [arXiv:0906.2749](https://arxiv.org/abs/0906.2749)).

## 1. Position and depth of the lowest point

For an odd parent $q$ with $x=\log_{64}q=t+O(1)$, the $k$-th increment along the ray is $C\ln(1+1/(x+k))-\frac{63}{64}64^{-k}D(q)$. It is negative exactly while $64^k\ln(1+1/(x+k))<\lambda D(q)$, and the left side grows by a factor more than $32$ per step. So $J$ is the first $k$ with $64^k\ln(1+1/(x+k))\ge\lambda D(q)$. Since $D(q)=O(\ln\ln t)$ by Erdős's theorem, $J=O(\ln t)$. Using $1/(x+k+1)\le\ln(1+1/(x+k))\le1/(x+k)$,
$$J=\bigl\lceil\log_{64}t+\log_{64}(\lambda D(q))+O((\ln t)/t)\bigr\rceil .$$
The lowest margin is $C\ln\ln q-(2-64^{-J})D(q)+O(J/t)=C\ln t+O(\ln\ln t)$, which is positive for large $t$.

*The two depths.* For $t=69$, trial division of $A_{69}$ and $B_{69}$ by the primes below $10^4$, together with the bound $(1+1/9999)^m$ for the cofactor (which has at most $m=\lfloor\log_2(\text{cofactor})/13.287\rfloor+1$ prime factors, all above $10^4$), fixes $J_1=2$ and $J_{63}=1$. For $t=7236$: $7237$ is prime, so $A_{7236}=\Phi_{7237}(64)$, and its prime factors are $\equiv1\pmod{7237}$. There are at most $K=\lfloor\log_2A/\log_27238\rfloor+1$ of them, so $\ln D(A)\le\sum_{k\le K}1/(7237k)$ and $D(A)<1.001616$. Trial division gives $1.05520<D(B_{7236})<1.47367$; the lower end comes from $2^{11}-1=23\cdot89$, since $11\mid43417$. These fix $J_1=2$ and $J_{63}=3$.

## 2. The order constraints and their densities

Since $3\mid t$, $v_3(6(t+1))=1$, so every odd prime $p\mid A_t$ other than $3,7$ has $o_p\mid6(t+1)$ and $9\nmid o_p$. Every prime $p\mid B_t$ has $o_p\mid6t+1$, so $\gcd(o_p,6)=1$.

Moree's Theorem 2 for $g=2$ ($g_0=2$, $h=1$, discriminant $8$) gives $\delta(2)=17/24$, $\delta(3)=3/8$, $\delta(6)=17/64$ and $\delta(9)=1/8$. Hence the primes with $9\nmid o_p$ have density $\delta_A=7/8$, and those with $\gcd(o_p,6)=1$ have density $\delta_B=1-17/24-3/8+17/64=35/192$. With Wiertelak's error term, partial summation gives $\sum_{p\le y,\ p\in S}1/p=\delta\ln\ln y+O(1)$ for both sets $S$.

## 3. Upper bounds

Let $n=6(t+1)$ or $6t+1$. In Erdős's decomposition $\Sigma_2+\Sigma_3=O(1)$. The terms of $\Sigma_1$ with $p>(\ln n)^{34}$ number fewer than $(\ln n)^{32}$ and contribute $O((\ln n)^{-2})$. The remaining primes divide the parent, so they lie in the set $S$ of §2, and
$$\ln D(A_t)\le\sum_{p\mid A_t}\frac1{p-1}\le\delta_A\ln\ln\ln t+O(1),\qquad\ln D(B_t)\le\delta_B\ln\ln\ln t+O(1),$$
since $\ln\ln((\ln n)^{34})=\ln\ln\ln t+O(1)$ and $\sum_p(1/(p-1)-1/p)<\infty$. With §1, $G_t=\log_{64}(D(A_t)/D(B_t))+O(1)$ and $D\ge1$, so $\limsup G_t/H_t\le7/8$ and $\liminf G_t/H_t\ge-35/192$.

## 4. Constructions reaching both ends

*Positive end.* Let $S_y$ be the primes $p\le y$ with $p\nmid126$ and $9\nmid o_p$, and $M=\operatorname{lcm}_{p\in S_y}\operatorname{ord}_p64$. Since $\operatorname{ord}_p64=o_p/\gcd(o_p,6)$ and $v_3(o_p)\le1$, $3\nmid M$. Take a prime $\ell\equiv-1\pmod{6M}$, $\ell\equiv11\pmod{18}$ (the two classes agree modulo $6$ and are coprime to their moduli), and $t=(5\ell-1)/6$. Then $3\mid t$ and $M\mid t+1$, so every $p\in S_y$ divides $A_t$ and $\ln D(A_t)\ge\delta_A\ln\ln y-O(1)$. Also $B_t=2^{5\ell}-1=31\,\Phi_\ell(32)$. For $\ell>31$ the factors are coprime, since $\Phi_\ell(32)\equiv\ell\pmod{31}$. Every prime factor of $\Phi_\ell(32)$ is $\equiv1\pmod\ell$, and there are at most $5\ell$ of them, so $\ln D(\Phi_\ell(32))\le(1+\ln5\ell)/\ell\to0$ and $D(B_t)\to32/31$.

*Negative end.* Let $S'_y$ be the odd primes $p\le y$ with $\gcd(o_p,6)=1$ and $M=\operatorname{lcm}o_p$, which is prime to $6$. Take a prime $\ell$ with $6\ell\equiv1\pmod M$, $\ell\equiv2\pmod3$, and $t=5\ell-1$. Then $3\mid t$ and $M\mid6t+1=5(6\ell-1)$, so $\ln D(B_t)\ge\delta_B\ln\ln y-O(1)$. Also $A_t=\frac{64^5-1}{63}\Phi_\ell(64^5)$, and the same argument gives $D(A_t)\to D((64^5-1)/63)$.

In both cases $M\mid\operatorname{lcm}(1,\dots,\lfloor y\rfloor)$, so the modulus has logarithm $O(y)$. By Linnik's theorem the least admissible $\ell$ has $\ln\ell=O(y)$, hence $\ln\ln\ln t\le\ln\ln y+O(1)$, and $t\to\infty$ with $y$. So $G_t/H_t\ge7/8-o(1)$ along the first family and $\le-35/192+o(1)$ along the second. With §3,
$$\limsup_{3\mid t}G_t/H_t=7/8,\qquad\liminf_{3\mid t}G_t/H_t=-35/192.\qquad\square$$

## 5. Averages over depths

Write $t=3s$. For a prime power $p^j$, let $o=\operatorname{ord}_{p^j}2$ and $a=\operatorname{ord}_{63p^j}2$; then $a=\operatorname{lcm}(6,o)$ for $p\nmid63$, $a=18$ for $p=3$ ($j=1$) and $a=42$ for $p=7$ ($j=1$). Now $p^j\mid A_{3s}$ iff $a\mid18s+6$, which has density $u=\mathbf1_{g\mid6}\,g/a$ with $g=\gcd(18,a)$. And $p^j\mid B_{3s}$ iff $o\mid18s+1$, which has density $v=\mathbf1_{\gcd(o,18)=1}/o$ (and $v=0$ for $p=3,7$).

*Limit laws.* Truncate to finitely many prime powers. The truncated divisor ratios $D_z(A_{3s})$, $D_z(B_{3s})$ are periodic in $s$; let $D_A^{(z)}$, $D_B^{(z)}$ be their laws under the uniform distribution on a period. The truncation error has mean
$$\limsup_X\frac1X\sum_{s\le X}\ln\frac{D(A_{3s})}{D_z(A_{3s})}\le6\sum_{p>z}\frac1{(p-1)o_p}+(\text{geometric tail in }j)\to0 .$$
Here a prime $p$ divides $A_{3s}$ for at most $X\cdot6/o_p+6$ values $s\le X$ (at most $g\le6$ classes modulo $a\ge o_p$). The primes that occur at all for $s\le X$ have $o_p\le18X+6$, so there are $O(X^2)$ of them, and their extra terms total $O(\ln\ln X)=o(X)$. The same holds for $B$. The truncations increase with $z$ and have bounded means, so $\ln D_A^{(z)},\ln D_B^{(z)}$ converge in $L^1$, to limits $\ln D_A$ and $\ln D_B$. Only the two marginal laws enter below. Write $\mathbb EY=(\mathbb E\ln D_A-\mathbb E\ln D_B)/h$, so that
$$\mathbb EY=\frac1h\sum_{p,j}\ln\frac{p^{j+1}-1}{p(p^j-1)}\,(u_{p,j}-v_{p,j}).$$
Every term is nonnegative. For $p\nmid63$ with $\gcd(o,18)=1$ we have $a=6o$, $g=6$ and $u=v$; otherwise $v=0$. The terms with $p\le5000$, $j\le6$ sum to a number in $(0.05014712792730,0.05014712792732)$, so $\mathbb EY>0.05014712$.

*Marginal order.* Collect the orders $o$ with $\gcd(o,18)=1$ in a truncation, and choose $c$ with $18c\equiv-5$ modulo their lcm. If $o\mid18s+1$ then $\operatorname{lcm}(6,o)\mid18(s+c)+6$, so $p^j\mid B_{3s}$ implies $p^j\mid A_{3(s+c)}$. The shift preserves the uniform law on a period, so $D_A^{(z)}$ stochastically dominates $D_B^{(z)}$, and so do the limits. The shift compares laws only; at a single depth $G_{3s}$ can have either sign.

*Phase function.* Put $F(z)=\mathbb E\lceil z+\log_{64}(\lambda D_A)\rceil-\mathbb E\lceil z+\log_{64}(\lambda D_B)\rceil$. Then $F$ has period $1$, and $F(z)=\sum_k[\Pr(D_A>q_k)-\Pr(D_B>q_k)]$ with $q_k=64^{k-z}/\lambda$, so $F\ge0$. Also $\int_0^1F=\mathbb EY$, since $\int_0^1\lceil z+c\rceil dz=c+1$.

*Equal weights.* If $s$ runs through $1,\dots,X$ within one residue class, $s/X$ becomes uniform on $[0,1]$, and $u=\{\log_{64}(s/X)\}$ has density $w(u)=h64^u/63$ on $[0,1)$. Fix a truncation. Along $X$ with $\{\log_{64}(3X)\}\to\theta$, a Riemann sum over each residue class gives $X^{-1}\sum_{s\le X}G^{(z)}_{3s}\to M_z(\theta)=\int_0^1w(u)F_z(\theta+u)\,du$, where $G^{(z)}$ uses the truncated ratios in the formula of §1. The difference of the two ceilings is at most $|\eta|$ plus the indicator of a crossed integer, where $\eta$ is the truncation error of the logarithm. Discarding phases within $\epsilon$ of an integer costs at most $2\epsilon\sup w$, and samples with $|\eta|>\epsilon$ cost at most $\mathbb E|\eta|/\epsilon$. The $O((\ln t)/t)$ term in §1 is handled the same way. Since $\int_0^1|\lceil\phi+a\rceil-\lceil\phi+a'\rceil|d\phi=|a-a'|$, $F_z\to F$ in $L^1$. Letting $z\to\infty$ and then $\epsilon\to0$ gives
$$\lim C_X=M(\theta)=\int_0^1w(u)F(\theta+u)\,du$$
along every such subsequence. Every $\theta$ occurs, and $M$ is continuous, so the accumulation points of $C_X$ are exactly $[\min M,\max M]$. Since $F\ge0$ and $w\ge h/63$, $\min M\ge(h/63)\mathbb EY>0.00331$.

*Oscillation.* Differentiating $M(\theta)=\frac h{63}\int_\theta^{\theta+1}64^{v-\theta}F(v)\,dv$ and using the period gives $M'=h(F-M)$ almost everywhere. Bounds:

- For $p<N=65536$, $\mathbb E\ln D_B\le\sum_{\gcd(o_p,18)=1}1/(o_p(p-1))<0.015274$, using $\ln(p/(p-1))\le1/(p-1)$ for each whole prime.
- For the tail, split each dyadic range $[L,2L)$ at $o_p=\sqrt L$. A prime with $o_p=d$ divides $2^d-1$, so at most $d\ln2/\ln L$ such primes lie in the range. This gives $\sum_{p\ge N}1/((p-1)o_p)\le\frac N{N-1}\cdot\frac{1+\ln2/\ln N}{\sqrt N(1-2^{-1/2})}<0.014171$.
- Hence $\mathbb E\ln D_B<0.02945$. Likewise $\mathbb E\ln D_A<0.267545+6\cdot0.014171$, so $\mathbb EY<0.085$.

For odd $s$, $t+1$ is even and $64^2-1=63\cdot65$, so $65\mid A_{3s}$ and $D(A_{3s})\ge84/65>1.29$. For $1.17\le q\le1.29$, Markov's inequality gives $\Pr(D_A>q)-\Pr(D_B>q)\ge\frac12-0.02945/\ln1.17>0.312$. So $F>0.312$ on a phase interval of length $\ell=\ln(129/117)/h$. If the interval is $[\theta_0,\theta_0+\ell]$, then $M'\ge h(0.312-M)$ on it, so $0.312-M(\theta_0+\ell)\le(0.312-M(\theta_0))e^{-h\ell}$ and $M(\theta_0+\ell)-\min M\ge(0.312-\min M)(1-e^{-h\ell})$. Since $\min M\le\int M=\mathbb EY<0.085$,
$$\max M-\min M\ge(0.312-0.085)(1-e^{-h\ell})=0.227\,(1-117/129)>0.0211 .$$

*Weights $1/s$.* With harmonic weights the phase $\{\log_{64}(3s)\}$ is uniform in each residue class, so the weighted mean of $G_{3s}$ tends to $\int_0^1F=\mathbb EY>0.05014712$, by the same truncation argument. $\square$

## What the program checks

`identity-terminal-frames.py` (python-flint 0.9.0, under a second) computes Moree's densities $17/24,3/8,17/64,1/8$ from Theorem 2 and the values $7/8$, $35/192$, and compares them with the frequencies among primes below $2\cdot10^5$. It checks the order constraints on prime factors below $10^4$ for $3\mid t\le150$; the first lowest frames at $t=69$ and $t=7236$ from interval bounds on $D$, including $D(A_{7236})<1.001616$ and $1.05520<D(B_{7236})<1.47367$; both constructions at $y=40$; the nonnegativity of the terms and the partial sum of $\mathbb EY$; the bound $0.00331$; the small-prime sums and the tail bound; $\mathbb EY<0.085$; the divisibility by $65$; the bounds $0.312$ and $0.0211$; and the shift for $p<200$, $j\le2$, $s<3000$. It prints `PASS 22 checks`.
