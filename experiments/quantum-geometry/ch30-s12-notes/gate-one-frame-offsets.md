# Accumulation points of the first lowest frame for the repeated gate 1

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: "if only gate $1$ is fixed and $t$ runs through $t\equiv2\pmod3$, ... the finite accumulation points of $J_1(t)-\log_{64}t$ are exactly $[L,\infty)$ with $L=\log_{64}(63D(4161)/(64e^\gamma))\approx-0.05780$; every parent is divisible by $4161$, which gives the lower end; with $t+1=3m\ell$, $m$ fixed and the prime $\ell$ growing, one gets a whole interval of length one; letting $m$ run through $\operatorname{lcm}(1,\dots,j)$ these intervals join up to any height."

## Setting

$C=e^\gamma$, $D(n)=\sigma(n)/n$, $R(n)=C\ln\ln n-D(n)$. Writing gate $1$ in all $t$ frames gives the parent $Q_t=(64^{t+1}-1)/63$, which is odd. Let $J_t$ be the first $k\ge0$ at which $R(64^kQ_t)$ is minimal. Put $B_m=(64^{3m}-1)/63$; then $B_1=4161=3\cdot19\cdot73$ and $D(4161)=5920/4161$.

## 1. Where the minimum sits

Let $u=\log_{64}Q_t=t+O(1)$ and $w=63D(Q_t)/(64C)$. Since $D(64^kQ_t)=(2-64^{-k})D(Q_t)$, the divisor ratio grows by $\frac{63}{64}64^{-k}D(Q_t)$ from $k$ to $k+1$, and $C\ln\ln$ grows by $C\ln(1+1/(u+k))$. So $R$ decreases exactly while $64^k\ln(1+1/(u+k))<w$, and $J_t$ is the first $k$ with $64^k\ln(1+1/(u+k))\ge w$. (The left side grows by a factor more than $32$ per step, so there is one switch.) With $\ln(1+1/(u+k))=(u+k)^{-1}(1+O(1/t))$ and $k=O(\ln t)$,
$$J_t=\bigl\lceil\log_{64}(tw)+O((\ln t)/t)\bigr\rceil,\qquad J_t-\log_{64}t=\log_{64}w+\rho_t+o(1),$$
where $\rho_t\in[0,1)$ is the rounding up of $\log_{64}(tw)$, up to the $o(1)$ error. For $t\equiv2\pmod3$, $3\mid t+1$, so $B_1=4161$ divides $Q_t$ and $D(Q_t)\ge D(4161)$. Hence every finite accumulation point is at least $L=\log_{64}(63D(4161)/(64C))=-0.05779989438\ldots$

## 2. Whole intervals of limits

Fix $m\ge1$ and let $t+1=3m\ell$ with $\ell$ prime and $\ell\nmid x-1$, where $x=64^{3m}$. Then $Q_t=B_m\Phi_\ell(x)$ with $\Phi_\ell(x)=(x^\ell-1)/(x-1)$. Since $\Phi_\ell(x)\equiv\ell\pmod{x-1}$, $\gcd(B_m,\Phi_\ell(x))$ divides $\gcd(x-1,\ell)=1$. A prime $r\mid\Phi_\ell(x)$ does not divide $x-1$, so the order of $x$ modulo $r$ is $\ell$ and $r\equiv1\pmod\ell$. There are at most $\log_2\Phi_\ell(x)<18m\ell$ such primes, and the $k$-th of them is at least $k\ell+1$, so
$$\ln D(\Phi_\ell(x))\le\sum_{k\le18m\ell}\frac1{k\ell}\le\frac{1+\ln(18m\ell)}\ell\to0.$$
So $D(Q_t)\to D(B_m)$ and $\log_{64}w\to L_m=\log_{64}(63D(B_m)/(64C))$. By the prime number theorem, primes $\ell$ make the fractional part of $\log_{64}(t\,w)$ approach any prescribed value from inside $(0,1)$, so $\rho_t$ approaches every value in $(0,1)$, and by a diagonal argument also $0$ and $1$. So every point of $[L_m,L_m+1]$ is an accumulation point. For $m=1$ this interval starts at $L$.

## 3. No gaps

Let $m_j=\operatorname{lcm}(1,\dots,j)$. Since $B_m\mid B_{m'}$ when $m\mid m'$, $D(B_{m_j})$ is nondecreasing. It tends to infinity: for every prime $5\le p\le j$ other than $7$, $\operatorname{ord}_p64$ divides $p-1$, hence $m_j$, so $p\mid B_{m_j}$ and $D(B_{m_j})\ge\prod_{p\le j,\ p\nmid126}(1+1/p)$.

When $m_j\ne m_{j-1}$, $j=p^a$ for a prime $p$ and $m_j=pm_{j-1}$. With $x=64^{3m_{j-1}}$, $B_{m_j}=B_{m_{j-1}}\cdot(x^p-1)/(x-1)$. By lifting the exponent, an odd prime $r\mid x-1$ with $r\ne p$ has $v_r(x^p-1)=v_r(x-1)$, so among the old primes only $p$ can gain, and its Euler factor grows by less than $p/(p-1)\le2$. A new prime $r\ne p$ has $\operatorname{ord}_r64\mid3m_j$ but $\operatorname{ord}_r64\nmid3m_{j-1}$, so $v_p(\operatorname{ord}_r64)=v_p(3m_j)\ge a$ and $r\equiv1\pmod j$. There are fewer than $18m_j$ new primes, so as in §2 their Euler factors contribute at most $(1+\ln(18m_j))/j$ to the logarithm. Using $m_j<3^j$ (D. Hanson, "On the product of the primes", *Canad. Math. Bull.* 15 (1972), 33–37, [doi:10.4153/CMB-1972-007-7](https://doi.org/10.4153/CMB-1972-007-7)),
$$\ln\frac{D(B_{m_j})}{D(B_{m_{j-1}})}<\ln2+\ln3+\frac{1+\ln18}j<\ln64\qquad(j\ge2).$$
So $L_{m_j}-L_{m_{j-1}}<1$: consecutive intervals $[L_{m_j},L_{m_j}+1]$ overlap, start at $L_{m_1}=L$ and reach every height. Together with §1, the finite accumulation points are exactly $[L,\infty)$. $\square$

## 4. The growth scale

$Q_t$ divides $2^{6(t+1)}-1$, so P. Erdős's bound $D(2^n-1)\ll\ln\ln n$ (*Israel J. Math.* 9 (1971), 43–48, [doi:10.1007/BF02771618](https://doi.org/10.1007/BF02771618); restated in Engberg and Pollack, [arXiv:2006.02373](https://arxiv.org/abs/2006.02373), §1) gives $\log_{64}w\le\log_{64}\ln\ln t+O(1)$. Along $t+1=3m_j$, $D(Q_t)\ge\prod_{p\le j,\ p\nmid126}(1+1/p)\gg\ln j$ by Mertens' theorem, while $\ln\ln t\le\ln j+O(1)$. Hence
$$\limsup_{t\equiv2\ (3)}\frac{J_t-\log_{64}t}{\log_{64}\ln\ln t}=1.$$

## What the program checks

`gate-one-frame-offsets.py` (python-flint 0.9.0, under a second) checks $B_1=4161=3\cdot19\cdot73$, $4161\mid Q_t$ for $t\equiv2\pmod3$ below $600$, $D(4161)=5920/4161$ and the value of $L$. For $t=2,5,\dots,41$ it factors $Q_t$, computes the margins along the ray with $200$-bit balls, and confirms that the first minimum is the first $k$ with $64^k\ln(1+1/(u+k))\ge w$. It checks the coprime factorization $Q=B_m\Phi_\ell(64^{3m})$ and that small prime factors of $\Phi_\ell$ are $1\bmod\ell$ for $m\le3$ and nine primes $\ell$; $m_j<3^j$ for $j\le3000$; the step inequality; the factorization of $B_2$; and that new primes in $B_{m_j}$ are $1\bmod j$ for $j=2,3,4$. It prints `PASS 12 checks`.
