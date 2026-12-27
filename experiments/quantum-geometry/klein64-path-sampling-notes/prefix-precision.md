# Precision needed to certify the ray minimum after a known prefix

Supports the precision table of section 39.11 of *Geometric Intuition for Quantum Computing* and the two passages after it: "the middle row needs exactly $214$ bits at $m=212$ and exactly $216$ bits at $m=213$; $2^mB_P(s)$ lies in $(0.50242,0.51138)$ and $(0.48896,0.49790)$", and "in every run of $10^{20}$ consecutive exponents, more than $80\%$ need $m+2$ bits and more than $10^{-8}$ need $m+3$ bits". The program is `../replay/robin-prefix-precision.py` (python-flint 0.9.0, a few seconds).

The Riemann hypothesis enters through the estimates of Nicolas below; the book takes it from the frozen theorem `D5.S3.Zeros.GRH.riemannHypothesis`.

## 1. Setting and the two estimates

Write $C=e^\gamma$, $h=\ln64$, $a=2(\sqrt2-1)$, $R(n)=C\ln\ln n-\sigma(n)/n$, and for $n$ with $L=\ln n$, $\lambda=\ln L$, $G(n)=\sqrt L\,R(n)/C$. Let $F(v)=\sum_\rho e^{i\gamma_\rho v}/|\rho|^2=\sum_{\gamma>0}2\cos(\gamma v)/(1/4+\gamma^2)$ over the nontrivial zeros $\rho=1/2+i\gamma$, with multiplicity. Its total absolute weight is $\tau=\sum_\rho|\rho|^{-2}=2+\gamma-\ln4\pi=0.0461914\ldots$ Under the Riemann hypothesis, J.-L. Nicolas, *The sum of divisors function and the Riemann hypothesis*, Ramanujan J. 58 (2022) 1113–1157, [doi:10.1007/s11139-021-00491-y](https://doi.org/10.1007/s11139-021-00491-y), proves:

- Theorem 1.1 (i): for every $n\ge2$, $\sigma(n)/n\le C\bigl(\ln\ln n-a/\sqrt L+S_1(L)+3.789/(\sqrt L\,\lambda)+0.026\lambda/L^{2/3}\bigr)$, where $S_1(x)=x^{-1/2}\sum_\rho x^{i\gamma}/|\rho|^2$. Equivalently $G(n)\ge a-F(\lambda)-3.789/\lambda-0.026\lambda L^{-1/6}$.
- Proposition 5.1, (5.2): for every colossally abundant $N\ge N^{(0)}$, $\sigma(N)/N\ge C\bigl(\ln\ln N-a/\sqrt L+S_1(L)+0.9567/(\sqrt L\,\lambda)-0.48\lambda/L^{2/3}\bigr)$, so $G(N)\le a-F(\lambda)-0.9567/\lambda+0.48\lambda L^{-1/6}$. Here $N^{(0)}$ is the colossally abundant number with largest prime factor $10^9+7$, so $\ln N^{(0)}<10^{12}$.

Fix a prefix $P$ of $d$ frames and a label, the depth $s$, and $Y=sh$, $v=\ln Y$, $\delta=\sqrt h/1000$. Assume $d\le\sqrt s/1000$, so $dh\le\delta\sqrt Y$. The quantity $B_P$ is the least $R(64^kq)$ over all addresses $q$ of depth $s$ with prefix $P$ and all $k\ge0$; $64^s\le q<2\cdot64^s$.

The first $1000$ zeros enter through $S(v)=\sum_{\ell\le1000}w_\ell\cos(g_\ell v)$, $w_\ell=2/(1/4+g_\ell^2)$. Arb certifies the ordinates $g_\ell$ (`acb_dirichlet_zeta_zeros`), and $\sum_{\ell\le1000}w_\ell<0.044753$. So $|F(v)-S(v)|\le\tau-\sum_{\ell\le1000}w_\ell<0.00143916$ for every $v$. Since $\sum_{\ell\le1000}g_\ell w_\ell<64$, $S$ is $64$-Lipschitz.

## 2. Lower bound

Let $q$ be an address and $n_k=64^kq$, $q=2^ab$ with $b$ odd. Going from $n_k$ to $n_{k+1}$ raises $\sigma(n)/n=(2-2^{-a-6k})D(b)$ by at most $64^{-k}D(b)\le64^{-k}(1+\ln q)$, and raises $C\ln\ln n$ by at least $Ch/\ln n_{k+1}$. For $k\ge k_0=\lceil3v/h\rceil$ the first is at most $(Y+2)/Y^3$, which is smaller, and $64^{-k}\ln n_{k+1}$ decreases further. So the minimum over $k$ is attained with $\ln n<Y+3v+h+1<Y+5v$. There $|\lambda-v|\le5v/Y$ and $\sqrt{Y/L}\ge1-5v/Y$. Theorem 1.1 then gives
$$
\frac{\sqrt Y}{C}R(n)\ge a-S(v)-0.00143916-\frac{3.789}{v}-10^{-6}\qquad(v\ge100),
$$
because $0.026ve^{-v/6}+66\cdot5v/Y<10^{-6}$ at $v=100$ and both decrease. The same bound holds for $B_P$.

## 3. Upper bound

Put $X=(s-d)h$. Let $A$ be the largest colossally abundant number with $\ln A\le X$, taken after all prime powers that enter at the same critical parameter. If $P$ is the least prime not dividing $A$, then $\vartheta(P-1)\le X$. Every prime contributes at least $\ln2$ and $\pi(x)\ge x\ln2/(2\ln x)$, from $\binom{2m}m\ge2^m$ and $\binom{2m}m\mid\operatorname{lcm}(1,\dots,2m)$. Hence $P\le20X^2$. The next critical parameter $\varepsilon$ is at least $\ln(1+1/P)/\ln P$, and every prime power $p^b$ entering there satisfies $p^b\le1/(\varepsilon\ln2)\le2P\ln P/\ln2<e^{4v}$. For fixed $b$ the critical function $\ln(1+1/(p+\dots+p^b))/\ln p$ is strictly decreasing in $p$, so at most one prime enters for each $b<6v$. The next colossally abundant number therefore exceeds $A$ by a factor below $e^{24v^2}$, and $X-24v^2\le\ln A\le X$. This is far above $\ln N^{(0)}$.

Let $H$ be the sentinel integer of the prefix and $q'=A\lceil H64^{s-d}/A\rceil$. Since $A\le64^{s-d}$, $q'$ lies in $[H64^{s-d},(H+1)64^{s-d})$. Every integer there is an address with prefix $P$, because each arithmetic digit translates back to a unique blueprint digit. Also $D(q')\ge D(A)$, so $B_P\le R(q')\le R(A)+C\ln(\ln q'/\ln A)$. With $\eta=\delta/\sqrt Y+24v^2/Y$ we have $Y(1-\eta)\le\ln A\le Y$ and $|\ln\ln A-v|\le2\eta$. Proposition 5.1 then gives
$$
\frac{\sqrt Y}{C}B_P< a-S(v)+0.00143916+\delta-\frac{0.9567}{v}+4\cdot10^{-6}\qquad(v\ge100),
$$
where $4\cdot10^{-6}$ covers $0.48ve^{-(v-2\eta)/6}$, the phase shift $66\cdot2\eta$ and the excess of the reference term over $\delta$.

## 4. The table and the two middle-row values

A reading $z$ with $|z-m(q)|\le2^{-p}$ is signed when $z-2^{-p}>0$, so every reading in every case can be signed exactly when $B_P>2^{1-p}$. For $s=c\,4^j$ we have $\sqrt Y=2^j\sqrt{ch}$, so $2^jB_P=(\sqrt Y B_P/C)\cdot C/\sqrt{ch}$. For $j\ge72$, $v\ge72\ln4+\ln h>100$. Replacing $S(v)$ by $\pm0.044753$, the bounds of sections 2 and 3 put $2^jB_P$ in $(1/2,1)$ for $c=1$, in $(1/4,1)$ for $c=2$ and in $(1/4,1/2)$ for $c=3$. So the least $p$ is $j+2$, $j+2$ or $j+3$, and $j+3$.

For $c=2$ the precision is $j+2$ exactly when $2^jB_P>1/2$. With the $1000$ zeros at $v=\ln(2h)+j\ln4$ the program finds $2^jB_P\in(0.50242,0.51137)$ at $j=212$ and $(0.48896,0.49789)$ at $j=213$. These need $214$ and $216$ bits.

## 5. Frequencies in a window of exponents

Put $T=a-\sqrt{2h}/(2C)\in(0.01878745,0.01878746)$ and $\theta_\ell=g_\ell(\ln(2h)+j\ln4)$, $\alpha_\ell=g_\ell\ln4/(2\pi)\bmod1$. For $j\ge60000$ the bounds above give $j+2$ bits whenever $S<0.0173$ and $j+3$ bits whenever $S>0.02232$, because $0.0173+0.00143916+3.789/v+10^{-6}<T$ and $0.02232-0.00143916-\delta-4\cdot10^{-6}>T$. For any frequency $f$ and any $W$ consecutive integers, $|W^{-1}\sum e^{2\pi ifj}|\le1/(2W\|f\|)$.

**Low precision.** The distinct points $0,\pm\alpha_1,\dots,\pm\alpha_{1000}$ are more than $1.4\cdot10^{-7}$ apart on the circle. Expanding $S$ and $S^2$, every nonconstant term has such a frequency, and the constant terms are $0$ and $\frac12\sum w_\ell^2<0.000074202$. For $W=10^{20}$ the window means of $S$ and $S^2$ differ from these constants by less than $10^{-12}$. Cantelli's inequality, $\Pr(S\ge c)\le\sigma^2/(\sigma^2+(c-\mu)^2)$, then gives $S<0.0173$ on more than $80\%$ of the window.

**High precision.** Let $v_r=\frac12\sin((r+1)\pi/8)$ for $0\le r\le6$ and $K=\prod_{i=1}^7|\sum_rv_re^{ir\theta_i}|^2\ge0$. Each factor has constant coefficient $\sum v_r^2=1$ and first coefficient $\cos(\pi/8)$, because $v$ is the top eigenvector of the path on seven vertices. All coefficients are nonnegative, so their sum is the peak $(\cot^2(\pi/16)/4)^7<402083$. Apart from the $15$ formal identities, all combinations $\sum_{i\le7}k_i\alpha_i$ with $|k_i|\le6$ are more than $4\cdot10^{-12}$ from $0$ and from every $\pm\alpha_\ell$. So the window mean of $K(S-0.02232)$ exceeds $\cos(\pi/8)\sum_{i\le7}w_i-0.02232-0.000034$, with $\cos(\pi/8)\sum_{i\le7}w_i>0.02247814$. The function is at most $0$ where $S\le0.02232$ and below $402083(0.044753-0.02232)<9020$ everywhere. Hence $S>0.02232$ on more than $10^{-8}$ of the window.

A window starting below $60000$ loses at most $60000$ exponents, which changes neither conclusion. The separations are computed on a grid of $2^{-60}$ from $120$-bit Arb values, by a meet-in-the-middle sort over four and three modes. They bound the finitely many frequency relations used and assume no linear independence of the ordinates.

## 6. What the program checks

`robin-prefix-precision.py` certifies the zeros and the tail mass, the threshold $T$, the error budgets of sections 2 and 3 at $v=100$, the three table rows for $j\ge72$, the enclosures at $j=212,213,1039,1040$, both separation constants, and the two window fractions. It stops at the first failed assertion.

First posted as discussion comments on the book repository.
