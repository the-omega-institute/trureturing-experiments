# Sign certificates for the endpoints $64^kL_z$

Supports three passages of section 22.4 of *Geometric Intuition for Quantum Computing*:

- "sieving the prime-power sums on the about $2\sqrt z$ distinct quotients $\lfloor z/i\rfloor$ and enclosing the logarithms by rational polynomials costs $O(z^{3/4}\operatorname{polylog}z)$ bit operations and $O(\sqrt z\operatorname{polylog}z)$ space for the sign query at a cutoff $z$";
- "to check a negative witness $N=64^kL_z$, enclose $S=\ln((\sigma(N)/N)/(e^\gamma\ln\ln N))$ by a rational interval; the work is polynomial in the binary length of $k$ and in the precision; for $z=4153$ the two absolute scores are about $-0.00218408$ and $-0.00218366$, both with negative upper bounds";
- "at prime cutoffs `robin-endpoint-moments.py prime-frame 101` certifies a strict rise from $64^4L_{100}$ to $64^4L_{101}$; when this fixed-precision reader rejects, the score falls strictly in the given frame, and when it accepts, the score rises strictly in the next frame".

The program for the third passage is `experiments/quantum-geometry/replay/robin-endpoint-moments.py`. This note gives the arguments.

## 1. Notation

$C=e^\gamma$, $h=\ln64$, $D(n)=\sigma(n)/n$, $L_z=\operatorname{lcm}(1,\dots,z)$, $\psi(z)=\ln L_z$, $\theta(z)=\sum_{p\le z}\ln p$, $S(N)=\ln(D(N)/(C\ln\ln N))$. Let $s=\lfloor\log_2z\rfloor$, so $2^s\parallel L_z$, and let $d_z=D(L_z/2^s)$. For $N=64^kL_z$,
$$
S(N)=\ln d_z+\ln2+\ln\bigl(1-2^{-(s+6k+1)}\bigr)-\gamma-\ln\ln\bigl(\psi(z)+kh\bigr).
$$
Robin's inequality $R(N)>0$ holds exactly when $S(N)<0$.

## 2. Power moments on integer quotients

Let $V$ be the set of distinct values $\lfloor z/i\rfloor$, together with $1,\dots,\lfloor\sqrt z\rfloor$; it has at most $2\sqrt z$ elements and is closed under $v\mapsto\lfloor v/p\rfloor$. For $0\le k\le K$ start from $G_k(v)=\sum_{n=2}^vn^k$, computed exactly from $(v+1)^{k+1}-1=\sum_{i\le k}\binom{k+1}{i}\sum_{n\le v}n^i$. For each prime $p\le\sqrt z$ in increasing order, and each $v\in V$ with $v\ge p^2$ in decreasing order, replace
$$
G_k(v)\leftarrow G_k(v)-p^k\bigl(G_k(\lfloor v/p\rfloor)-G_k(p-1)\bigr).
$$
This removes exactly the composites whose least prime factor is $p$, because $n\mapsto n^k$ is completely multiplicative. At the end $G_k(v)=\sum_{p\le v}p^k$. A prime $p\le z^{1/4}$ touches at most $2\sqrt z$ rows; a larger prime touches at most $z/p^2$ rows. Summing gives $O(z^{3/4})$ row updates. Each row holds $K+1$ integers of $O(K\ln z)$ bits.

## 3. Logarithmic sums from the moments

Take $U=z,\lfloor z/2\rfloor,\lfloor z/4\rfloor,\dots$. For a prime $p$ in the block $(\lfloor U/2\rfloor,U]$ put $w=1-p/U\in[0,1/2)$. Then
$$
\ln p=\ln U-\sum_{k\ge1}\frac{w^k}{k}\le\ln U-\sum_{k=1}^K\frac{w^k}{k},
$$
and the omitted tail is at most $2^{-K}/(K+1)$ per prime. The block sums $\sum_pw^k=\sum_{j\le k}\binom kj(-1/U)^j\sum_pp^j$ are exact rationals from the table. Summing over the blocks bounds $\theta(z)$ from above within $z2^{-K}/(K+1)$. The same expansion of $\ln(1+1/p)$ bounds the large-prime part of $\ln d_z$, and the primes $p\le\sqrt z$, whose exponents exceed one, are added individually; these also turn $\theta(z)$ into $\psi(z)$. With $K=4\,\mathrm{bitlength}(z)+8$ the truncation error is $O(z^{-3})$. The constants $\ln U$, $\ln2$, $\ln64$ and $\gamma$ are enclosed to $P$ bits with $\operatorname{poly}(P)$ work, for example by the $2\operatorname{atanh}$ series and by the Euler–Maclaurin expansion of $H_m-\ln m$ with its remainder bound (DLMF 5.11(ii)). In total the sign query at $z$ takes $O(z^{3/4}\operatorname{polylog}z)$ bit operations and $O(\sqrt z\operatorname{polylog}z)$ space. Measured in the input length $\ln z$ this is still exponential.

## 4. The absolute sign certificate

Given $(z,k)$ with $N=64^kL_z>5040$ and a precision $r$, enclose each term of the formula in section 1 to width $2^{-r-3}$ and add. The term $kh$ needs $\ln64$ to $r+\mathrm{bitlength}(k)+O(1)$ bits. If $s+6k+1>r+3$, the factor $\ln(1-2^{-(s+6k+1)})$ lies in $[-2^{-r-2},0]$, so $2^{6k}$ is never formed. Since $\psi(z)+kh>8$, the double logarithm does not amplify errors. The cost is therefore $O(z^{3/4}\operatorname{poly}(r+\mathrm{bitlength}(z)+\mathrm{bitlength}(k)))$. A lower bound above $0$ certifies $R(N)<0$; an upper bound below $0$ certifies $R(N)>0$. If the interval contains $0$, raise $r$; this terminates unless $S(N)=0$.

For $z=4153$ the program gives $2^{39}S\in[-1200712259,-1200712258]$ at $k=0$ and $2^{39}S\in[-1200477463,-1200477462]$ at $k=1$. Both upper bounds are negative, so both endpoints satisfy Robin's inequality strictly.

## 5. The fixed-precision reader at prime cutoffs

For a prime $p\ge13$ and $N=64^kL_{p-1}$ put $Y=\psi(p-1)+kh$ and $l=\ln p$. By Theorem 2 of [prime-power-score-steps](prime-power-score-steps.md), $S(pN)>S(N)$ exactly when $Y>\eta_p$, the root of $f(y)=y(y^{1/p}-1)=l$, and $S(pN)<S(N)$ when $Y<\eta_p$.

**Lemma.** *For every prime $p\ge13$, $p-l/2<\eta_p<p-l/2+1$.*

*Proof.* $f$ is increasing. Put $t=\ln y/p$. At $y=p-l/2$ use $e^t-1\le t+\tfrac12t^2e^t$, $\ln y\le l-l/(2p)$ and $t<l/p$:
$$
f(y)\le\frac{y\ln y}p+\frac{y(\ln y)^2e^{t}}{2p^2}\le l-\frac l{2p}+\frac{l^2}{2p}\bigl(e^{l/p}-1\bigr)+\frac{l^2}{4p^2}.
$$
This is below $l$ when $l(e^{l/p}-1)+l/(2p)<1$, which follows from $(l^2/p)e^{l/p}+l/(2p)<1$; the left side decreases for $p\ge e^2$ and is about $0.72$ at $p=13$. At $y=p-\delta$ with $\delta=l/2-1>0$ use $e^t-1\ge t+\tfrac12t^2$, $\ln y\ge l-\delta/(p-\delta)$ and $(l-x)^2\ge l^2-2lx$. With $\varepsilon=\delta/p$,
$$
f(y)\ge\frac{y\ln y}p+\frac{y(\ln y)^2}{2p^2}\ge l-\frac{\delta(l+1)}p+\frac1p\Bigl(\frac{l^2}2-\frac{\varepsilon l^2}2-\varepsilon l\Bigr).
$$
Since $\delta(l+1)=l^2/2-l/2-1$, this exceeds $l$ exactly when $\varepsilon l\,(l/2+1)<l/2+1$, that is when $\varepsilon l<1$. Now $\varepsilon l<l^2/(2p)$, and $l^2<2p$ holds for all $p\ge13$: $l^2/p$ decreases for $p\ge e^2$ and $l^2<26$ at $p=13$. $\square$

**The reader.** At a prescribed frame $k$, compute rationals with $Y\in[A,B]$, $B-A<1/4$, and $l\le u<l+1/4$, and put $T=p-u/2$. If $B\le T$, then $Y\le T\le p-l/2<\eta_p$, so the score falls strictly at frame $k$. If $B>T$, then $Y>T-1/4>p-l/2-3/8$, and at frame $k+1$ the value $Y+h>p-l/2-3/8+4.15>p-l/2+1>\eta_p$, so the score rises strictly. Both outputs need only rational comparisons, and the work is that of section 3 with fixed precision. For $p=101$ and $k=3$ one may take $Y\in[213/2,1705/16]$ and $u=37/8$, so $T=1579/16<B$ and the reader certifies a strict rise at frame $4$, from $64^4L_{100}$ to $64^4L_{101}$.

## 6. What the program checks

`prime-cutoff-sign-readers.py` (python-flint 0.9.0) runs the quotient sieve for $z=64,1000,4153$ and compares every moment of degree at most 6 with direct prime sums. It applies the block expansion with $K=60$ at $z=4153$ and checks the bound on $\theta(4153)$. It counts the sieve row updates for $z=10^4,10^6,10^8$ against $z^{3/4}$. It encloses both scores at $z=4153$. It checks the bracket for $\eta_p$ for every prime $13\le p<200000$, the two analytic inequalities at $p=13$, and the reader at $p=101$. It prints `PASS 12 checks`.

First posted as three discussion comments on the book repository.
