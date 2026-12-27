# Three-gate distance between sieve multiples at large depth

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: "for all sufficiently large frame counts, the error term of the prime number theorem also gives a necessary odd modulus for which distinct records passing the divisibility check differ in at least three gates." The $512$-frame example in the same paragraph is replayed by [../replay/robin-single-gate-correction.py](../replay/robin-single-gate-correction.py).

## Setting

$C=e^\gamma$, $D(n)=\sigma(n)/n$, $R(n)=C\ln\ln n-D(n)$, $L_z=\operatorname{lcm}(1,\dots,z)$. A record of $t$ frames is an address $64^t\le h<2\cdot64^t$ with digits $0,\dots,63$. For $n>e^e$ write $Y=\ln n$, $y=\ln Y$ and $g(y)=y^{3/5}(\ln y)^{-1/5}$.

## 1. A necessary modulus

**Lemma 1.** There are constants $c>0$ and $n_0$ such that every $n\ge n_0$ with $R(n)\le0$ is divisible by $L_z$, where $z=\lfloor\exp(c\,g(y))\rfloor$.

*Proof.* The Vinogradov–Korobov form of the prime number theorem gives $\vartheta(x)=x+O\bigl(x\exp(-c_0g(\ln x))\bigr)$ (see, for example, D. R. Johnston and A. Yang, *J. Math. Anal. Appl.* 527 (2023), 127460, [doi:10.1016/j.jmaa.2023.127460](https://doi.org/10.1016/j.jmaa.2023.127460)). By partial summation, $\sum_{p\le x}1/p=\ln\ln x+M+O(\exp(-c_1g(\ln x)))$, and Mertens' product becomes $\prod_{p\le x}(1-1/p)^{-1}=e^\gamma\ln x\,(1+O(\exp(-c_1g(\ln x))))$ for some $0<c_1\le c_0$.

For any $m$, $D(m)<\prod_{p\mid m}p/(p-1)\le\prod_{p\le x}p/(p-1)$, where $x$ is the largest prime with $\vartheta(x)\le\ln m$: the product of the primes dividing $m$ is at most $m$, and replacing them by the smallest primes only increases the product. Then $\ln x\le\ln\ln m+O(\exp(-c_0g(\ln\ln m)))$, so, after decreasing $c_1$,
$$D(m)\le C\ln\ln m+O\bigl(\ln\ln m\,\exp(-c_1g(\ln\ln m))\bigr).\tag{1}$$

Now let $R(n)\le0$, so $D(n)\ge Cy$. Suppose some prime power $p^{a+1}\le z$ does not divide $n$, with $p^a\parallel n$. Then $D(pn)=D(n)(1+u)$ with $u=(1-1/p)/(p^{a+1}-1)\ge1/(2z)$, so $D(pn)-D(n)\ge Cy/(2z)$. On the other hand (1) for $m=pn$ and $\ln\ln(pn)\le y+\ln z/Y$ give $D(pn)-D(n)\le C\ln z/Y+O(y\exp(-c_1g(y)))$. With $c<c_1$ the lower bound $Cy\exp(-cg(y))/2$ exceeds both terms for large $n$, a contradiction. $\square$

Since $z$ increases with $n$, Lemma 1 applies at once to every $n=64^kh$ with $h$ of depth $t$, with $z_t$ computed at $y=\ln(t\ln64)$. So $M_t=\operatorname{odd}(L_{z_t})$ divides every address of depth $t$ that is non-positive or has a non-positive zero-gate descendant, for all large $t$.

## 2. The distance

**Theorem 2.** For all large $t$, two distinct multiples of $M_t$ among the addresses of depth $t$ differ in at least three digits.

*Proof.* Write $M=M_t$ and $z=z_t$; for large $t$, $z\ge63^2$ and $\ln z\ge16$.

*One digit.* The difference would be $\delta64^j$ with $1\le|\delta|\le63$. Since $M$ is odd and $M>63$, $M\nmid\delta64^j$.

*Two digits.* The difference is $\pm(\delta_164^{j_1}+\delta_264^{j_2})$ with $j_1>j_2$ and $1\le|\delta_i|\le63$. Since $\gcd(M,64)=1$, $M\mid d_164^L\pm d_2$ with $d_i=|\delta_i|$ and $1\le L<t$. For an odd prime $p\le63$, $v_p(M)=\lfloor\log_pz\rfloor>\log_p63\ge v_p(d_i)$. If $v_p(d_1)\ne v_p(d_2)$, then $v_p(d_164^L\pm d_2)=\min(v_p(d_1),v_p(d_2))<v_p(M)$, which is impossible. So $d_1$ and $d_2$ have the same odd part $d$; write $d_i=2^{\alpha_i}d$. Then $d_164^L\pm d_2=d\,2^{\alpha_2}(2^E\pm1)$ with $E=6L+\alpha_1-\alpha_2$ and $1\le E\le6t$. Hence $M/\gcd(M,d)$ divides $2^E\pm1$, and therefore $2^{2E}-1$.

Take an odd prime $p\le(\ln z)/4$ with $p\nmid d$, and $b=\lfloor\log_pz\rfloor$. Then $p^b\mid2^{2E}-1\mid2^{2E(p-1)}-1$. By lifting the exponent, $v_p(2^{(p-1)m}-1)=v_p(2^{p-1}-1)+v_p(m)$, so with $m=2E$,
$$v_p(E)\ln p\ge b\ln p-v_p(2^{p-1}-1)\ln p\ge(\ln z-\ln p)-(p-1)\ln2\ge\tfrac12\ln z,$$
the last step because $\ln p+(p-1)\ln2$ increases in $p$ and $\ln z\ge16$. There are $\gg\ln z/\ln\ln z$ such primes, since $d\le63$ excludes at most a bounded number. So
$$\ln E\ge\sum_pv_p(E)\ln p\gg\frac{(\ln z)^2}{\ln\ln z}\asymp\frac{y^{6/5}}{(\ln y)^{7/5}},$$
while $\ln E\le\ln(6t)=O(y)$. This is a contradiction for large $t$. $\square$

So within radius one of a received record there is at most one record passing the check, a single replaced gate can be corrected uniquely, and changing one or two gates of a passing record is always detected. A decoded integer must still be checked for its Robin margin.

## What the program checks

`sieve-gate-distance.py` uses only the Python standard library and runs in under a second. It checks the one-digit case for $M=65$; for $z=63^2+1$, all digit pairs and $L<25$, that unequal odd valuations at a prime $p\le63$ keep $p^{\lfloor\log_pz\rfloor}$ from dividing $d_164^L\pm d_2$; that equal valuations at all odd $p\le63$ mean equal odd parts; the factorization $d\,2^{\alpha_2}(2^E\pm1)$; the lifting-the-exponent identity for $p\le31$, $m<120$; the divisibility $2^{2E}-1\mid2^{2E(p-1)}-1$ on prime powers; and the inequality $\ln z-\ln p-(p-1)\ln2\ge\frac12\ln z$ for $p\le(\ln z)/4$ on a grid of $16\le\ln z\le400$ (the left side minus the right increases beyond). It prints `PASS 8 checks`.
