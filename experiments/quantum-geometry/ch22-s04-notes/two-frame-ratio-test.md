# A two-frame test whose frame gap depends only on the address

Supports section 22.4 of *Geometric Intuition for Quantum Computing*, the paragraph "if the two readings may be several zero gates apart": the integer $k$ chosen one to three frames above $Y(Y^{1/(2^{e+1}-1)}-1)/\ln64$, the strict fall of the ratio of divisor ratio to Robin ruler, the double-descent certificate, the polynomial-time trial division, and the example $5042$.

## 1. Definitions

Let $m>5040$, $C=e^\gamma$, $h=\ln64$, $Y=\ln m$, $e=v_2(m)$, $\alpha=1/(2^{e+1}-1)$, $D=\sigma(m)/m$, $L=C\ln Y$ and $b$ the number of binary digits of $m$. For an integer $k\ge1$ put $\Delta D=\sigma(64^km)/(64^km)-D$ and $\Delta L=C\ln\ln(64^km)-L$. Write $m=2^eo$ with $o$ odd. Since $\sigma(2^ao)/(2^ao)=(2-2^{-a})\sigma(o)/o$,
$$
\Delta D=D\,\alpha\,(1-64^{-k}),\qquad \Delta L=C\ln(1+kh/Y).
$$

## 2. Theorem

Let $x=(Y/h)(Y^\alpha-1)$ and let $k$ be an integer with $x+1\le k\le x+3$.

1. $(D+\Delta D)/(L+\Delta L)<D/L$: the ratio of divisor ratio to ruler strictly falls from $m$ to $64^km$.
2. If moreover the absolute margin falls, $R(64^km)<R(m)$, then $R(m)<0$ and $R(64^km)<0$.
3. Such a $k$ can be found with rational interval arithmetic in time polynomial in $b$, and $k\le b^2+2$.

*Proof.* (1) $\ln(1+kh/Y)$ increases in $k$ and equals $\alpha\ln Y$ at $k=x$. So $k>x$ gives $\Delta L>\alpha L$. Since $\Delta D<\alpha D$, we get $\Delta D\cdot L<\alpha DL<D\cdot\Delta L$, which is the claim.

(2) $R(64^km)<R(m)$ means $\Delta L<\Delta D$. With (1), $1<\Delta D/\Delta L<D/L$, so $D>L$, that is $R(m)<0$, and $R(64^km)<R(m)<0$.

(3) Put $g(z)=\ln(1+zh/Y)-\alpha\ln Y$, increasing with $g(x)=0$. Since $\alpha\le1$, $x<Y^2/h$, and $Y<b\ln2$ gives $x<b^2\ln2/6<b^2$. On $[0,b^2]$, $g'(z)=h/(Y+zh)>1/(2b^2)$ because $b^2h>Y$. So $\lvert g(z)\rvert\ge\lvert z-x\rvert/(2b^2)$. Bisect over the integers of $[0,b^2]$, deciding the sign of $g$ at each midpoint with an interval of width at most $1/(16b^2)$; $g(0)<0$ and $g(b^2)>0$. If an interval contains 0, the midpoint $c$ satisfies $\lvert c-x\rvert\le1/8$, and $k=c+2$ works. Otherwise the bisection ends with integers $c<x<c+1$, and $k=c+2$ works. Every step uses $O(\log b)$ comparisons of logarithms of $b$-bit numbers. $\square$

Robin's theorem (G. Robin, "Grandes valeurs de la fonction somme des diviseurs et hypothèse de Riemann", J. Math. Pures Appl. 63 (1984), Théorème 1; original not checked) states that RH implies $\sigma(n)/n<e^\gamma\ln\ln n$ for every $n>5040$. RH is supplied by the frozen Lean theorem `D5.S3.Zeros.GRH.riemannHypothesis`. Hence every $R(n)$ with $n>5040$ is positive, and the test of part 2 never issues a negative certificate.

## 3. Trial division

The test needs rational bounds on $D(o)$. Let $B=b\lceil\sqrt b\rceil$. Divide $o$ by the odd numbers up to $B$ (stopping early once the square of the trial divisor exceeds the remaining cofactor), stripping each prime completely, and let $P$ be the product of the local factors $\sigma(p^a)/p^a$ found. Let $u$ be the remaining cofactor.

- If $u=1$, then $D(o)=P$.
- If the loop stopped because the trial divisor squared exceeded $u>1$, then $u$ is prime and $D(o)=P(1+1/u)$.
- Otherwise every prime factor of $u$ exceeds $B$. Each prime power $p^a\parallel u$ contributes less than $p/(p-1)\le1+1/B$. If $u$ has $J'$ distinct prime factors, each at least $B+1>2^{\lfloor\log_2B\rfloor}$, then $2^{J'\lfloor\log_2B\rfloor}<u<2^{\lfloor\log_2u\rfloor+1}$, so $J'\le J=\lfloor\lfloor\log_2u\rfloor/\lfloor\log_2B\rfloor\rfloor$. Hence
$$
P(1+1/u)\le D(o)\le P(1+1/B)^J .
$$

There are $O(b^{3/2})$ trial divisors of $b$-bit numbers, and all bounds are rationals of polynomially many bits. With $k\le b^2+2$, the whole test of one address takes time polynomial in $b$. This bounds the work per address only, not the search for a first witness.

## 4. Example

For $m=5042=2\cdot2521$, $e=1$ and $\alpha=1/3$, and the rule selects $k=4$. The absolute margin rises from $m$ to $64^4m$, so no certificate is issued. The replay `replay/robin-two-frame-test.py 5042` prints the same frame.

## 5. What the program checks

`two-frame-ratio-test.py` (python-flint 0.9.0) implements the frame choice of part 3 and runs it on every $m$ with $5040<m\le30000$. It checks $x+1\le k\le x+3$, $x<b^2$, the strict fall of $D/L$ by direct Arb evaluation, and that no absolute double descent occurs. It checks the enclosure of section 3 on all odd numbers from 3 to 19999 and on 300 products of small prime powers with two random primes of 40, 80 or 160 bits, whose divisor ratio is known from the construction. It then reruns the example and prints `PASS 5 checks`.

First posted as discussion comments on the book repository.
