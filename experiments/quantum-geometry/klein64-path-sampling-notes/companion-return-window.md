# Companion returns under the Robin divisibility sieve

Supports one passage of section 39.11 of *Geometric Intuition for Quantum Computing*: "if one labeling keeps reading arithmetic zero gates, the other two read gates $21$ and $42$ at every frame; for the fixed odd modulus $M$ the frame numbers with $M\mid w(k)$ form the empty set or one residue class modulo $h=\operatorname{ord}_{3M}(64)$, which has $190\,192$ decimal and $631\,803$ binary digits; with a necessary modulus that grows with depth, for every fixed $A>0$ and all large $t$ the two companions pass the condition at no more than two depths altogether during the next $\lfloor t^A\rfloor$ zero gates".

## 1. Hit times for a fixed odd modulus

The companions append gate $21$ or $42$ at each frame: $w(k+1)=64w(k)+21e$ with $e=1$ or $2$. Then $3w(k+1)+e=64\,(3w(k)+e)$, so $3w(k)+e=64^k(3w(0)+e)$.

Let $M$ be odd. At a hit, $M\mid w(k)$, so $3w(k)+e\equiv e\pmod{3M}$. If $k_1<k_2$ are hits, then $64^{k_2-k_1}e\equiv e\pmod{3M}$, and since $e\in\{1,2\}$ is coprime to $3M$, $64^{k_2-k_1}\equiv1\pmod{3M}$. Conversely, if $k$ is a hit and $64^r\equiv1\pmod{3M}$, then $3w(k+r)+e\equiv3w(k)+e\pmod{3M}$, so $k+r$ is a hit. Hence the hit times are empty or exactly one residue class modulo $h=\operatorname{ord}_{3M}(64)$. In $h$ consecutive depths a companion hits at most once, and a companion that hits at all hits at both ends of some window of $h+1$ depths.

**Computing $h$ for $Q=106\cdot31^3$.** Here $M$ is the odd part of $\operatorname{lcm}(1,\dots,Q)$, so $3M=\prod_pp^{a_p}$ over the odd primes $p\le Q$, where $p^{a_p}$ is the largest power at most $Q$, with one more factor for $p=3$. For each $p^a$ start from $d=p^{a-1}(p-1)$ and, for every prime $r\mid d$, divide $d$ by $r$ as long as $64^{d/r}\equiv1\pmod{p^a}$. The result is the order modulo $p^a$; for example the order modulo $3^{14}$ is $3^{12}$. By the Chinese remainder theorem $h$ is the least common multiple of the 227,380 local orders. It has 631,803 binary and 190,192 decimal digits.

## 2. A modulus that grows with depth

**Theorem.** *Fix $A>0$. For all sufficiently large $t$, during the $\lfloor t^A\rfloor$ zero gates appended from frame $t$, each companion can pass the necessary divisibility condition at most once.*

**An unconditional upper bound for $D(n)=\sigma(n)/n$.** Write $y=\ln\ln n$ and $g(v)=v^{3/5}(\ln v)^{-1/5}$. Johnston and Yang prove $|\vartheta(x)-x|\le0.027\,x(\ln x)^{1.801}\exp(-0.1853\,g(\ln x))$ for $x\ge23$ (*Some explicit estimates for the error term in the prime number theorem*, J. Math. Anal. Appl. 527 (2023), Theorem 1.4, [doi:10.1016/j.jmaa.2023.127460](https://doi.org/10.1016/j.jmaa.2023.127460)). So $\vartheta(u)=u+O(ue^{-bg(\ln u)})$ for any $b<0.1853$. Partial summation with weight $1/(u\ln u)$ gives $\sum_{p\le u}1/p$ with a tail error bounded by $\int_u^\infty e^{-bg(\ln v)}\,dv/(v\ln v)$; substituting $s=\ln v$ and taking out half of the exponent at the lower end leaves a finite integral. Adding $\sum_p\sum_{j\ge2}1/(jp^j)$, whose tail is $O(1/u)$, and using Mertens' theorem for the constant gives
$$
\prod_{p\le u}\Bigl(1-\frac1p\Bigr)^{-1}=e^\gamma\ln u\,\bigl(1+O(e^{-b_1g(\ln u)})\bigr)
$$
for some $b_1>0$. If $n$ has $\ell$ distinct prime factors, then $D(n)<\prod_{p\mid n}(1-1/p)^{-1}$, and this is at most the same product over the first $\ell$ primes. Their product is at most $n$. Put $Y=\ln n$ and $u=Y(1+Be^{-bg(\ln Y)})$ with a large fixed $B$. Then $\vartheta(u)>Y$, so the first $\ell$ primes are at most $u$. After decreasing $b_1$,
$$
D(n)\le e^\gamma y+O\bigl(ye^{-b_1g(y)}\bigr).
$$

**A growing necessary modulus.** Suppose $n$ has Robin margin $R(n)=e^\gamma y-D(n)\le0$. Put $z'=\lfloor e^{cg(y)}\rfloor$ with $0<c<b_1$. If some prime power $p^{a+1}\le z'$ with $a=v_p(n)$ were missing, then
$$
D(pn)-D(n)=D(n)\,\frac{1-1/p}{p^{a+1}-1}\ge\frac{e^\gamma y}{2z'}.
$$
The upper bound at $pn$ and $\ln\ln(pn)-y\le(\ln z')/\ln n$ bound the same increment by $O\bigl((\ln z')/\ln n+ye^{-b_1g(y)}\bigr)=o(y/z')$, a contradiction for large $n$. So $\operatorname{lcm}(1,\dots,z')\mid n$. Every endpoint in the window satisfies $n\ge64^t$, and $g$ is eventually increasing. With $y_t=\ln(t\ln64)$ and $z=\lfloor e^{cg(y_t)}\rfloor$, the odd part $M_t$ of $\operatorname{lcm}(1,\dots,z)$ divides every endpoint with nonpositive margin. Zero gates do not change odd valuations, so $M_t$ already divides the current address of a companion that has a nonpositive descendant.

**The order grows faster than any power of $t$.** By section 1 two hits are at least $h_t=\operatorname{ord}_{3M_t}(64)$ frames apart. Let $x=(\ln z)/(3\ln64)$. For a prime $5\le p\le x$ put $a=\lfloor\log_pz\rfloor$, $d=\operatorname{ord}_p(64)$ and $b_p=v_p(64^d-1)$. Since $d\le p-1$, $p^{b_p}<64^p\le z^{1/3}$, while $p^a>z/p$. The lifting-the-exponent formula $v_p(64^{dm}-1)=b_p+v_p(m)$ for odd $p$ gives $v_p(h_t)\ge a-b_p$. So each such prime contributes at least $\tfrac23\ln z-\ln p\ge\tfrac12\ln z$ to $\ln h_t$ for large $z$. By the prime number theorem,
$$
\ln h_t\gg\frac{(\ln z)^2}{\ln\ln z}\gg\frac{(\ln t)^{6/5}}{(\ln\ln t)^{7/5}}.
$$
Hence $h_t>t^A$ for all large $t$, and each companion hits at most once in the window. $\square$

## 3. What the program checks

`companion-return-window.py` (plain Python 3) computes the 227,380 local orders and $h$ exactly and checks its binary and decimal lengths and the order modulo $3^{14}$. It compares the local order algorithm with brute force for all odd prime powers up to $30000$ below $60$, checks on five small moduli that the hit times of both companions form one residue class modulo $\operatorname{ord}_{3M}(64)$, and checks the lifting formula and $p^{b_p}<64^p$ for the primes $5\le p<60$. It prints `PASS 7 checks`.

First posted as two discussion comments on the book repository.
