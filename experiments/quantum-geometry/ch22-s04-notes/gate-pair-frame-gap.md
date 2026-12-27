# The frame gap between the rays of gates 1 and 63

Supports a paragraph of section 22.4 of *Geometric Intuition for Quantum Computing*: "both searches halt", "$T_\pm(r)\le S_\pm(r)\le T_\pm(r+2)$", "under the weight $1/t$ the extra zero frames of gate $1$ have a strictly positive limiting mean, at least $0.05014712$ from the first six powers of odd primes below $5000$", and "every endpoint examined is $1$ modulo $3$ and has a strictly positive margin". The program is [gate-pair-frame-gap.py](gate-pair-frame-gap.py) (python-flint 0.9.0, about fifteen seconds). The first depths $T_+(1)=69$ and $T_-(1)=7038$ are replayed by `../replay/robin-hurwitz-products.py`.

## 1. The two parent integers and the first lowest frame

Write $C=e^\gamma$, $D(n)=\sigma(n)/n$ and $R(n)=C\ln\ln n-D(n)$. For $3\mid t$, repeating gate $1$ or gate $63$ for $t$ frames gives the odd parents
$$
A_t=\frac{64^{t+1}-1}{63},\qquad B_t=2^{6t+1}-1 .
$$
Both are $1$ modulo $3$, because $64\equiv1$ and $3\mid t$, and appending zero frames multiplies by $64\equiv1$. For an odd $q$ with $x=\log_{64}q$, the ray $n_k=64^kq$ has $D(n_k)=(2-2^{-6k})D(q)$. So
$$
R(n_{k+1})-R(n_k)=C\ln\Bigl(1+\frac1{x+k}\Bigr)-\frac{63D(q)}{64^{k+1}} .
$$
The ratio of the second term to the first drops by a factor of more than $32$ at each step, so $R$ falls and then rises. The first lowest frame $J$ is the least $k$ at which the second term is at most the first. From $1/(x+k+1)\le\ln(1+1/(x+k))\le1/(x+k)$ and $J=O(\log t)$, which holds because $D(q)=O(\ln\ln q)$,
$$
J=\Bigl\lceil\varphi_t+y(q)+\varepsilon\Bigr\rceil,\qquad \varphi_t=\log_{64}t+\log_{64}\frac{63}{64C},\quad y(q)=\log_{64}D(q),\quad|\varepsilon|=O\Bigl(\frac{\ln t}t\Bigr). \tag{1}
$$
Here $x=t+O(1)$ for both parents. Write $J_1(t),J_{63}(t)$ for the two rays and $G_t=J_1(t)-J_{63}(t)$. Since $\lceil a\rceil-\lceil b\rceil>a-b-1$,
$$
G_t\ge y(A_t)-y(B_t)-1-o(1),\qquad -G_t\ge y(B_t)-y(A_t)-1-o(1). \tag{2}
$$

## 2. Both searches halt

For each depth the rational candidate algorithm of the book returns sets $I_1,I_{63}$ of diameter at most one that contain $J_1(t)$ and $J_{63}(t)$. The forward search stops at the first $3\mid t$ with $\min I_1-\max I_{63}\ge r$. A true gap $G_t\ge r+2$ forces this, and the test implies $G_t\ge r$. So $T_+(r)\le S_+(r)\le T_+(r+2)$ once $T_+(r+2)$ exists, and the same holds for the reverse search. By (2) it is enough to make $D(A_t)/D(B_t)$, and separately $D(B_t)/D(A_t)$, as large as we like along multiples of $3$. Both constructions use only Dirichlet's theorem on primes in progressions with the divergence of $\sum1/p$ over each invertible class.

**Gate 1 later.** Let $\mathcal P_y$ be the primes $5\le p\le y$ with $p\equiv2\pmod3$, and $M$ the least common multiple of their orders of $64$. Each order divides $p-1$, so $3\nmid M$. Take a prime $\ell\equiv-1\pmod{6M}$ with $\ell\equiv11\pmod{18}$; the two conditions agree modulo $6$, and the class is invertible modulo $18M$. Put $t=(5\ell-1)/6$. Then $3\mid t$ and $M\mid t+1$, so every $p\in\mathcal P_y$ divides $A_t$ and $D(A_t)\ge\prod_{p\in\mathcal P_y}(1+1/p)\to\infty$ as $y\to\infty$. Also $B_t=2^{5\ell}-1=31\cdot F$ with $F=(32^\ell-1)/31\equiv\ell\pmod{31}$, so $\gcd(F,31)=1$ for $\ell>31$. Modulo every prime factor of $F$ the number $32$ has order $\ell$, so these primes are $1$ modulo $\ell$, and there are at most $5\ell$ of them. Hence $\ln D(F)\le\sum1/(p-1)\le5\ell/\ell^2\to0$ and $D(B_t)\to32/31$.

**Gate 63 later.** Let $\mathcal Q_y$ be the primes $p\le y$ with $p\equiv23\pmod{24}$. Then $2$ is a quadratic residue, so $\operatorname{ord}_p2$ divides $(p-1)/2$, which is odd and prime to $3$. Let $M$ be the least common multiple of these orders, so $\gcd(M,6)=1$. Take a prime $\ell$ with $6\ell\equiv1\pmod M$ and $\ell\equiv2\pmod3$, and put $t=5\ell-1$. Then $3\mid t$ and $M\mid6t+1=5(6\ell-1)$, so every $p\in\mathcal Q_y$ divides $B_t$ and $D(B_t)\to\infty$. Also $A_t=\frac{64^5-1}{63}\cdot\frac{64^{5\ell}-1}{64^5-1}$. The second factor is $\ell$ modulo every prime factor of $64^5-1$, so for large $\ell$ it is prime to $64^5-1$; its prime factors are then $1$ modulo $\ell$ and number at most $30\ell$, so $D(A_t)\to D((64^5-1)/63)$.

The program checks both constructions for $y=60$ and for the primes $23\pmod{24}$ below $200$.

## 3. The logarithmic mean

Sample $t=3s$ with weight $1/s$, $1\le s\le X$, normalized by $\sum_{s\le X}1/s$. For an odd prime $p$ and $j\ge1$ let $o=\operatorname{ord}_{p^j}2$ and $a=\operatorname{ord}_{63p^j}2$. Then
$$
p^j\mid A_{3s}\iff a\mid18s+6,\qquad p^j\mid B_{3s}\iff o\mid18s+1 .
$$
For $p\ne3,7$ this is clear. For $p=3$ or $7$ the extra factors $9$ and $7$ of $63$ divide $2^{18s+6}-1$ anyway. With $g=\gcd(18,a)$ the two classes have densities
$$
u_{p,j}=\mathbf 1_{g\mid6}\,\frac ga,\qquad v_{p,j}=\mathbf 1_{\gcd(o,18)=1}\,\frac1o .
$$
Let $c_{p,j}=\ln\frac{p^{j+1}-1}{p(p^j-1)}$, so $\ln D(q)=\sum_{p^j\mid q}c_{p,j}$ for odd $q$, and put
$$
\mathbb EY=\frac1{\ln64}\sum_{p,j}c_{p,j}\,(u_{p,j}-v_{p,j}).
$$
**Claim.** The logarithmic mean of $G_{3s}$ tends to $\mathbb EY$.

*Truncation.* Let $Y_\Pi(s)$ be the same sum over a finite set $\Pi$ of prime powers, with indicators instead of densities. It is periodic in $s$. Since $c_{p,j}\le2p^{-j}$, $\sum_jc_{p,j}\le4/p$, and both densities are at most $18/\operatorname{ord}_p2$ with $\operatorname{ord}_p2\ge\log_2(p+1)$, the excluded densities sum to a quantity $\tau(\Pi)$ that tends to $0$. Counting $s\le X$ in a class costs at most one extra $s$ per prime power. The primes that can occur divide some $2^d-1$ with $d\le18X+6$, so there are at most $(18X+6)^2$ of them, and their $\sum1/p$ is $O(\ln\ln X)$. Hence the uniform mean of $|y(A_{3s})-y(B_{3s})-Y_\Pi(s)|$ is at most $\tau(\Pi)+o(1)$, and partial summation carries this to the logarithmic mean.

*Phase.* Under the weight $1/s$ the pair $(s\bmod P,\ \{\log_{64}3s\})$ is equidistributed on $\mathbb Z/P\times[0,1)$, for every period $P$: sum over $s\in[64^n,64^{n+1})$ and compare with $\int dx/x$. So $\{\varphi_{3s}\}$ is uniform and independent of $Y_\Pi$. For uniform $U$, $\mathbb E(\lceil U+a\rceil-\lceil U+b\rceil)=a-b$, and the difference takes the values $\lfloor a-b\rfloor,\lceil a-b\rceil$ with linear weights.

*Comparison.* Off the set where the truncation error exceeds $\eta$ or $\varphi+y$ lies within $\eta+|\varepsilon|$ of an integer, $G_{3s}$ equals the truncated difference of ceilings. Everywhere the two differ by at most the truncation error plus $2+o(1)$. The exceptional set has logarithmic density at most $\tau(\Pi)/\eta+4\eta+o(1)$. With $\eta=\sqrt{\tau(\Pi)}$ the means differ by $O(\sqrt{\tau(\Pi)})+o(1)$. The truncated means tend to $\mathbb EY_\Pi$, which tends to $\mathbb EY$. $\square$

*Sign and size.* Every term is nonnegative. For $p\nmid63$ with $v_{p,j}>0$ we have $\gcd(o,6)=1$ and $a=\operatorname{lcm}(6,o)=6o$, so $u_{p,j}=6/(6o)=v_{p,j}$. For $p=3,7$ the order $o$ is divisible by $2$ or $3$, so $v_{p,j}=0$. The term $p=5$, $j=1$ is positive. So every partial sum is a lower bound. The program sums $p\le5000$, $j\le6$ with exact orders and $160$-bit logarithms and gets $0.0501471279273\ldots$

## 4. Positive margins

Every endpoint is $64^kA_t$ or $64^kB_t$ with $3\mid t$, so it is at least $A_3=266305>5040$. Under the Riemann hypothesis, $\sigma(n)<e^\gamma n\ln\ln n$ for every $n>5040$ (G. Robin, *Grandes valeurs de la fonction somme des diviseurs et hypothèse de Riemann*, J. Math. Pures Appl. 63 (1984) 187–213). The book takes the Riemann hypothesis from the frozen theorem `D5.S3.Zeros.GRH.riemannHypothesis`. So every margin is strictly positive.

## 5. What the program checks

`gate-pair-frame-gap.py` checks the two divisibility tests and their densities by brute force for small prime powers, the sign of every term, the partial sum $(0.05014712792730,0.05014712792732)$, both constructions for small $y$, and the residues modulo $3$. It prints `PASS 7 checks`.

First posted as discussion comments on the book repository.
