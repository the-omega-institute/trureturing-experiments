# Score steps of the endpoints $64^kL_z$ at prime powers

Supports three passages of section 22.4 of *Geometric Intuition for Quantum Computing*:

- "for a fixed number $k$ of zero frames, each higher power $p^a$ ($a\ge2$) of an odd prime makes $S$ rise strictly and $R$ fall strictly";
- "if the cutoff first meets a prime $p\ge13$, $S$ rises strictly exactly when $Y(Y^{1/p}-1)>\ln p$; the left side increases with $k$; for example $K(97)=2$, and in that frame $S$ and $R$ both rise";
- "$\limsup_{p\to\infty}\ln(1+K(p))/\ln p=\Theta$, the supremum of the real parts of the nontrivial zeros".

## 1. Definitions

$C=e^\gamma$, $h=\ln64$, $D(n)=\sigma(n)/n$, $L_x=\operatorname{lcm}(1,\dots,x)$, $\psi(x)=\ln L_x$. For $N>1$ put $R(N)=C\ln\ln N-D(N)$ and $S(N)=\ln\bigl(D(N)/(C\ln\ln N)\bigr)$. All logarithms are natural.

Let $N$ be an integer and $p$ a prime with $p^{a-1}\parallel N$. Then $D(pN)=(1+b)D(N)$ with
$$
b=\frac{D(p^a)}{D(p^{a-1})}-1=\frac{1-1/p}{p^a-1}.
$$
Write $Y=\ln N$ and $A=\ln(1+\ln p/Y)$. Then $\ln(pN)=Y+\ln p=Ye^A$, so $\ln\ln(pN)=\ln Y+A$. Hence
$$
S(pN)-S(N)=\ln(1+b)-\ln\Bigl(1+\frac{A}{\ln Y}\Bigr),\qquad R(pN)-R(N)=CA-bD(N).
$$
So $S(pN)>S(N)$ if and only if $b\ln Y>A$, and $R(pN)<R(N)$ if and only if $bD(N)>CA$.

## 2. Proper powers of odd primes

**Theorem 1.** *Let $p$ be an odd prime, $a\ge2$, $z=p^a$, $x=z-1$, $k\ge0$, $N=64^kL_x$. Then $S(pN)>S(N)$ and $R(pN)<R(N)$. Here $pN=64^kL_z$.*

The smallest case $z=9$ is the step $840\to2520$; inside Robin's range $N>5040$ it occurs for $k\ge1$. All other steps start at $z=25$, where $L_{24}>5040$ already for $k=0$.

**Reduction to $k=0$.** Since $p^{a-1}\parallel L_x$, $b=(1-1/p)/x$ does not depend on $k$. Increasing $k$ increases $Y$ and $D(N)$ and decreases $A$. Both conditions of section 1 become easier, so it suffices to take $k=0$. We use $A<\ln p/Y$ and $C<1.8$; indeed $\gamma<H_{100}-\ln100<0.583$ and $e^{0.583}<1.8$.

**Large cutoffs, $x\ge10^4$.** Put
$$
F(x)=\frac{x!\,\lfloor x/30\rfloor!}{\lfloor x/2\rfloor!\,\lfloor x/3\rfloor!\,\lfloor x/5\rfloor!}.
$$
For an integer $n$ the weight $f(n)=n-\lfloor n/2\rfloor-\lfloor n/3\rfloor-\lfloor n/5\rfloor+\lfloor n/30\rfloor$ has period $30$ and takes only the values $0,1$ on $0\le n<30$. By Legendre's formula $v_q(F(x))=\sum_{i\ge1}f(\lfloor x/q^i\rfloor)$, and the terms with $q^i>x$ vanish. So $v_q(F(x))\le v_q(L_x)$ for every prime $q$, and $F(x)\mid L_x$.

For an integer $n\ge1$ and real $v\in[n,n+1)$, the bounds $n\ln n-n+1\le\ln n!\le(n+\tfrac12)\ln n-n+1$ give $|\ln n!-(v\ln v-v)|\le1+\ln v$. The main terms of the five factorials cancel in $x\ln x$ and in $x$, since $1-\tfrac12-\tfrac13-\tfrac15+\tfrac1{30}=0$. Hence
$$
Y=\psi(x)\ge\ln F(x)\ge c\,x-5(1+\ln x),\qquad c=\frac{\ln2}2+\frac{\ln3}3+\frac{\ln5}5-\frac{\ln30}{30}>0.921 .
$$
At $x=10^4$ we have $(c-0.91)x>5(1+\ln x)$, and the left side grows faster than the right. So $Y>0.91x$. Since also $0.91\ln(0.91x)>0.90\ln(x+1)$ for $x\ge10^4$, we get $Y\ln Y>0.90\,x\ln z$. Every $n\le x$ divides $L_x$, so $D(N)\ge H_x>\ln z$.

With $\ln p=(\ln z)/a$ the first condition $b\ln Y>A$ follows from $0.90\,a(1-1/p)>1$, which holds for all $a\ge2$, $p\ge3$. The second condition $bD(N)>CA$ follows from $0.91\,a(1-1/p)>1.8$. For $a\ge3$ the left side is at least $0.91\cdot3\cdot\tfrac23=1.82$. For $a=2$ and $x\ge10^4$ we have $p\ge101$, and $0.91\cdot2\cdot\tfrac{100}{101}>1.8$.

**Small cutoffs, $z\le10^4$.** Start from $L=1$ and run $z=2,\dots,10^4$. Put $p=\operatorname{lcm}(L,z)/L$. If $p>1$, check the row if needed and then replace $L$ by $pL$. Exactly 38 rows have $z\ge25$, $p$ odd and $p<z$. Write $\ell(n)$ for the number of binary digits of $n$ and put
$$
B=\tfrac{69}{100}\bigl(\ell(L)-1\bigr),\qquad U=\tfrac{7}{40}\,\ell(p^4),\qquad V=\tfrac{69}{100}\bigl(\ell(\lfloor B\rfloor)-1\bigr).
$$
Since $0.69<\ln2<0.70$, we have $Y>B$, $\ln p<U$ and $\ln Y>V$, so $A<U/B$. The first condition follows from $bBV/U>1$ and the second from $bD(N)B/U>1.8$. Over the 38 rows the two exact rational minima are $25392/21875$ and $6856704/3108875$, both at $z=25$.

**The case $z=9$.** Here $N=840$, $b=1/12$, $D(840)=24/7$, $Y>6.73$, $\ln Y>1.90$ and $u=\ln3/Y<0.164$. The alternating bound gives $A<u-u^2/2+u^3/3<0.153$. So $b\ln Y>1.90/12>0.153>A$ and $bD=2/7>1.8\cdot0.153>CA$. $\square$

## 3. The first rising frame at a new prime

**Theorem 2.** *Let $p\ge13$ be a prime, $k\ge0$, $N=64^kL_{p-1}$, so that $pN=64^kL_p$ and both exceed $5040$. Put $Y=\psi(p-1)+kh$. Then $S(pN)>S(N)$ if and only if $Y(Y^{1/p}-1)>\ln p$. Let $\eta_p$ be the root of $Y(Y^{1/p}-1)=\ln p$. Then $p-\ln p<\eta_p<p$, and the first frame with $S(pN)>S(N)$ is*
$$
K(p)=\max\Bigl(0,\ 1+\Bigl\lfloor\frac{\eta_p-\psi(p-1)}{h}\Bigr\rfloor\Bigr)=\frac{(p-\psi(p-1))_+}{h}+O(\ln p).
$$

**Proof.** Here $p\nmid N$, so $b=1/p$, and the criterion of section 1 reads $A<(\ln Y)/p$, that is $1+\ln p/Y<Y^{1/p}$. This is the stated inequality. Its left side $Y(Y^{1/p}-1)$ is strictly increasing for $Y>1$. At $Y=p-\ln p$ we have $\ln(1+\ln p/Y)>\ln p/p>\ln Y/p$, using $\ln(1+u)>u/(1+u)$. At $Y=p$ we have $\ln(1+\ln p/p)<\ln p/p=\ln Y/p$. This places $\eta_p$. The first $k$ with $\psi(p-1)+kh>\eta_p$ is the displayed value: if $\eta_p-\psi(p-1)$ is a multiple of $h$, that frame has equality and the strict rise comes one frame later. The last form follows from $\eta_p=p+O(\ln p)$. $\square$

**Example.** For $p=97$ the program encloses $10^8(S(pN)-S(N))$ in $(-19759,-19758)$ at $k=1$ and in $(32941,32942)$ at $k=2$. So $K(97)=2$. At $k=2$ also $10^8(R(pN)-R(N))\in(27668,27669)$, so $R$ rises as well. Here $D(64^2L_{96})=218632148870780935471104000/27773350472565787058607521$.

## 4. The growth exponent

**Theorem 3.** *Let $\Theta$ be the supremum of $\operatorname{Re}\rho$ over the nontrivial zeros $\rho$ of $\zeta$. Then, with $p$ running over the primes,*
$$
\limsup_{p\to\infty}\frac{\ln(1+K(p))}{\ln p}=\Theta .
$$

**Upper bound.** The truncated explicit formula for $\psi$ with height $T=x$ and $\sum_{|\operatorname{Im}\rho|\le T}1/|\rho|=O(\ln^2T)$ give $\psi(x)-x=O(x^\Theta\ln^2x)$ (Davenport, *Multiplicative Number Theory*, Chapter 17). By Theorem 2, $K(p)=O(p^\Theta\ln^2p)$.

**Lower bound $1/2$.** By Littlewood's oscillation theorem $\psi(x)-x=\Omega_-(\sqrt x\ln\ln\ln x)$ (Montgomery and Vaughan, *Multiplicative Number Theory I*, Chapter 15). For such $x$ let $p$ be the next prime after $x$. No prime lies in $(x,p-1]$, so $\psi(p-1)-\psi(x)\le\psi(p-1)-\theta(p-1)=O(\sqrt p)$. Hence $p-\psi(p-1)\ge x-\psi(x)-O(\sqrt p)$, and since $p\sim x$, Theorem 2 gives $K(p)\gg\sqrt p\ln\ln\ln p$ for infinitely many $p$.

**Lower bound $\Theta$.** Suppose $1/2<\alpha<\Theta$ and $K(p)=O(p^\alpha)$ for all large primes. By Theorem 2, $\psi(p-1)\ge p-O(p^\alpha)$. For large real $x$ let $p$ be the next prime, so $x<p\le2x$, and as above $\psi(x)\ge\psi(p-1)-O(\sqrt p)\ge x-O(x^\alpha)$. Choose $C_1$ with $g(x)=\psi(x)-x+C_1x^\alpha\ge0$ for all $x\ge1$. For $\operatorname{Re}s>1$,
$$
\int_1^\infty g(x)\,x^{-s-1}\,dx=-\frac{\zeta'(s)}{s\,\zeta(s)}-\frac1{s-1}+\frac{C_1}{s-\alpha}.
$$
The right side is analytic on the real half-line $s>\alpha$: $\zeta$ has no zeros on $(0,1)$ and the poles at $s=1$ cancel. By Landau's theorem a Mellin integral of a nonnegative function has a singularity at the real point of its abscissa of convergence (Montgomery and Vaughan, Chapter 15). So the integral converges and is analytic for $\operatorname{Re}s>\alpha$. A zero $\rho$ with $\operatorname{Re}\rho>\alpha$ would be a pole of the right side, a contradiction. $\square$

Under the Riemann hypothesis, which the book cites as a frozen Lean theorem, $\Theta=1/2$, so the growth exponent is $1/2$.

## 5. What the program checks

`prime-power-score-steps.py` (python-flint 0.9.0) checks the Legendre weight, the constant $c$, the two inequalities at $x=10^4$ with their monotonicity, and $C<1.8$. It replays the 38 rows with exact rationals and confirms both minima at $z=25$, and checks the case $z=9$. For every prime $13\le p<400$ it finds $\eta_p$ by interval bisection, confirms $p-\ln p<\eta_p<p$, and compares the formula for $K(p)$ with the first rising frame found directly. It encloses the two score steps and the margin step for $p=97$ and checks the quoted value of $D(64^2L_{96})$. It prints `PASS 18 checks`.

First posted as two discussion comments on the book repository.
