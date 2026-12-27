# How far four sibling cells can lower their margins together

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: "take $S=\{1,8,57,26\}$, let $m(q)$ be the lowest Robin margin on the whole zero-gate ray from $q$, and $A_t=e^\gamma\ln(t\ln64)$. Choosing one $b$ within any given finite prefix, ... as $t\to\infty$, $A_t-\min_b\max_{s\in S}m(q_s)\sim(505856\,A_t/25725)^{1/4}$. The odd primes shared by the four gate differences fix the constant; the other small primes can be distributed to the four children by the Chinese remainder theorem."

## Setting

$C=e^\gamma$, $D(n)=\sigma(n)/n$, $R(n)=C\ln\ln n-D(n)$, $Y=t\ln64$, so $A_t=C\ln Y$. A parent $b$ of depth $t-1$ (inside a fixed prefix) has children $q_s=64b+s$ of depth $t$, so $64^t\le q_s<2\cdot64^t$. Put $H(q)=2D(\operatorname{odd}q)$ and $m(q)=\min_{k\ge0}R(64^kq)$. For a finite set $S$ of gates with $r=|S|$, define
$$K_p=\max_{a\in S}\prod_{s\in S,\ s\ne a}D\bigl(p^{v_p(s-a)}\bigr)\quad(p\text{ odd}),\qquad K=2^{r-1}\prod_{p\text{ odd}}K_p .$$
Only primes dividing some difference $s-a$ have $K_p>1$. For $S=\{1,8,57,26\}$ the differences are $7,56,25,49,18,31$. This gives $K_3=D(9)=13/9$ (gates $8,26$), $K_5=D(25)=31/25$ (gates $1,26$), $K_7=D(7)D(49)=456/343$ (attained at gate $8$ or $57$, against $D(7)^2=448/343$ at gate $1$) and $K_{31}=32/31$. Hence $K=8\cdot\frac{13}9\cdot\frac{31}{25}\cdot\frac{456}{343}\cdot\frac{32}{31}=\frac{505856}{25725}$.

Two classical estimates are used, both proved on the book page (the paragraph on replacing one gate, with $\theta(x)\sim x$ and Mertens' product theorem):

- (U) $N/\varphi(N)\le C\ln\ln N+o(1)$;
- (L) $D(\operatorname{lcm}(1,\dots,z))=(1+o(1))\,C\ln z$.

## 1. From margins to divisor ratios

Every endpoint $64^kq_s$ has $\ln\ln(64^kq_s)\ge\ln Y$ and $D(64^kq_s)\le H(q_s)$, so $m(q_s)\ge C\ln Y-H(q_s)$. At $k=\lceil2\log_{64}t\rceil$, $\ln\ln(64^kq_s)=\ln Y+O((\ln t)/t)$ and $D(64^kq_s)=H(q_s)(1-O(t^{-2}))$, so $m(q_s)\le C\ln Y-H(q_s)+O((\ln t)/t)$. Since $H=O(\ln Y)$,
$$A_t-\min_b\max_{s\in S}m(q_s)=\max_b\min_{s\in S}H(q_s)+o(1).$$

## 2. Upper bound

Fix $b$. For an odd prime $p$, let $a$ be a gate with the largest $v_p(q_a)$. For $s\ne a$, $q_s-q_a=s-a$. If $v_p(q_s)<v_p(q_a)$ then $v_p(s-a)=v_p(q_s)$, and if they are equal then $v_p(s-a)\ge v_p(q_s)$; in both cases $v_p(q_s)\le v_p(s-a)$. So the local factors of the gates other than $a$ multiply to at most $K_p$, and the factor of $a$ is less than $p/(p-1)$. With $N=2\operatorname{lcm}_s\operatorname{odd}(q_s)$,
$$\prod_{s\in S}H(q_s)=2^r\prod_s D(\operatorname{odd}q_s)\le2^r\prod_{p\mid N,\ p\text{ odd}}K_p\frac p{p-1}=K\,\frac N{\varphi(N)}.$$
Here $\ln N\le r(Y+1)$, so (U) gives $\prod_sH(q_s)\le(1+o(1))KC\ln Y$, and therefore $\min_sH(q_s)\le(KC\ln Y)^{1/r}(1+o(1))$ for every $b$.

## 3. A parent that attains it

Fix $0<c<1/2$ and let $z=cY$. For each odd $p\le z$ take the largest power $p^e\le z$.

- At a shared prime, give $p^e$ to a gate $a$ attaining $K_p$; for large $z$, $e$ exceeds every $v_p(s-a)$. Then the condition $64b+a\equiv p^e\pmod{p^{e+1}}$ forces $v_p(q_a)=e$ and $v_p(q_s)=v_p(s-a)$ for $s\ne a$, local product $D(p^e)K_p$.
- Take the remaining primes in increasing order and give each to the gate whose forced product is currently smallest, with the same congruence. The other gates are then prime to $p$, since $p\nmid s-a$.

These are compatible congruences on $b$ (since $64$ is invertible). Since $p^{e+1}\le pz$, the modulus has logarithm at most $\pi(z)\ln z+\theta(z)=(2c+o(1))Y$. A fixed prefix leaves an interval of parents of logarithmic length $Y-O(1)$, so a valid $b$ exists at every large depth.

By (L) the forced factors multiply to $2^r\cdot\frac12D(\operatorname{lcm}(1,\dots,\lfloor z\rfloor))\prod_pK_p=(1+o(1))KC\ln Y$, since $\ln z\sim\ln Y$; primes above $z$ only increase $H$.

They are also balanced. The increments $\ln D(p^e)$ tend to $0$ and their sum diverges. Given $\eta>0$, choose a cutoff after which every increment is below $\eta$. The forced values before the cutoff are bounded. A gate that receives a prime after the cutoff is the lowest at that moment, and the others only grow afterwards, so it ends within $\eta$ of the final lowest. If some gate received none, its value would stay at its bounded value $V$ from the cutoff, and every other gate would end below $V+\eta$; the total would stay bounded, which fails for large $z$ because the sum diverges. So for large $z$ every gate receives a prime after the cutoff, and all four forced logarithms end within $\eta$ of each other. Then $\min_sH(q_s)\ge e^{-\eta}(\prod_s\text{forced})^{1/r}$, and $\min_sH(q_s)\ge(KC\ln Y)^{1/r}(1-o(1))$.

With §1 and $r=4$,
$$A_t-\min_b\max_{s\in S}m(q_s)\sim\bigl(KC\ln Y\bigr)^{1/4}=\Bigl(\frac{505856}{25725}A_t\Bigr)^{1/4}.\qquad\square$$

## What the program checks

`sibling-gate-margins.py` uses only the Python standard library and runs in under a second. It finds the shared primes $3,5,7,31$, computes $K_p=13/9,31/25,456/343,32/31$ and $K=505856/25725$. It checks $\prod_sH(q_s)\le KN/\varphi(N)$ exactly on $480$ parents, including parents with high valuations at the shared primes, and the valuation step of §2. It builds the parent of §3 for $z=1000$ by the Chinese remainder theorem, confirms that its local factors at all odd $p\le1000$ are exactly the forced ones, that their product is $D(\operatorname{odd}\operatorname{lcm}(1,\dots,1000))\prod K_p$, and that the four factors are within $10\%$ of each other. It prints `PASS 9 checks`.
