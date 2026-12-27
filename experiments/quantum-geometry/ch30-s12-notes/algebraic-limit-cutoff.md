# Rational and algebraic limits leave the abstention zone

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph on streams that cycle through ordered slots. It says that this infinite conclusion has a finite certificate: when the digits are eventually periodic the normalized limit $u=1+\sum_{i\ge1}d_i64^{-i}$ is rational, and the gap from $\log_{64}u$ to the possible phases lists every undecided length; when $u$ is a given real algebraic number, a lower bound for a linear form in logarithms gives an effective cutoff.

## The abstention condition

The rational endpoint reader of §22.4 reads the complete ordered address $q_t=u_t64^t$ of depth $t$, with $M=64^j<6t\le64M$. By [lcm-endpoint-prefix-reader.md](../ch22-s04-notes/lcm-endpoint-prefix-reader.md), §2, it can abstain only if $|t-f_M(u_t)|\le E_t=\frac{128\cdot6t\,(100(6t+1)^2+1)}{63\cdot8^t}$, where $f_M(v)=\frac{128M}{63v}-\log_{64}v$. Replacing $u_t$ by the limit $u$ (with $0\le u-u_t\le64^{-t}$ and $|f_M'|<6at+1$, $a=128/63$) and using $100(6t+1)^2+1\le4901t^2$, an abstention at depth $t$ implies
$$|t+b-\alpha M|\le10^5\,t^3\,8^{-t},\qquad\alpha=\frac{128}{63u},\quad b=\log_{64}u .\tag{1}$$
The bound rests on explicit prime estimates under the Riemann hypothesis, which the book takes from the frozen theorem `D5.S3.Zeros.GRH.riemannHypothesis`.

## Theorem 1 (rational $u$)

If $u$ is rational, there is a computable $T(u)$ such that the reader answers at every depth $t\ge T(u)$.

*Proof.* Since $\alpha$ is rational with denominator $q$, the residues $\alpha64^j\bmod1$ lie in the finite set $\{0,1/q,\dots,(q-1)/q\}$, and they can be enumerated until the first repetition. If $1<u<2$ then $b$ is irrational: if $\log_{64}u=m/n$ then $u^n=2^{6m}$, so the rational $u$ would be a power of $2$. So the circle distance $\delta$ from $b$ to the finite orbit is positive; refining a rational enclosure of $\ln u/\ln64$ gives a rational lower bound for $\delta$. If $u=1$ then $b=0$ and $t-\alpha M=(63t-128M)/63$, which is not $0$ because $7\nmid128M$, so $\delta\ge1/63$. If $u=2$ then $b=1/6$ and $t+b-\alpha M=(378t+63-384M)/378$, which is $\equiv3\pmod6$ in the numerator, so $\delta\ge1/378$. In all cases (1) fails once $10^5t^38^{-t}<\delta$. A base-$64$ fraction with two expansions has one $u$, so the same cutoff applies to both. $\square$

*Example.* The stream $21,21,\ldots$ has $u=4/3$, $\alpha=32/21$ and $\alpha64^j\equiv11/21\pmod1$ for every $j$ (as $64\equiv1\pmod{21}$). With $b\in(0.069,0.070)$ the gap is $\delta\in(0.45,0.46)$, so there is no abstention from depth $10$ on.

## Theorem 2 (irrational algebraic $u$)

If $u\in[1,2]$ is an irrational algebraic number of degree $D$, there is an effectively computable $T(u)$ such that the reader answers at every depth $t\ge T(u)$. So a stream with infinitely many abstentions has a transcendental limit.

*Proof.* Put $\beta=\alpha M-t$ and $\Lambda=\beta\ln64-\ln u=-\ln64\,(t+b-\alpha M)$. Here $\alpha\in\mathbb Q(u)$ is irrational, so $\beta$ is an irrational algebraic number generating the field $\mathbb Q(u)$ of degree $D$. If $\Lambda=0$ then $64^\beta=u$ would be algebraic, contrary to the Gelfond–Schneider theorem. So $\Lambda\ne0$.

*Height of $\beta$.* Let $P(X)=\sum_ic_iX^i$ be the primitive integer minimal polynomial of $\alpha$. Then $\beta$ is a root of $M^DP((X+t)/M)=\sum_ic_iM^{D-i}(X+t)^i$, an integer polynomial of degree $D$, hence a multiple of the minimal polynomial of $\beta$. Its coefficients are at most $H(P)(D+1)2^D\max(M,t+1)^D$, so with $M<6t$ the height satisfies $H(\beta)\le C_u\,t^D$ for an explicit $C_u$.

*Lower bound.* M. Mignotte and M. Waldschmidt, "Linear forms in two logarithms and Schneider's method", *Math. Ann.* 231 (1978), 241–267, [doi:10.1007/BF01420244](https://doi.org/10.1007/BF01420244), state on p. 242 the following form of their theorem. Let $\beta,\alpha_1,\alpha_2$ be nonzero algebraic numbers, $D$ the degree of $\mathbb Q(\beta,\alpha_1,\alpha_2)$, $A_j$ an upper bound for the height of $\alpha_j$ and for $\exp|\log\alpha_j|$, $B$ an upper bound for the height of $\beta$ and for $e^{D_0}$ ($D_0$ the degree of $\beta$), and $\Lambda=\beta\log\alpha_1-\log\alpha_2\ne0$. If $E_1>1$ is at most each of $e^{2T_1/5}$, $A_1^D$, $A_2^D$, $eD\log A_1/|\log\alpha_1|$ and $eD\log A_2/|\log\alpha_2|$, where $T_1=\log B+\log\log A_1+\log\log A_2+\log D$, then $|\Lambda|>\exp\{-5\cdot10^{10}D^4(\log A_1)(\log A_2)T_1^2(\log E_1)^{-3}\}$.

Take $\alpha_1=64$, $\alpha_2=u$, fixed $A_1,A_2\ge e^e$, and $B=\max(C_ut^D,e^D,e^e)$, enlarged so that $T_1\ge5/2$. Then $E_1=e$ is admissible: $e^{2T_1/5}\ge e$, $A_j^D\ge e$, and $\log A_j\ge|\log\alpha_j|$. (Reading $\log D$ as $\max(1,\log D)$ only increases $T_1$ and weakens the bound.) So
$$|\Lambda|>\exp\bigl[-K_u(c_u+D\ln t)^2\bigr]$$
with effective constants $K_u,c_u$. An abstention gives $|\Lambda|\le10^5\ln64\,t^38^{-t}$ by (1). The two bounds are incompatible once
$$K_u(c_u+D\ln t)^2+3\ln t+\ln(10^5\ln64)<t\ln8,$$
and since $(c_u+D\ln t)^2/t$ and $(\ln t)/t$ decrease for large $t$, one finds the threshold by checking powers of two and verifying that the derivative of the right side minus the left side is positive from there on. $\square$

*Example.* For $u=\sqrt2$, $\alpha=64\sqrt2/63$ has primitive minimal polynomial $3969X^2-8192$, $\beta$ is a root of $3969X^2+7938tX+3969t^2-8192M^2$, and $H(\beta)\le298881\,t^2$. With $D=2$, $A_1=64$, $A_2=e^e$ and $B=298881\,t^2$ the program finds that the incompatibility holds from $t=2^{56}$ on (and not at $2^{55}$). The bound is effective but far from sharp; for this $u$ the elementary inequality $|2x^2-y^2|\ge1$ already gives a much smaller cutoff.

## What the program checks

`algebraic-limit-cutoff.py` (python-flint 0.9.0, under a second) checks the bound (1) for $1\le t\le400$ together with the inequality that extends it to all $t$; the congruences for $u=1,2$; the orbit, the gap and the cutoff $10$ for $u=4/3$; and for $u=\sqrt2$ the minimal polynomial, the height bound, $T_1\ge5/2$, the cutoff $2^{56}$ and the monotonicity from there on. It prints `PASS 11 checks`.
