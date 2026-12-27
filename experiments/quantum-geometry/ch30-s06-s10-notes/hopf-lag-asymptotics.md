# How the joint blindness of two Hopf probes depends on the lag

Supports the paragraph of section 30.6.3 of *Geometric Intuition for Quantum Computing* that begins "Let $P_T(k)$ be the proportion…": the four regimes $k=o(L)$, $k=o(L^2)$, $k/L^2\to c$ and $k/L^2\to\infty$. The program is [hopf-lag-asymptotics.py](hopf-lag-asymptotics.py) (standard library, under two seconds). The finite window $107/379$ is checked by [zero-address-clock-readouts.py](zero-address-clock-readouts.py).

## 1. Setting and inputs

Order the positive ordinates $\gamma_1\le\gamma_2\le\dots$ with multiplicity, let $N(T)$ count those up to $T$, $L=\log(T/2\pi)$, and $M(t)=\frac t{2\pi}(\log\frac t{2\pi}-1)$. For $p\in\{7,11,13\}$ let $\sigma_p(t)=\operatorname{sign}\cos(t\log p)$ and $B(t)=1$ exactly when $\prod_p\sigma_p(t)=-1$. Then $P_T(k)$ is the proportion of $1\le j\le N(T)-k$ with $B(\gamma_j)=0$ and $B(\gamma_{j+k})=1$. Write $\|x\|$ for the distance to the nearest integer and
$$
F(v)=\frac{1-\prod_p(1-4\|v\log p\|)}{4}.
$$

Two classical facts are used, with the Riemann hypothesis from the frozen theorem `D5.S3.Zeros.GRH.riemannHypothesis`:

- the Riemann–von Mangoldt formula $N(t)=M(t)+\tfrac78+S(t)+O(1/t)$ (E. C. Titchmarsh, *The Theory of the Riemann Zeta-Function*, 2nd ed., Oxford 1986, Theorem 9.3);
- Littlewood's bound under RH, $S(t)=O(\log t/\log\log t)$ (same book, Theorem 14.13; an explicit constant is in E. Carneiro, V. Chandee, M. Milinovich, *Bounding $S(t)$ and $S_1(t)$ on the Riemann hypothesis*, Math. Ann. 356 (2013) 939–968, [doi:10.1007/s00208-012-0876-z](https://doi.org/10.1007/s00208-012-0876-z)).

Together they give, for $t\ge T/\log T$ and $0\le h\le T^{1/2}$,
$$
N(t+h)-N(t)=\frac{h\log(t/2\pi)}{2\pi}+O\Bigl(\frac{\log T}{\log\log T}\Bigr). \tag{1}
$$
Fix $\epsilon>0$ and discard starts below $\epsilon T$, which removes a proportion $\le\epsilon+o(1)$; at the end let $\epsilon\downarrow0$. By (1), with $Y$ the inverse of $M$,
$$
\gamma_j=Y(j)+O_\epsilon(1/\log\log T)\qquad(\epsilon T\le\gamma_j\le T). \tag{2}
$$

## 2. Equidistribution without a zero-sum formula

Let $g(t)=e^{i(\alpha t+\beta H(t))}$ with $H$ smooth and $|H'|\le1$. By (2), $\sum_jg(\gamma_j)=\sum_jg(Y(j))+o(N(T))$. Each term changes by $O((|\alpha|+|\beta|)/L)$ on a unit step of $j$, because $Y'=1/M'\asymp1/L$, so
$$
\frac1{N(T)}\sum_{\epsilon T\le\gamma_j\le T}g(\gamma_j)=\frac1{N(T)}\int_{\epsilon T}^{T}g(t)M'(t)\,dt+o(1). \tag{3}
$$
With $\beta=0$ and $\alpha=\sum_pa_p\log p\ne0$, the integral is $O(L/|\alpha|)$, so the starting phases $(\gamma_j\log p/2\pi)_p$ are equidistributed on the torus by Weyl's criterion, and the same holds on every subinterval $[aT,bT]$. Landau's formula for $\sum x^{i\gamma}$ gives the same conclusion; (3) only needs (1).

## 3. Parity loss under a fixed shift

If the three phases are independent and uniform and the second reading shifts phase $p$ by $s_p$, then $\Pr[B=0,B'=1]=\frac14\bigl(1-\mathbb E\prod_p\sigma_p\sigma'_p\bigr)=\frac14\bigl(1-\prod_p(1-4\|s_p\|)\bigr)$. Here $\mathbb E\prod\sigma_p=\mathbb E\prod\sigma'_p=0$, and the square wave $\operatorname{sign}\cos2\pi x$ has autocorrelation $1-4\|s\|$. The program checks both identities exactly on a $28^3$ grid for $343$ rational shifts. The boundaries of the sign regions are finitely many planes, so the indicator is Riemann integrable and equidistribution applies to it.

## 4. Short lags

The thresholds of $\sigma_p$ are $(m+\frac12)\pi/\log p$; up to $T$ there are $T\log1001/\pi+O(1)$ of them. Call a threshold isolated if it lies above $T/\log T$ and no other threshold is within $2\epsilon$. Since $\log p/\log p'$ is irrational, one family of thresholds is equidistributed modulo the spacing of another, so at most $O(\epsilon T)+o(T)$ thresholds are not isolated, for $\epsilon$ below a quarter of every spacing. By (1) each interval of length $\epsilon$ above $T/\log T$ holds $\gg_\epsilon\log T>k$ zeros. So exactly $k$ pairs $(j,j+k)$ straddle an isolated threshold, each such pair lies within $\epsilon$ of it and straddles no other threshold, and pairs at different isolated thresholds are distinct. Every other pair that changes parity straddles a non-isolated threshold, and each threshold is straddled by at most $k$ pairs. Hence the number of pairs with $B(\gamma_j)\ne B(\gamma_{j+k})$ is $(1+O(\epsilon)+o(1))kT\log1001/\pi$. The two directions differ by at most $k$, the difference of the sums of the first and last $k$ values of $B$. Dividing by $N(T)-k\sim TL/2\pi$ and letting $\epsilon\downarrow0$ gives $P_T(k)\sim k\log1001/L$.

## 5. Lags below the squared logarithm and the exponential average

Define $H(t)$ by $M(H)=M(t)+k$. By (2), $\gamma_{j+k}=H(\gamma_j)+O_\epsilon(1/\log\log T)$ for $k=O(L^2)$. With $u=t/T\in[\epsilon,1]$,
$$
\frac{H(t)-t}{2\pi}=\frac kL-\frac k{L^2}\log u+O_\epsilon\Bigl(\frac k{L^3}\Bigr), \tag{4}
$$
since $\log(t/2\pi)=L+\log u$ and the curvature term $(H-t)^2/(4\pi t)$ is negligible. The program checks (4) at $T=10^{12},10^{18}$.

- If $k=o(L^2)$, the shift of phase $p$ is $(k/L)\log p+o(1)$ uniformly in $u$. Cover the bounded range of $k/L$ by a finite net. $F$ is $\log1001$-Lipschitz, and the sign boundaries have neighbourhoods of small measure. Section 3 then gives $P_T(k)=F(k/L)+o(1)$, uniformly as $k/L$ varies. At $k/L\to1/(4\log7)$ the factor of $p=7$ vanishes and the limit is $1/4$.
- If $k/L^2\to c>0$, the shift is $(k/L+c\log(1/u))\log p+o(1)$. Split $[\epsilon,1]$ into finitely many short pieces. On each piece the starting phases are equidistributed by section 2, and the proportion of starts there is the length of the piece up to $o(1)$, because $N(uT)/N(T)\to u$. Hence $P_T(k)=\int_0^1F(k/L+c\log(1/u))\,du+o(1)=\int_0^\infty e^{-s}F(k/L+cs)\,ds+o(1)$.

## 6. Lags beyond the squared logarithm

Let $k/L^2\to\infty$ and $k\le(1-\eta)N(T)$. Keep starts with $\epsilon T\le\gamma_j$ and $\gamma_{j+k}\le T$; for $\epsilon$ small and fixed these are all but a proportion $O(\epsilon)$ of the admissible starts. Now (2) gives $\gamma_{j+k}=H(\gamma_j)+o(1)$, and a two-time character has $\alpha=\sum a_p\log p$, $\beta=\sum b_p\log p$. Differentiating $M(H)=M(t)+k$ gives $H'=\log(t/2\pi)/\log(H/2\pi)\in(0,1]$, increasing in $t$, with $1-H'=\log(H/t)/\log(H/2\pi)$. On the kept range $H/t\le1/\epsilon$, so $1-H'=O_\epsilon(1/L)$. Also $H-t\ge2\pi k/L$ up to a constant, so $1-H'\gg k/(TL^2)$.

- If $\alpha+\beta\ne0$, the phase derivative $\alpha+\beta H'$ is monotone and bounded away from $0$ for large $T$. The first-derivative test with the monotone weight $M'\le L$ bounds the integral in (3) by $O(L)$, which is $o(N(T))$.
- If $\alpha+\beta=0$ and $\beta\ne0$, the derivative is $\beta(H'-1)$, monotone and of size $\gg|\beta|k/(TL^2)$. The integral is $O(TL^3/k)$, and after dividing by $N(T)\asymp TL$ it is $O(L^2/k)\to0$.

The logarithms of $7,11,13$ are linearly independent over $\mathbb Q$, so every nonzero integer frequency vector falls under one of these cases or under $\beta=0\ne\alpha$. By Weyl's criterion the six phases are jointly equidistributed and $P_T(k)\to\Pr[B=0]\Pr[B'=1]=1/4$.

## 7. What the program checks

`hopf-lag-asymptotics.py` checks the square-wave autocorrelation, the parity-loss formula on $343$ shifts, $F(1/(4\log7))=1/4$, the Lipschitz constant of $F$ on a grid, and expansion (4). It prints `PASS 5 checks`. The asymptotic statements themselves are the arguments above. The program does not test them.

First posted as discussion comments on the book repository.
