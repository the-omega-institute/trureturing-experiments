# Five bandwidths at a joint finite zero cutoff

For the prescribed bandwidths $B_i=(134+32i)/2^{20}$, $i=-2,\ldots,2$, the fourth difference of $B_i^3\det M_{16,17}(T,T;B_i)$ is greater than $3563\cdot 10^{-19}$ at $T=2^{20}$. Adding the values of any one real polynomial of degree at most three leaves the contrast invariant. With an additional absolute error of at most $10^{-17}$ at each weighted sample, the observed contrast is greater than $1963\cdot10^{-19}$. The observed data exclude a cubic even if it is allowed a separate error of $10^{-17}$ per sample. The proof uses finite critical-line verification and a bound over the remaining complex strip. [Published finite-cutoff theorem](https://github.com/the-omega-institute/trureturing-experiments/blob/8b3f0ebe09d665fafe6e0cea43c0bf418d35c50b/experiments/ch39-omega-research/replay/ch39-two-wilson-finite-zero-cutoff.md) · [Platt–Trudgian, Theorem 1](https://arxiv.org/abs/2004.09765)

## Normalization and both sides of the contact

Use the same shell and Wilson deficits $F_{12}=2E$, $F_{15}=8E(A-E)$, with $A=\sin^2(at)$, $D=\sin^2(bt)$, $E=sAD$ and $s=3822025/12563572$. Here $a=\theta_{724}-\theta_{244}$, $b=\theta_{804}-\theta_{244}$, and $\theta_d=\arccos(1-d/1734)$. Put $H_{jm,B}(t)=\frac{3B}{8\pi}\operatorname{sinc}^4(Bt/4)F_j(t)\cos(t\log m)$. Use the published corrected matrix with the two pole terms retained. Its zero sum has the closed cutoff $|\gamma|\le T$ with multiplicity. Its real archimedean integral uses $[-T,T]$, with $G(t)=\Re\psi(1/4+it/2)-\log\pi$. The matrix $M(B)$ with both cutoffs removed uses $z_\rho=(\rho-1/2)/i$ for every nontrivial zero. The Guinand–Weil formula in this coordinate gives the prime-side matrix. [Complex zero convention and entry normalization](ch39-two-wilson-finite-zero-cutoff.md)

Write $c=(s/2,3s/2-9s^2/8)^\mathsf{T}$ and $v=(s/8,s(1-s)/2)^\mathsf{T}$. The corrected positive gap is
$$
B_1=2(b-a)-\log(19/17)
\in [127578090507506857380020305,\ 127578090507506857380020306]\,10^{-30}.
$$
The archived contact census excludes every other noncentral atom for $0<B\le2B_1$. The outer spline at distance $B_1$ vanishes for $B\le B_1$, including its endpoint. For $B_1<B\le 2B_1$ it equals $2((B-B_1)/B)^3$. Thus on the entire interval the columns of $M(B)$ are
$$
M_{\bullet16}=c\log 2,\qquad
M_{\bullet17}=c\log17+\eta_B v,\qquad
\eta_B=2\sqrt{17/19}\log19\,\big((B-B_1)_+/B\big)^3 .
$$
For $B\le B_1$ the two central columns are proportional and the full minor is zero. At all five nodes,
$$
Y(B)=B^3\det M_{16,17}(B)=C(B-B_1)_+^3,\qquad
C=2\sqrt{17/19}\log19\log2\,\frac{s^2(4-7s)}{64}>0 .
$$
All nodes are below $2B_1$ and $B_{-1}<B_1<B_0$. The replay verifies the gap, coefficients and node inequalities against the archived census. [Pinned contact census and exact spline](https://github.com/the-omega-institute/trureturing-experiments/blob/757457c599b0a4725955d6bb06cbae95f526b45e/experiments/ch39-omega-research/replay/ch39-two-wilson-prime-bandwidth.md)

Let $h=2^{-15}$, $w=(1,-4,6,-4,1)$ and $\Delta Y=\sum_i w_iY(B_i)$. For $u=(B_0-B_1)/h\in(0,1)$, expansion of the three nonzero samples gives $\Delta Y=Ch^3(4-6u^2+3u^3)$. Arb encloses $\Delta Y$ in $[1187193429242661,1187193429242662]\,10^{-30}$. Its normalized value $\Delta Y/(8h^3)$ is between $0.005221331919486$ and $0.005221331919487$.

## Exact finite perturbation

Let $X_m(B)=B^3\big(M_{\bullet m}(T,T;B)-M_{\bullet m}(B)\big)$, and use $[x,y]$ for a two-column determinant. The two pole terms cancel in this difference. Up to the common scale $2\pi\sqrt m\,B^3$, each entry of $X_m$ is the omitted zero sum minus the omitted archimedean integral. Direct bilinear expansion gives
$$
\begin{aligned}
Y_T(B)-Y(B)={}&[c,\log2\,X_{17}-\log17\,X_{16}]\\
 &+\eta_B[X_{16},v]+B^{-3}[X_{16},X_{17}].
\end{aligned}
\tag{1}
$$
This holds also below contact and at equality. The contact term there vanishes. In particular a per-band certificate there is a two-sided error interval about zero. At all bandwidths the finite matrix has real entries by the zero symmetries.

For $T=2^k$, put $V=2^{40}$ and use the published $Z_k$, $A_k$, $r_m$ and $U_j$. The three published bounds for the absolute contributions to an entry of $X_m$ are $384 r_m U_j Z_k$ for real zeros up to $V$, $384 r_m\,32000 Z_{40}$ for the complex strip above $V$, and $64r_m U_j A_k$ for the archimedean tail. They apply at every node. On the real axis they use $0\le A,D\le1$ and the sinc numerator bound. In the strip they use $|\Im z_\rho|\le1/2$, $|z_\rho|\ge|\gamma|$, and the published uniform envelopes. The same envelopes apply to the smaller bandwidths because $B$ only decreases the imaginary part in the sinc numerator. The complex tail is applied to both signs. [Published rational tails and multiplicity convention](ch39-two-wilson-finite-zero-cutoff.md#explicit-zero-counting-inequality)

The replay computes a baseline by applying these bounds to each determinant and taking the triangle inequality over the five bands. It also uses (1) to combine the real zero contributions before taking absolute values. This step preserves the shared dependence on the same zeros across the bands.

## Real zero tail after the fourth difference

The real loop in the first term of (1) is
$$
\Psi(t)=c_1F_{15}(t)-c_2F_{12}(t)
=s^2AD(4A(1-sD)-p),\qquad p=3-9s/4.
$$
For fixed $D$, the quadratic in $A$ is convex, so its positive maximum lies at an endpoint. At $A=1$, completing the square in $D$ bounds the positive value by $s^2(4-p)^2/(16s)$. Completing the square in $A$ bounds its negative magnitude by $s^2Dp^2/(16(1-sD))\le s^2p^2/(16(1-s))$. Call the larger envelope $U_\Psi$. The corresponding carrier envelope is $r_{17}\log 2+r_{16}\log17$.

After the factor $B_i^3$ cancels the inverse cube in the sinc normalization, the stencil acts on $\sin^4(B_it/4)$. Since $\sin^4 x=(3-4\cos 2x+\cos 4x)/8$, its fourth difference has absolute value at most
$$
g(t)=8\sin^4(ht/4)+2\sin^4(ht/2)=15/4-4\cos(ht/2)+\tfrac14\cos(2ht).
$$
Here $0\le g\le8$. Indeed for $z=\sin^2(ht/4)$ the expression is $8z^2+32z^2(1-z)^2$, increasing on $[0,1]$ because its derivative is $16z(1+4(1-z)(1-2z))\ge0$. Also $|g'|\le5h/2$. The primitive of $g-15/4$ used below is $P(t)=(-8\sin(ht/2)+\sin(2ht)/8)/h$.

A bound for $\sum_{\gamma>T}g(\gamma)\gamma^{-4}$ over all positive ordinates suffices for the real part through $V$ because the summands are nonnegative. The published $8Z_k$ suffices. For a sharper bound, integrate $g(t)t^{-4}$ against the smooth count $L_0(t)=t\log(t/(2\pi e))/(2\pi)$ and the remainder. Write $\ell=7k/10$, $R=(2/5)\ell+10$, $f(t)=L_0'(t)t^{-4}$. For $t\ge T$ in the tested range $f$ is decreasing and positive. Since $P\le65/(8h)$, integration by parts yields
$$
\int_T^\infty g(t)f(t)\,dt
\le \frac{15}{4}\frac{\ell-17/12}{18T^3}
+\left(\frac{65}{8h}-P(T)\right)\frac{\ell-7/4}{6T^4}.
$$
Use a lower Arb endpoint for $P(T)$. The published count envelope $R_0(t)=(2/5)\log t+10$ bounds the absolute remainder by
$$
8R_0(T)/T^4+\int_T^\infty R_0(t)\big((5h/2)t^{-4}+32t^{-5}\big)\,dt
\le \frac{8(2R+1/10)}{T^4}+\frac{5h}{2T^3}(R/3+2/45).
$$
The boundary term uses the inclusive count $N(T)$, so the sum starts strictly above $T$. Multiply the smaller of the two zero-moment bounds by $384U_\Psi(r_{17}\log2+r_{16}\log17)$ for the real contribution to the linear contrast. Above $V$, use the rowwise strip bounds and the triangle inequality with $\sum|w_i|=16$. This contributes less than $1.564\times10^{-27}$ to the linear contrast. The per-band strip allowance is also included inside the contact and quadratic terms of (1). [Published count envelope and strip estimate](ch39-two-wilson-finite-zero-cutoff.md#explicit-zero-counting-inequality)

## Oscillatory archimedean tail

In each row and column, the finite Fourier expansion of $\sin^4(Bt/4)F_j(t)\cos(t\log m)$ only has frequencies of the form $\pm(\log m+2(ua+vb))+\sigma$ with $\sigma\in\{0,\pm B/2,\pm B\}$. The replay checks $|\log m+2(ua+vb)|-B_2>1/16$ for every contributing mode. The total absolute Fourier coefficient sum is at most the loop coefficient norm $L_j$, since the other two factors each have coefficient norm one. All frequencies come in signed pairs with equal real coefficients.

The digamma series shows $G'\ge0$ on $t>0$. Arb verifies $G(2048)>0$. For $q(t)=G(t)t^{-4}$, the published upper bound $G(t)\le\log t-1/4$ and integration by parts give
$$
\begin{aligned}
q(T)+\int_T^\infty |q'(t)|\,dt
&\le 8\int_T^\infty G(t)t^{-5}\,dt
\le 2\ell/T^4,\\
\left|\int_T^\infty q(t)\cos(\omega t)\,dt\right|
&\le 2\ell/(|\omega|T^4).
\end{aligned}
$$
The first bound follows by integrating $t^{-4}G'(t)$ and using $q(\infty)=0$. With both real signs and the sinc prefactor, the absolute archimedean contribution to an entry of $X_m$ is at most $64r_m L_j\,2\ell/((1/16)T^4)$. The replay uses the smaller of this and the published absolute-integral bound. It then applies (1), bounding the $\eta_B$ term and the quadratic term from the individual entry intervals, and the linear term using the real zero estimate, the strip estimate and the oscillatory archimedean estimate. [Published digamma tail](ch39-two-wilson-finite-zero-cutoff.md#archimedean-cutoff)

## Numerical margins and resolution

The next table is in units of $10^{-15}$ for the raw fourth difference. Upper error bounds are rounded up. Lower endpoints are rounded down. The replay includes the two endpoints for each band as well.

| $k$ for $T=2^k$ | Published tails applied per band | Sharpened error upper bound | Finite contrast lower bound |
|---:|---:|---:|---:|
| 18 | 3465.313 | 123.333 | $-122.146$ |
| 19 | 419.681 | 10.656 | $-9.469$ |
| 20 | 54.687 | 0.830869 | 0.356324 |
| 21 | 7.183 | 0.107949 | 1.079245 |
| 22 | 0.942431 | 0.013492 | 1.173701 |
| 23 | 0.123397 | 0.001689 | 1.185504 |

At $T=2^{20}$ the exact finite contrast is in $[356324940608833,2018061917876490]\,10^{-30}$. It retains more than $30\%$ of the cutoff-free contrast and more than $16.5\%$ after errors of $10^{-17}$ per sample. At $T=2^{23}$ the respective guarantees are $99.85\%$ and $86.38\%$. The normalized retained contrast is obtained by dividing the raw intervals by $8h^3$. The $2^{18}$ and $2^{19}$ bounds leave the sign unresolved. These heights give sufficient certificates only where the resulting lower bound is positive.

A cubic has fourth difference zero on these nodes. The maximum change in the contrast from bounded errors $e_i$ with $|e_i|\le\epsilon$ is exactly $16\epsilon$, attained by choosing all their signs according to the stencil. Moreover, the space of cubic sample vectors is the kernel of this nonzero functional, since the five nodes are distinct. For any vector with contrast $L$, subtracting $(L/16)\operatorname{sgn}(w_i)$ entrywise gives a cubic sample vector. Thus its absolute distance to the cubic sample space in the maximum norm is exactly $|L|/16$. A finite contrast lower bound $L_{\min}>0$ guarantees a positive observed sign for $16\epsilon<L_{\min}$ and excludes every cubic fitted within the same error tolerance if $32\epsilon<L_{\min}$. At $T=2^{20}$ and $\epsilon=10^{-17}$, the second test leaves a raw margin greater than $3.63\times10^{-17}$. General smooth comparisons at fixed bandwidth retain the interpolation freedom described in the inversion study. [Finite smooth interpolation](ch39-two-wilson-bandwidth-inverse.md#positive-smooth-interpolation-is-possible-at-the-fixed-samples)

## Evidence and replay

The finite result uses the published verification that every nontrivial zero through $V$ is on the line and an unconditional critical-strip envelope beyond $V$. The alternate specialization that puts every omitted zero on the line uses global RH and sets the strip allowance to zero. The finite certificate above uses the allowance. Independently of the analytic bounds at the tested heights, Arb isolated and summed both signs of each of the 1,561 positive ordinates through height 2,048, in all five bands and all four entries, and evaluated both pole terms. The replay stores all bilateral sums and checks the first excluded ordinate. For the larger heights FLINT computed $N(T)$, including $1{,}839{,}931$ at $2^{20}$ and $17{,}495{,}678$ at $2^{23}$. At those heights the finite sign and resolution follow from the analytic tail bounds. The archimedean integral enters through the identity and the tail inequalities. [Finite line verification](https://arxiv.org/abs/2004.09765) · [FLINT zero counting and isolation](https://flintlib.org/doc/acb_dirichlet.html)

The public archive at ab9ce1fb5ab1465922bf905e537b5f092c0acb4e contains the single-band finite cutoff at $B=1/5000$ and the cutoff-free local inversion, including a different five-point stencil. The present replay adds boundary-straddling joint finite-cutoff error bounds on the specified rational stencil. [Prior single-band result](ch39-two-wilson-finite-zero-cutoff.md) · [Prior inversion](ch39-two-wilson-bandwidth-inverse.md)

Run from the replay directory. The reference run used Python 3.12.13, python-flint 0.9.0, 192-bit Arb and one FLINT thread. The program checks the digests of the two pinned inputs and emits the rational enclosures and the independent direct sums.

    python3 -B ch39-two-wilson-five-band-finite.py

[Replay source](ch39-two-wilson-five-band-finite.py) · [Reference JSON](ch39-two-wilson-five-band-finite.json) · [Replay archive](../ch39-omega-math-replay.zip)

- **Q1.** The result certifies a finite arithmetic response of the original Wilson rows. Deriving physical kinetic coefficients, threshold matching, Higgs mass and hierarchy from the common action remains open.
- **Q2.** Chiral dynamics, anomaly cancellation and the selection of three families remain open.
- **Q3.** Connecting the finite spectral contrast to the internal Dirac operator, flavor mixing and baryon stability remains open.
- **Q4.** The Lorentzian continuum dynamics, gravitational normalization and cosmological scale remain to be derived from the common microscopic action. [Original four problems](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)
