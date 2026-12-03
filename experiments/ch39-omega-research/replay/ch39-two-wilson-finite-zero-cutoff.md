# A finite zero cutoff for the two Wilson loops

At the published angular half-bandwidth $B=1/5000$, the corrected $2\times3$ matrix for $F_{12},F_{15}$ and $m=16,17,18$ has a positive $16,17$ minor when the sum retains only $|\gamma|\le T=2^{20}=1{,}048{,}576$. With the full archimedean correction the minor exceeds $29/100000$. Cutting its real integral at the same $T$ still gives a minor greater than $61/10^6$. Both versions retain the two pole evaluations. This is a written analytic proof with rational error budgets and an Arb replay. The fixed-height result uses published finite critical-line verification through $2^{40}$ and a bound throughout the critical strip above that height. [Pinned matrix and bandwidth](https://github.com/the-omega-institute/trureturing-experiments/blob/757457c599b0a4725955d6bb06cbae95f526b45e/experiments/ch39-omega-research/replay/ch39-two-wilson-prime-bandwidth.md) · [Platt–Trudgian, Theorem 1](https://arxiv.org/abs/2004.09765)

## The finite matrix

Use the nineteen-point shell of squared radius $867$. Set $\theta_d=\arccos(1-d/1734)$, $a=\theta_{724}-\theta_{244}$, $b=\theta_{804}-\theta_{244}$ and $s=3822025/12563572$. The pinned loop deficits are $F_{12}=2E$ and $F_{15}=8E(A-E)$, where $A(t)=\sin^2(at)$, $D(t)=\sin^2(bt)$ and $E=sAD$. For the angular-frequency transform $\widehat H(\xi)=\int H(t)e^{-it\xi}\,dt$, use
$$
h_B(t)=\frac{3B}{8\pi}\left(\frac{\sin(Bt/4)}{Bt/4}\right)^4,\qquad
H_{jm}(t)=h_B(t)F_j(t)\cos(t\log m).
$$
Each sinc factor is the inverse characteristic integral of the uniform probability density on $[-B/4,B/4]$. Put $d=B/4$. Two convolutions give the triangular density $(2d-|x|)/(4d^2)$ for $|x|\le2d$. Four convolutions at zero integrate the square of this triangle, giving $1/(3d)=4/(3B)$. Fourier inversion therefore gives $\widehat h_B(0)=1$ with the prefactor above. In particular the spline $W_B=\widehat h_B$ equals $2(1-|\xi|/B)^3$ on its outer half-band. For the Fourier coefficient vectors $c_{uv}$ of $F$, the cosine shifts each packet to $\pm(\log m+2(ua+vb))$ with coefficient $c_{uv}/2$. The prime side of the Guinand–Weil formula includes both Fourier signs, so an isolated packet at a prime power $q=p^k$ contributes $c_{uv}\sqrt{m/q}\log p\,W_B$ evaluated at its offset. In particular $q=m=16$ contributes the central $\log 2$ weight. [Original coefficient and contact certificates](https://github.com/the-omega-institute/trureturing-experiments/blob/757457c599b0a4725955d6bb06cbae95f526b45e/experiments/ch39-omega-research/replay/ch39-two-wilson-prime-bandwidth.json) · [Guinand–Weil formula, Lemma 5 and its proof](https://arxiv.org/abs/1309.1526)

For a nontrivial zero $\rho=\beta+i\gamma$, the explicit-formula coordinate is $z_\rho=(\rho-1/2)/i=\gamma+i(1/2-\beta)$. The functional equation sends $\rho$ to $1-\rho$, and $z_\rho$ to $-z_\rho$. Complex conjugation sends $z_\rho$ to $-\overline{z_\rho}$. Since $H$ is even and real on the real line, sums paired across signs are real. For critical-line zeros the pair contributes $2H(\gamma)$. The eta series has positive value on the real interval $0<\beta<1$, so $\zeta$ has no nontrivial zero of height zero. Include all multiplicities and use a closed cutoff.

For $H=H_{jm}$ write
$$
\begin{aligned}
P(H)&=H(i/2)+H(-i/2)=2H(i/2),\\
G(t)&=\Re\psi(1/4+it/2)-\log\pi,\qquad \psi=\Gamma'/\Gamma,\\
\mathcal A_R(H)&=\frac1{2\pi}\int_{-R}^{R}H(t)G(t)\,dt,\\
M_{jm}(T,R)&=2\pi\sqrt m\left[P(H)+\mathcal A_R(H)
                          -\sum_{|\gamma|\le T}H(z_\rho)\right].
\end{aligned}
$$
We prove the bounds for $R=\infty$ and $R=T$. For the fixed cutoff here, the finite sum is $2\sum_{0<\gamma\le T}H(\gamma)$. The full matrix $M=M(\infty,\infty)$ equals the prime-side matrix of the pinned proof. The entire tests decay as $O_B((1+|\Re t|)^{-4})$ in fixed horizontal strips and satisfy the hypotheses in Lemma 5. The pole term has two evaluations at fixed points. [Complex-point convention and normalization](https://arxiv.org/abs/1309.1526)

## Explicit zero-counting inequality

Let $N(t)$ count $0<\gamma\le t$ with multiplicity. Hasanalizade, Shen and Wong, Corollary 1.2, give for $t\ge e$
$$
\left|N(t)-\frac{t}{2\pi}\log\frac{t}{2\pi e}\right|
 \le \frac{1038}{10000}\log t+
     \frac{2573}{10000}\log\log t+\frac{93675}{10000}
 \le R_0(t):=\frac25\log t+10 .
$$
This counts the full critical strip. Set $L_0(t)=\frac{t}{2\pi}\log\frac{t}{2\pi e}$. Stieltjes integration by parts on $(T,\infty)$ gives
$$
\sum_{\gamma>T}\gamma^{-4}
 =-\frac{N(T)}{T^4}+4\int_T^\infty\frac{N(t)}{t^5}\,dt .
$$
For the smooth count the same expression is $\int_T^\infty t^{-4}L_0'(t)\,dt$. Bounding both occurrences of $N-L_0$ by $R_0$ gives
$$
\sum_{\gamma>T}\gamma^{-4}
\le \frac{1}{2\pi T^3}\left(\frac{\log(T/(2\pi))}{3}+\frac19\right)
 +\frac{\frac73R_0(T)+\frac8{45}}{T^4}.
$$
The boundary uses $N(T)$ because ordinates equal to $T$ are retained. For an integer $k\ge11$, let $T=2^k$, $\ell=7k/10$, and define the entirely rational bound
$$
Z_k=\frac1{T^3}
 \left(\frac{\ell-17/12}{18}
       +\frac{\frac73(\frac25\ell+10)+\frac8{45}}{T}\right).
$$
Here $3<\pi<4$, $2/3<\log 2<7/10$ and $\log(2\pi)>\log6>7/4$. The replay verifies the logarithm bounds with the positive $\operatorname{atanh}$ series and a geometric remainder. Thus $\sum_{\gamma>T}\gamma^{-4}\le Z_k$. [Counting Zeros of the Riemann Zeta Function, Corollary 1.2](https://arxiv.org/abs/2107.06506v1)

On the real line $|h_B(t)|\le96/(\pi B^3t^4)$ for $t\ne0$. Since $0\le A,D\le1$, the loop envelopes are $U_{12}=5/8$ and $U_{15}=7/4$. Indeed $F_{12}\le2s$, and $F_{15}=8sA^2D(1-sD)\le8s(1-s)$ by monotonicity of $D(1-sD)$. Put $r_{16}=4$, $r_{17}=33/8$ and $r_{18}=17/4$, so $r_m\ge\sqrt m$. In the fixed-height proof take $V=2^{40}<3\cdot10^{12}$. The line verification through $V$ and the symmetric sign sum bound the scaled tail from $T<|\gamma|\le V$ by $384 r_m B^{-3}U_j Z_k$. The factor $384$ includes both signs, the $2\pi\sqrt m$ correction scale and the sinc normalization.

For the remaining tail use $|\Im z_\rho|\le 1/2$. The certified $0<a<b<1/2$ gives $|A|,|D|\le4$, because $|\sin(x+iy)|\le\cosh y<2$ for $|y|\le1/4$. With $s<1/3$ this gives $|E|\le16/3$ and $|F_j|<400$ for both loops. Also $|\cos(z_\rho\log m)|\le\cosh((\log m)/2)\le\sqrt m<5$ and $|\sin(Bz_\rho/4)|<2$. Using $|z_\rho|\ge|\gamma|$, the product of the two loop and carrier envelopes with the fourth power of the sine bound is bounded by $400\cdot5\cdot16=32000$ for each row separately. The scaled tail from $|\gamma|>V$ is then at most $384r_m B^{-3}\,32000 Z_{40}<10^{-16}$ per entry at $B=1/5000$. This argument permits off-line zeros above $V$. [Finite critical-line verification, Theorem 1](https://arxiv.org/abs/2004.09765)

## Archimedean cutoff

For $x=1/4$, $y=t/2$, the digamma series gives
$$
\Re\psi(x+iy)=\psi(x)+\sum_{n=0}^{\infty} f_y(n+x),\qquad
f_y(u)=\frac{y^2}{u(u^2+y^2)} .
$$
The summand decreases for $u>0$. The $n=0$ term is at most $1/x$. Bound the remaining sum by $1/(x+1)+\int_{x+1}^\infty f_y(u)\,du$. The recurrence for $\psi$ then bounds the real part by
$$
\psi(9/4)+\frac12\log\big(1+(2t/5)^2\big)
 <\frac32+\log(t/2)
 \quad(t\ge4).
$$
Here $\psi(9/4)<\psi(3)=3/2-\gamma_{\rm E}$, and $1+(2t/5)^2<(t/2)^2$. The same series gives $\Re\psi(x+iy)\ge\psi(x)=\psi(5/4)-4>-5$, since $\psi$ increases on the positive real axis and $\psi(1)=-\gamma_{\rm E}>-1$. It follows that $-7<G(t)<\log t-1/4$ for $t\ge 2^{11}$. On that range $\log t-1/4>7$, so $|G(t)|\le\log t-1/4$. Integrating yields
$$
\int_T^\infty\frac{|G(t)|}{t^4}\,dt\le
A_k=\frac1{T^3}\left(\frac{\ell-1/4}{3}+\frac19\right).
$$
After including both signs, the sinc envelope and the factor $2\pi\sqrt m$, the extra entry error from cutting $\mathcal A$ is at most $64r_m B^{-3}U_j A_k$, using $\pi>3$. [Digamma series, DLMF 5.7.6](https://dlmf.nist.gov/5.7.E6)

## Determinant and onset

In the pinned source, the first positive center in column 17 that contacts a noncentral atom is $\log17+2(b-a)$, above $\log19$. The contact distance is
$$
B_1=2(b-a)-\log(19/17)\in[0.000127578090,0.000127578091].
$$
The opening display in the pinned note reversed the subtraction. Its replay computed the absolute gap and its numerical certificates already use the positive distance. Throughout $B_1<B\le2B_1$ the columns are $c\log2,\ c\log17+\eta v,\ 0$, where
$$
c=(s/2,\,3s/2-9s^2/8)^{\mathsf T},\qquad
v=(s/8,\,s(1-s)/2)^{\mathsf T},\qquad
\eta=2\sqrt{17/19}\log19\,\big((B-B_1)/B\big)^3.
$$
The published contact enumeration excludes all other noncentral atoms there. The full $16,17$ minor at $B=1/5000$ lies in $[495864739,495864740]\,10^{-12}$. [Pinned contact proof](https://github.com/the-omega-institute/trureturing-experiments/blob/757457c599b0a4725955d6bb06cbae95f526b45e/experiments/ch39-omega-research/replay/ch39-two-wilson-prime-bandwidth.md)

Write the full $16,17$ submatrix as $\begin{pmatrix}a_0&b_0\\c_0&d_0\end{pmatrix}$. If absolute entry errors are at most $e_a,e_b,e_c,e_d$, then expansion of the determinant gives the error bound
$$
|d_0|e_a+|a_0|e_d+|c_0|e_b+|b_0|e_c+e_a e_d+e_b e_c.
$$
Inserting the rational tail bounds at $k=20$ gives the outward-rounded results below. All error bounds for the third column are included in the data file.

| Truncation | Upper bound on minor error | Enclosure for the finite minor |
| --- | ---: | ---: |
| Zeros only | 0.000205003857 | $[0.000290860882,\ 0.000700868597]$ |
| Zeros and archimedean integral | 0.000434506331 | $[0.000061358408,\ 0.000930371071]$ |

Allowing a further $1/100000$ absolute error per corrected entry in an independent numerical evaluation of the joint cutoff still gives a minor greater than $4/100000$ by the same expansion.

For a bandwidth at distance $\delta=B-B_1>0$ with $B\le2B_1$, the full minor is $C(\delta/B)^3$. The coefficient
$$
C=2(\log 2)\sqrt{17/19}\log19\,s^2(4-7s)/64
$$
exceeds $1/100$, using the rational lower bounds $69/100,\ 47/50,\ 29/10$ for $\log2,\sqrt{17/19},\log19$. The sum of absolute entries of the $16,17$ full submatrix is less than $3$, using the positive entries of $c,v$, their sums $<3/5,\ <1/5$, $\eta\le\log19<3$ and $\log17<3$.

For arbitrary heights in this real-ordinate onset estimate, use the frozen classical Riemann theorem to put all zeros on the line. Then the strip allowance drops out. For $k\ge11$, $Z_k\le k/(24T^3)$ and $A_k\le k/(4T^3)$, by the displayed rational expressions. The joint absolute error per entry is at most $\epsilon=240k/(BT)^3$. The determinant error is at most $3\epsilon+2\epsilon^2\le4\epsilon$ for $\epsilon\le1/2$. Consequently a sufficient cutoff is any $T=2^k,\ k\ge11$ with
$$
\delta^3\,2^{3k}\ \ge\ 192000 k .
$$
It gives $\epsilon\le(\delta/B)^3/800$ and a joint-cut minor exceeding $(\delta/B)^3/200$. A certified positive rational lower bound for $\delta$ can be used directly in this test. As $\delta\downarrow0$, the smallest qualifying dyadic height is $O(\delta^{-1}(\log(1/\delta))^{1/3})$. Indeed a dyadic exponent $k$ of order $\log(1/\delta)$ suffices, and failure at the preceding exponent bounds $2^{3k}<8\cdot192000(k-1)/\delta^3$ for the least $k>11$. This rate describes the sufficient bound. At and below first contact the exact prime-side matrix has rank one. Applying the same perturbation expansion to its zero minors bounds their magnitudes for a finite cutoff, whose exact rank is unspecified. [Frozen $\mathrm{riemannHypothesis}$](https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json)

## Replay and scope

Run from the replay directory with Python 3 and python-flint. The reference run used Python 3.12.13 and python-flint 0.9.0 with one FLINT thread and 160 bits. The pinned JSON supplies the exhaustive atom census, which has its own runnable rational and Arb replay. This replay checks its digest, recomputes the first contact, entries and full minor with Arb, and checks the cutoff inequalities with exact fractions. It also computes all 29 positive ordinates through height 100, checks the count, isolates the next ordinate above 100 and evaluates each of the six bilateral zero sums and pole terms. At these low ordinates it checks the closed-form loop against the Fourier polynomial and evaluates the positive and negative signs separately. For instance the unscaled bilateral sum for $F_{12}$ and $m=16$ lies in $[78558176,78558177]\,10^{-12}$. The reference run also obtains $N(2^{20})=1{,}839{,}931$ by FLINT's count routine. The sign certificate bounds the observable formed from all of those ordinates using the explicit formula. Direct summation was performed through height 100, and the archimedean integrals enter through analytic identities and bounds. [Pinned prime census and replay](ch39-two-wilson-prime-bandwidth.py) · [FLINT counting and zero isolation](https://flintlib.org/doc/acb_dirichlet.html)

    python3 -B ch39-two-wilson-finite-zero-cutoff.py

[Replay source](ch39-two-wilson-finite-zero-cutoff.py) · [Reference output](ch39-two-wilson-finite-zero-cutoff.json)

- **Q1.** The prescribed arithmetic measurements distinguish two original Wilson directions at finite height. Derivation of the kinetic coefficients, threshold matching, Higgs mass and hierarchy from the microscopic action remains open.
- **Q2.** The result concerns two bosonic loop actions. Chiral dynamics and three-family selection remain open.
- **Q3.** The positive minor supplies two independent inputs to a proposed matching. Their coupling to flavor, mixing and baryon-stability observables remains open.
- **Q4.** Neither Wilson measurement determines the continuum gravitational measure, normalization or cosmological scale. The common-action derivation remains open. [Original four problems](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)
