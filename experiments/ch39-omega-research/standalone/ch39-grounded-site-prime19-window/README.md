# A finite prime-19 bias in the grounded shell’s site return

For the pole-grounded neutral nineteen-point Behrend shell, the site \(s=(13,13,23)\) has return probability
\[
 P_s(t)=\frac{145}{162}+\frac{17}{162}\cos(t\log19).
\]
The shell result gives a site amplitude \(1/18+(17/18)e^{it\log19}\) from the two supported eigenvalues \(1,19\) of the grounded matrix. For the fixed weight below, the mean return over all 1,561 actual positive nontrivial zeta ordinates through height 2048 lies in \([0.881128794316316,0.881128794316317]\). At height 8192, using 8,049 ordinates, the mean lies in \([0.881129280663123,0.881129280663124]\). The shift relative to \(145/162\) is about \(-1.3933\) percentage points in both cases. A finite explicit-formula comparison isolates the prime 19 and accounts for the sign at both cutoffs. The evidence consists of a written derivation and directed Arb enclosures. [Grounded site and preparation protocol][shell] · [Replay](replay.py) · [Certificate](certificate.json)

## Weight and angular Fourier transform

Use the prescribed \(c=1024\), \(a=1/128\), \(b=4a=1/32\) and \(\lambda=\log19\). With \(\operatorname{sinc}(u)=\sin(u)/u\), continued by 1 at zero, put
\[
 W(t)=\operatorname{sinc}^4(a(t-c))+\operatorname{sinc}^4(a(t+c)),
 \qquad H(t)=W(t)\cos(\lambda t).
\]
Both functions are entire and even. \(W\) is nonnegative on the real line. Their decay is \(O((1+|\operatorname{Re}t|)^{-4})\) in any fixed horizontal strip. Write
\[
 \widehat f(v)=\int_{\mathbb R} f(t)e^{-itv}\,dt,\qquad
 C_f(v)=\widehat f(v)/(2\pi),\qquad
 f(t)=\int_{\mathbb R} C_f(v)e^{itv}\,dv.
\]
Thus \(v\) is an angular frequency. The probability density \(u_a=(2a)^{-1}\mathbf 1_{[-a,a]}\) has characteristic integral \(\operatorname{sinc}(at)\), so four convolutions give
\[
 g(v)=u_a^{*4}(v)=a^{-1}q(v/a),\qquad
 q(x)=\frac{1}{96}\sum_{j=0}^4(-1)^j\binom{4}{j}(x+4-2j)_+^3 .
\]
The spline follows by integrating the convolution of four unit densities on \([-1,1]\) under translation to \([0,2]\), with the upper endpoints enforced by inclusion–exclusion. It is even and vanishes outside \([-4,4]\). On \([0,2]\) it equals \((32-12x^2+3x^3)/96\), and on \([2,4]\) it equals \((4-x)^3/96\). In particular \(q(0)=1/3\). Translation contributes opposite phases, and modulation by the cosine shifts both packets:
\[
 m=C_W(0)=\frac{2}{3a}=\frac{256}{3},\qquad
 C_W(v)=2\cos(cv)\,g(v),\qquad
 C_H(v)=\tfrac12[C_W(v-\lambda)+C_W(v+\lambda)].
\]
The support of \(C_W\) is \([-b,b]\). The positive-frequency support of \(C_H\) is \([\lambda-b,\lambda+b]\), with \(C_H(\lambda)=m/2\) and \(C_H(0)=0\). Since \(\log(1+x)\ge x/(1+x)\) for \(x\ge0\), the adjacent integer logarithms satisfy \(\log19-\log18\ge1/19>b\) and \(\log20-\log19\ge1/20>b\). Also \(\log2\ge1/2>b\). The only positive prime-power argument of \(C_H\) in its support is \(\log19\), and \(C_W\) contains none. The window, centers, carrier and shell parameters are fixed before evaluating the zeros.

## Infinite identity on complex zero parameters

For a nontrivial zero \(\rho=\beta+i\gamma\), put \(z_\rho=(\rho-1/2)/i=\gamma+i(1/2-\beta)\), counting analytic multiplicity. The two test functions satisfy the strip and decay hypotheses of the unconditional Guinand–Weil formula. In the convention of its usual transform \(\widehat f_{2\pi}(\xi)=\int f(t)e^{-2\pi it\xi}\,dt\), one has \(\widehat f_{2\pi}(v/(2\pi))=2\pi C_f(v)\). Substitution yields
\[
 \sum_\rho f(z_\rho)=P_f+A_f
 -\sum_{n\ge2}\frac{\Lambda(n)}{\sqrt n}\bigl[C_f(\log n)+C_f(-\log n)\bigr],
 \qquad P_f=f(i/2)+f(-i/2),
\]
\[
 A_f=\frac1{2\pi}\int_{\mathbb R} f(t)
       \operatorname{Re}\psi(1/4+it/2)\,dt-\log\pi\,C_f(0),
 \qquad \psi=\Gamma'/\Gamma .
\]
The zero sums converge absolutely by the strip decay and \(N(T)=O(T\log T)\). The functional equation and conjugation make the sums real. The alternating eta series is positive on \(0<s<1\), by grouping consecutive pairs, so there is no nontrivial zero at height zero. With \(D_*=\sum_\rho W(z_\rho)\) and \(S_*=\sum_\rho H(z_\rho)\), the finite prime sums give
\[
 D_*=P_W+A_W,\qquad
 S_*=P_H+A_H-K,\qquad K=m\frac{\log19}{\sqrt{19}}.
\]
By linearity, the complex-point average of \(P_s\) with weight \(W\) is \(145/162+(17/162)(P_H+A_H-K)/(P_W+A_W)\). The denominator is strictly positive by the enclosures below. Under the full Riemann hypothesis this is an exact identity for the infinite actual-ordinate average. The finite comparison below uses only the critical-line status of its computed zeros, plus an absolute tail bound. [Guinand–Weil formula and its unconditional form, Lemma 5 and proof][gw]

## Pole and archimedean terms

The poles contribute exactly \(P_W=2W(i/2)\) and \(P_H=P_W\cosh(\lambda/2)\). The replay evaluates these without a series truncation and encloses their rounding error. The gamma logarithmic derivative has the integral \(\psi(z)=-\gamma_{\rm E}+\int_0^\infty(e^{-u}-e^{-zu})/(1-e^{-u})\,du\) for \(\operatorname{Re}z>0\). Subtract its value at \(z=1/4\) and integrate the real part against \(f\). To apply Fubini, use at the origin \(1-\cos(tu/2)\le t^2u^2/8\) and \(\int (1+t^2)|f(t)|\,dt<\infty\), and at infinity the kernel has exponential decay. On putting \(u=2v\) this gives
\[
 A_f=(\psi(1/4)-\log\pi) C_f(0)
      +2\int_0^\infty F(v)[C_f(0)-C_f(v)]\,dv,\qquad
 F(v)=\frac{e^{-v/2}}{1-e^{-2v}}=\frac{e^{v/2}}{2\sinh v}.
\]
For \(H\) only the compact integral \(-2\int_{\lambda-b}^{\lambda+b}F(v)C_H(v)\,dv\) remains. With \(x=(v-\lambda)/a\) and evenness of \(q\), the integral is
\[
 -2\int_0^4 q(x)\cos(cax)\big[F(\lambda+ax)+F(\lambda-ax)\big]\,dx.
\]
For \(W\), the portion above \(b\) is the closed expression \(2m(\operatorname{arctanh}y+\arctan y)\), with \(y=e^{-b/2}\), since \(\int_b^\infty F(v)\,dv=2\int_0^y (1-y'^4)^{-1}\,dy'\). The compact portion after \(v=ax\) is
\[
 4\int_0^4 F(ax)\,[1/3-q(x)\cos(cax)]\,dx .
\]
The absolute contribution from \(0\le x\le\delta=2^{-40}\) is less than \(3000\delta^2\). Indeed \(0\le q(x)\le1/3\) on the central piece, \(1/3-q(x)\le x^2/8\), and \(1-\cos(8x)\le32x^2\). On \(0<ax\le b\) one has \(F(ax)\le1/(ax)\) using \(\sinh v\ge v\) and \(e^{b/2}<2\). Thus the deleted interval contributes at most \(2a^{-1}(1/8+32/3)\delta^2<3000\delta^2\). The replay uses rigorous complex-ball integration on the two polynomial pieces for each function. Each component integral has a ball radius below \(2^{-85}\), and the reported rational endpoints include the small-interval allowance. [Digamma integral][psi] · [Arb rigorous integration][integral]

| Quantity | Lower endpoint | Upper endpoint |
| --- | ---: | ---: |
| \(P_W\) | 0.000935672283197 | 0.000935672283198 |
| \(A_W\) | 434.144951570399032 | 434.144951570399033 |
| \(P_H\) | 0.002146579435120 | 0.002146579435121 |
| \(A_H\) | −0.000107627263846 | −0.000107627263845 |
| \(K\) | 57.642720362031502 | 57.642720362031503 |
| \(D_*\) | 434.145887242682229 | 434.145887242682230 |
| \(S_*\) | −57.640681409860227 | −57.640681409860226 |

The pole plus gamma contribution \(P_H+A_H\) is positive. The negative prime-19 term determines the sign of the harmonic even after accounting for the truncations in the next section.

## Finite ordinates and truncation

For \(T>c\) write \(D_T=2\sum_{0<\gamma\le T}W(\gamma)\) and \(S_T=2\sum_{0<\gamma\le T}H(\gamma)\) with multiplicity. The factor 2 includes the negative ordinates and cancels in the ratio. For \(T=2048,8192\) the replay generates ordered, disjoint critical-line ordinate balls for the first 8,050 zeros and checks the total zero count at each cutoff independently. The included and following boxes strictly straddle each cutoff. Equality of the count with the number of distinct included boxes proves that the prescribed finite sums include every zero with its multiplicity. The numerical results are finite and use no full RH assumption. [FLINT zero isolation and count documentation][flint]

| \(T\) | \(D_T\) | \(S_T\) | Mean minus \(145/162\) |
| ---: | --- | --- | --- |
| 2048 | \([434.085823010493003,434.085823010493004]\) | \([-57.634731962161805,-57.634731962161804]\) | \([-0.013932934078746,-0.013932934078745]\) |
| 8192 | \([434.145574718349512,434.145574718349513]\) | \([-57.640653265068282,-57.640653265068281]\) | \([-0.013932447731939,-0.013932447731938]\) |

For the explicit comparison, let \(N(t)\) be the count of positive ordinates through \(t\), and write
\[
 N(t)=\frac{t}{2\pi}\log\frac{t}{2\pi e}+R(t),\qquad
 |R(t)|\le R_0(t)=\tfrac25\log t+10\quad(t\ge e).
\]
Corollary 1.2 of Hasanalizade–Shen–Wong gives this bound using \(\log\log t\le\log t\). Stieltjes integration by parts gives \(\sum_{\gamma>T}\gamma^{-4}=-N(T)T^{-4}+4\int_T^\infty N(t)t^{-5}\,dt\). The main term equals \([\log(T/(2\pi))+1/3]/(6\pi T^3)\). The error is at most \([2R_0(T)+1/10]T^{-4}\) by integrating \(R_0\). In particular, using \(\pi>3,\ \log6>7/4,\ \log2<7/10\), for \(T=2^k\), \(k\ge11\), and \(\ell=7k/10\), the following rational bound suffices:
\[
 Z(T)=\frac{1}{T^3}\left[\frac{\ell-17/12}{18}
             +\frac{\tfrac73(\tfrac25\ell+10)+\tfrac8{45}}{T}\right].
\]
The error part uses the same conservative constants as the earlier vortex calculation. [Explicit zero count, Corollary 1.2][zcount] · [Earlier cutoff calculation][vortex]

For \(\gamma>T\), \(\gamma-c\ge(1-c/T)\gamma\) and \(\gamma+c\ge\gamma\). With \(|\sin u|\le1\) on the real line, the omitted real window mass, summing both signs, is at most
\[
 E(T)=2a^{-4}\big[(1-c/T)^{-4}+1\big]Z(T).
\]
For \(|\operatorname{Im}z_\rho|\le1/2\), the same bounds on the modulus of each shifted denominator hold with \(|\gamma|\). The sine bound becomes \(\cosh(a/2)\), whose fourth power is less than 2, and \(|\cos(\lambda z_\rho)|\le\cosh(\lambda/2)<3\). Therefore the complex sums have truncation errors at most \(2E(T)\) for \(D_*\) and \(6E(T)\) for \(S_*\). This proves
\[
 \frac{\sum_{0<\gamma\le T} W(\gamma)P_s(\gamma)}
      {\sum_{0<\gamma\le T} W(\gamma)}
 = \frac{145}{162}+\frac{17}{162}\,
     \frac{P_H+A_H-K+\varepsilon_H}{P_W+A_W+\varepsilon_W},
 \quad |\varepsilon_H|\le6E(T),\quad |\varepsilon_W|\le2E(T)
\]
at both verified cutoffs. The formula and these count-based strip bounds alone enclose the finite bias in \([-0.014519307617765,-0.013347669212644]\) at 2048 and \([-0.013934168455311,-0.013930720568166]\) at 8192. Those enclosures use the finite line check at each cutoff and apply regardless of the real parts of the higher zeros.

A tighter comparison can use the published Platt–Trudgian finite verification through \(V=2^{40}\), below their certified height. Here \(E(V)<1.193\times10^{-27}\), so
\[
 |S_* - S_T|\le E(T)+6E(V).
\]
There is also a smaller bound from window positivity. For \(T<|\gamma|\le V\) the omitted real harmonic is bounded in absolute value by the corresponding positive window mass. That mass differs from \(D_*-D_T\) by at most \(2E(V)\). Therefore \(|S_*-S_T|\le D_*-D_T+8E(V)\). This latter estimate uses the computed denominator from the finite zero sum, whereas the count-based estimate is independent of the computed sums. [Published finite line verification, Theorem 1][platt]

| \(T\) | \(P_H+A_H-S_T\) | Difference from \(K\) | Count bound with \(V\) | Bound from window mass |
| ---: | --- | --- | ---: | ---: |
| 2048 | \([57.636770914333079,57.636770914333080]\) | \([-0.005949447698423,-0.005949447698422]\) | 0.386817174840857 | 0.060064232189227 |
| 8192 | \([57.642692217239556,57.642692217239557]\) | \([-0.000028144791946,-0.000028144791945]\) | 0.001138294799278 | 0.000312524332717 |

The infinite real-ordinate sums for \(W,H\) differ from \(D_*,S_*\) by at most \(3E(V),7E(V)\), respectively, from the real and strip estimates beyond \(V\). These bounds enclose the infinite real-ordinate bias in \([-0.013932444505459,-0.013932444505458]\). The finite biases above come from their own enumerated sums.

## Replay and the four open problems

Use Python 3.12.13 and python-flint 0.9.0 (FLINT 3.6.0). The replay regenerates the zero balls locally and evaluates the prime side separately. The certificate gives integer interval endpoints in units of \(10^{-15}\), with a separate exact rational bound for \(E(V)\). Run the following from this directory.

~~~sh
python3 -B replay.py | diff - certificate.json
~~~

The weighted average has a direct interpretation in the pinned neutral shell model. Draw a positive zero ordinate with probability proportional to \(W\) within the certified cutoff. Supply that ordinate as the dimensionless clock to the coherent grounded site evolution and measure the projector for the prepared site. The mean of the Bernoulli return probability is the computed statistic. The carrier \(\log19\) follows from the site’s eigenvalue ratio. The clock-to-ordinate map and the window are prescribed inputs. The earlier Landau result gives a large-height average, and the earlier vortex certificate isolates \(19^3\) for a different observable. The present comparison gives the finite sign and error budget for the native site return itself. [Preparation and clock conversion][shell] · [Landau result][landau] · [Prior vortex result][vortex]

- **Q1.** A common action still has to derive charged matching thresholds, higher-loop gauge terms, Higgs mass and electroweak scale. The computed spectrum at this site is neutral.
- **Q2.** A four-dimensional chiral Weyl operator, an index and a non-doubling argument must establish the unique three-family count. The site calculation tracks a scalar return on a grounded graph.
- **Q3.** Yukawa matrices, mixing, the neutrino mass operator and the baryon-violation selection rule require charged matrix elements derived from the common action.
- **Q4.** A Lorentzian continuum limit must yield a massless helicity-two sector, the gravitational normalization, and the positive vacuum scale from that action. The return uses a fixed shell and prescribed evolution.

All four questions remain open. A further derivation would have to obtain the neutral preparation, clock sampling and their coupling to the charged and gravitational sectors from the same microscopic action. [Original four problems][questions]

[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/25d395cd3faf22201aeae71fa98057a7de286c45/experiments/ch39-omega-research/standalone/ch39-grounded-site-return/README.md
[landau]: https://github.com/the-omega-institute/trureturing-experiments/blob/25d395cd3faf22201aeae71fa98057a7de286c45/experiments/ch39-omega-research/replay/ch39-landau-ordinate-density-correction.md
[vortex]: https://github.com/the-omega-institute/trureturing-experiments/blob/25d395cd3faf22201aeae71fa98057a7de286c45/experiments/ch39-omega-research/replay/ch39-vortex-prime19-finite-zero-bias.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[gw]: https://arxiv.org/abs/1309.1526v1
[zcount]: https://arxiv.org/abs/2107.06506v1
[platt]: https://arxiv.org/abs/2004.09765v1
[psi]: https://dlmf.nist.gov/5.9.E16
[flint]: https://github.com/flintlib/flint/blob/v3.6.0/doc/source/acb_dirichlet.rst#zeros-of-the-riemann-zeta-function
[integral]: https://github.com/flintlib/flint/blob/v3.6.0/doc/source/acb_calc.rst
