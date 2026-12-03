# Smooth zero displacements and the five hypercharge harmonics of the grounded return

For the pole-grounded nineteen-site Behrend shell, the actual-zero return mean is about \(0.881129\), compared with \(0.895061\) for the same ordinals on the exact smooth Riemann–von Mangoldt grid. The signed first-order term accounts for about \(89.8\%\) of the decrease at both cutoffs. At the five physical charge magnitudes, the finite return distinguishes scaling the entire readout clock from multiplying just the carrier. Only \(q=1\) isolates 19. When the window is scaled with the clock, the \(q=2,4,6\) biases have opposite signs to the calculation retaining \(19^q\), the pole and the gamma terms. [Finite certificate](finite.json) · [Explicit-formula certificate](sources.json)

## Fixed preparation and smooth comparison

Use the state \(e_s\) at \(s=(13,13,23)\). In the pinned unit-modulus hopping model, \(L=\tfrac12 D^*\operatorname{ad}_H^2D\), where \(Df=\operatorname{diag}f\). It has conductances \(|H_{ij}|^2\). Clamping the pole gives the positive Dirichlet matrix \(B\). The state \(e_s\) has squared spectral weights \(1/18\) at eigenvalue 1 and \(17/18\) at eigenvalue 19. Applying \(B^{it}\) and measuring return to \(e_s\) gives
\[
 P(t)=\frac{145+17\cos(t\log 19)}{162}.
\]
The prescribed weight is \(W(t)=\operatorname{sinc}^4((t-1024)/128)+\operatorname{sinc}^4((t+1024)/128)\), with \(\operatorname{sinc}x=\sin x/x\) and its continuous value 1 at zero. The constant \(145/162\) is the carrier's phase-average return. [Charged origin of the grounded matrix][charged] · [Original window and return][original]

Write \(\gamma_n\) for the \(n\)-th positive zeta-zero ordinate, counting multiplicity. The pinned midpoint convention takes the increasing-branch solution of \(1+\vartheta(g_n)/\pi=n-\tfrac12\), where
\[
 \vartheta(t)=\operatorname{Im}\log\Gamma(\tfrac14+it/2)-\tfrac t2\log\pi
\]
uses the branch continuous from the real axis. The log-leading approximation to \(1+\vartheta(t)/\pi\) is \(\tfrac{t}{2\pi}(\log(t/(2\pi))-1)+7/8\). Its Lambert \(W\) inverse seeds the search for \(n\ge2\). The certificate brackets roots of the exact theta equation. Both sums use exactly the first \(N(T)\) ordinals, for \(T=2048,8192\). [Pinned exact-theta midpoint convention][smooth] · [Pinned seed and root check][control]

Let \(M_s=\sum_n W(g_n)P(g_n)/\sum_n W(g_n)\), \(M_a=\sum_n W(\gamma_n)P(\gamma_n)/D_a\) and \(D_a=\sum_n W(\gamma_n)\). With \(F_s=W(P-M_s)\) and \(\Delta_n=\gamma_n-g_n\), the identity \(\sum_n F_s(g_n)=0\) gives
\[
 M_a-M_s
 = \frac{\sum_n [F_s(\gamma_n)-F_s(g_n)]}{D_a}
 = L+R,\qquad
 L=\frac{\sum_n \Delta_n F_s'(g_n)}{D_a}.
\]
The signed remainder is \(R=D_a^{-1}\sum_n\Delta_n^2\int_0^1(1-u)F_s''(g_n+u\Delta_n)\,du\). The replay encloses \(R\) by subtraction from the exact finite difference. The derivative includes the window term \(W'(P-M_s)\) and the carrier term \(WP'\).

| \(T\) | Ordinals | \(M_a\) | \(M_s\) | \(M_a-M_s\) | \(L\) | \(R\) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2048 | 1,561 | 0.881128794316 | 0.895061298393 | −0.013932504076 | −0.012512833250 | −0.001419670826 |
| 8192 | 8,049 | 0.881129280663 | 0.895061350398 | −0.013932069735 | −0.012512537828 | −0.001419531907 |

The smooth-grid offsets from \(145/162\) are about \(-4.3000\times10^{-7}\) and \(-3.7800\times10^{-7}\). The signed residual is about \(-0.1420\) percentage points at both cutoffs. The prime-19 term at \(T=8192\) contributes about \(-0.013932947374\) to the actual mean, before the pole, gamma and truncation corrections below. The explicit formula and the displacement comparison describe the same arithmetic signal through two identities. The finite first-order displacement prediction leaves about \(10.2\%\) of the actual-minus-smooth shift in the remainder. [Fixed-point endpoints](finite.json) · [Prime-19 decomposition](sources.json)

## Charge magnitude and the two window arguments

The all-left-handed weights \(6Y\) of \(Q,u^c,d^c,L,e^c\) are \(1,-4,2,-3,6\). Raising the fixed-ordinate unitary \(B^{i\gamma}\) to the integer power gives \(B^{iq\gamma}\), so the site carrier has angular frequency \(q\log 19\). Since \(P\) and \(W\) are even, the readings use charge magnitudes. This is a neutral return measured after repeated coherent evolution. The charge assignment supplies the integers \(q\). A common action would have to derive an interaction that realizes this clock scaling for charged fields. [Pinned physical charge convention][charges] · [Neutral preparation][charged]

Put \(W_d(t)=W(dt)\), \(H_{q,d}(t)=W_d(t)\cos(qt\log19)\). The same window evaluated at time \(q\gamma\) has \(d=q\). The carrier-only comparison keeps \(d=1\). Set \(a=d/128\), \(c=1024/d\), and \(\lambda=q\log19\). In the angular Fourier convention \(C_f(v)=(2\pi)^{-1}\int_{\mathbb R} f(t)e^{-itv}\,dt\), the sinc convolution and translation give
\[
 C_{W_d}(v)=\frac{2}{a}\cos(cv)\,Q(v/a),\qquad
 C_{H_{q,d}}(v)=\frac{C_{W_d}(v-\lambda)+C_{W_d}(v+\lambda)}2 .
\]
Here \(Q\) is even, equals \((32-12x^2+3x^3)/96\) for \(0\le x\le2\), equals \((4-x)^3/96\) for \(2\le x\le4\), and vanishes outside \([-4,4]\). It is the convolution of four uniform densities on \([-1,1]\). In particular \(C_{W_d}(0)=2/(3a)\) and \(C_{H_{q,d}}(0)=0\). The denominator band misses \(\log 2\) since \(4a\le 3/16\). The positive numerator band is \(\lambda\pm4a\), so it includes the prime powers in the integer range bounded by \(19^q e^{\pm d/32}\). The code strictly brackets both endpoints. At \(q=1\) the gaps to the two neighboring integer logarithms are at least \(1/19\) and \(1/20\), so 19 is the only supported integer. For \(q>1\), segmented Eratosthenes marks the primes in the full band. Enumerating \(p^k\) for \(k\ge2\) over the same sieve's base primes \(p\le\sqrt{\text{upper endpoint}}\) captures all proper powers. [Fixed sinc transform and explicit formula][original] · [Band enumeration and verification](verify_sources.py)

| \((q,d)\) | Integer band | Other primes | Other proper powers | Actual mean at \(T=2048\) | Actual mean at \(T=8192\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| (1,1) | 19–19 | 0 | 0 | 0.881128794 | 0.881129281 |
| (2,2) | 340–384 | 8 | 1 | 0.899707271 | 0.899707207 |
| (3,3) | 6246–7533 | 143 | 2 | 0.892029105 | 0.892029107 |
| (4,4) | 115008–147673 | 2778 | 10 | 0.901421613 | 0.901421608 |
| (6,6) | 39002406–56748164 | 1003819 | 155 | 0.883363092 | 0.883363095 |
| (2,1) | 350–372 | 3 | 0 | 0.888076866 | 0.888077832 |
| (3,1) | 6648–7076 | 52 | 1 | 0.894705287 | 0.894705347 |
| (4,1) | 126312–134457 | 690 | 2 | 0.892853496 | 0.892853225 |
| (6,1) | 45598432–48539277 | 166282 | 28 | 0.901520786 | 0.901519711 |

## Explicit formula and finite source contributions

For either even test function \(f\), the Guinand–Weil formula sums \(f(z_\rho)\) at \(z_\rho=(\rho-1/2)/i\). Both test functions are entire and decay to fourth order in any fixed horizontal strip. The poles contribute \(2f(i/2)\). The gamma term, including the \(\log\pi\) part, is
\[
 A_f=(\psi(1/4)-\log\pi) C_f(0)
   +2\int_0^\infty \frac{e^{v/2}}{2\sinh v}\big[C_f(0)-C_f(v)\big]\,dv .
\]
The prime-power term for \(n=p^k\) is \(-2\log(p)C_f(\log n)/\sqrt n\). At \(n=19^q\) this is \(-2\log(19)/(3a\sqrt{19^q})\) for the harmonic. Each other atom uses its signed spline-cosine weight. Every band count excludes the one principal power in the two “other” columns. The gamma integrals use the two spline pieces. The part of the window integral above \(v=4a\) is evaluated by the elementary antiderivative of \(e^{v/2}/(2\sinh v)\). In the rescaled variable \(x=v/a\), the deleted interval \(0\le x\le2^{-40}\) contributes at most \(3000\,2^{-80}\). Indeed, \(Q(0)-Q(x)\le x^2/8\), \(1-\cos(8x)\le32x^2\) and \(e^{ax/2}/(2\sinh(ax))\le1/(ax)\) there. Integrating gives a bound \(2a^{-1}(1/8+32/3)\,2^{-80}\), with \(a\ge1/128\). [Guinand–Weil formula, Lemma 5][gw] · [Derivation of the gamma integral and real tail][original]

Let \(D_*,S_*\) be the complex-point sums of \(W_d,H_{q,d}\) and \(D_T,S_T\) their finite paired sums, with the latter equal to twice the positive-ordinate sums. The finite readout is \(145/162+(17/162)S_T/D_T\). Its source contributions use the common factor \(17/(162D_T)\) on every term in \(S_*\), together with the signed correction \(S_T-S_*\) multiplied by the same factor. The count bound in the pinned return gives \(Z(V)\ge\sum_{\gamma>V}\gamma^{-4}\) with \(V=2^{40}\). The two-sided real tail window mass above \(V\) is bounded by
\[
 E_d(V)=2(128/d)^4\big[(1-1024/(dV))^{-4}+1\big]Z(V).
\]
In the critical strip, the same tail bounds for \(W_d,H_{q,d}\) are \(2E_d(V),2\cosh(\lambda/2)E_d(V)\), respectively. Platt–Trudgian certifies the critical line up to \(V\). For \(T<|\gamma|\le V\), \(|H_{q,d}(\gamma)|\le W_d(\gamma)\). Applying these two estimates gives
\[
 |S_T-S_*|
 \le D_*-D_T+2\big(1+\cosh(\lambda/2)\big)E_d(V).
\]
This bound uses the directly certified finite denominator. The exact finite sums and the independent Fourier-side source weights agree within it. The finite computation uses the enumerated critical-line boxes and total counts at the two cutoffs. The Fourier-side tail comparison uses the published finite-height line verification and the all-height count bound. [Finite-height line verification, Theorem 1][line] · [Explicit zero count, Corollary 1.2][count]

The table reports normalized contributions at 8192, rounded in probability units. The constant \(145/162\) and the finite correction must be included to reconstruct each mean. Both cutoffs' individual terms and rigorous bounds are in the certificate. [Source intervals](sources.json)

| \((q,d)\) | \(19^q\) | Other primes | Other proper powers | Pole plus gamma | Absolute finite correction bound |
| --- | ---: | ---: | ---: | ---: | ---: |
| (1,1) | −0.013932947 | 0 | 0 | +0.000000493 | \(7.56\times10^{-8}\) |
| (2,2) | −0.003700603 | +0.008355944 | −0.000014838 | +0.000004975 | \(1.06\times10^{-8}\) |
| (3,3) | −0.000935268 | −0.002109898 | −0.000023296 | +0.000035840 | \(3.35\times10^{-9}\) |
| (4,4) | −0.000231241 | +0.005853030 | +0.000513571 | +0.000224519 | \(1.53\times10^{-9}\) |
| (6,6) | −0.000013668 | −0.018870262 | −0.000003758 | +0.007189054 | \(5.02\times10^{-10}\) |
| (2,1) | −0.003196437 | −0.003789608 | 0 | +0.000002149 | \(7.56\times10^{-8}\) |
| (3,1) | −0.000733313 | +0.000129591 | +0.000237974 | +0.000009365 | \(7.56\times10^{-8}\) |
| (4,1) | −0.000168234 | −0.001986281 | −0.000094811 | +0.000040822 | \(7.56\times10^{-8}\) |
| (6,1) | −0.000008854 | +0.005661117 | +0.000030095 | +0.000775627 | \(7.56\times10^{-8}\) |

At every higher \(q\) and for both windows, dropping the other arithmetic terms gives a range disjoint from the observed finite mean, even allowing the certified truncation bound. For \((6,6)\), the positive pole outweighs \(19^6\), while the other prime powers drive the actual bias below zero. For \((2,2)\) and \((4,4)\) the change is from negative to positive. The sign comparisons retain the pole, gamma and allowed tail correction in every case. [Finite comparisons at both cutoffs](sources.json)

## Portable replay and evidence

Run the commands in this directory. The finite certificate is reproduced using only Python's standard library. Each record of the 128,784-byte height table contains two big-endian unsigned 64-bit integers, in actual-zero then smooth order. An integer \(k\) stands for the closed dyadic enclosure \([k,k+1]2^{-48}\). The replay uses outward-rounded fixed-point operations on the \(2^{-112}\) grid and prints closed endpoints in units of \(10^{-12}\). Machin's identity bounds \(\pi\) by alternating rational arctangent sums. For \(\log 19=4\log 2+\log(19/16)\), the replay sums 40 terms of \(2\sum_{j\ge0} z^{2j+1}/(2j+1)\) for \(z=1/3,3/35\), with one-sided geometric remainder \(2z^{81}/(81(1-z^2))\). After subtracting an integer multiple of \(\pi/2\), sine and cosine have argument of absolute value at most 1. Taylor polynomials through degree 29 have error at most \(1/30!\). The central sinc and derivative use their series through the terms from degree 28 of sinc. The omitted derivative begins with \(30x^{29}/31!\) in magnitude and successive coefficients have ratio at most \(1/990\), giving error less than \(1/30!\) on \([-1,1]\). The finite bounds hold on the complete input boxes. [Rational replay](replay.py) · [Dyadic height table](heights.u64be) · [Pinned earlier rational alias check][alias]

~~~sh
python3 -B replay.py | diff -u finite.json -
~~~

The optional height check uses Python 3.12.13, python-flint 0.9.0 and FLINT 3.6.0. It independently obtains the first 8,050 critical-line boxes and total zero counts at both cutoffs. Distinct boxes and the total counts certify completeness and multiplicity. It checks each smooth enclosure's exact-theta endpoint signs. For \(t>0\), \(\operatorname{Re}\psi(1/4+it/2)\) is strictly increasing by the convergent series for \(\psi\), since each term \(- (k+1/4)/((k+1/4)^2+(t/2)^2)\) increases. Checking \(\vartheta'(14)>0\) and the endpoint signs identifies the unique rising-branch roots. The second command verifies the source intervals with Arb and prints the finite reconstructions. The SHA-256 of each band census is over big-endian 32-bit pairs \((n,p)\), increasing in \(n\) within the primes first and the proper powers second. All three programs exit nonzero on failed checks. [Height-origin verifier](verify_heights.py) · [Source verifier](verify_sources.py) · [FLINT zero isolation and counting][flint]

~~~sh
python3 -B verify_heights.py
python3 -B verify_sources.py | diff -u sources.json -
~~~

## Relation to the original four questions

The finite certificates quantify the arithmetic input for a prescribed preparation, clock and window. The four original questions remain open. Q1 needs a derivation of charged gauge matching, higher loops and the Higgs hierarchy from the common action. Q2 needs the interacting four-dimensional chiral Weyl measure and a unique three-family selection. Q3 needs the charged matrix elements for Yukawa spectra, mixing and the neutrino operator, plus an all-orders selection rule or rate calculation for baryon violation. Q4 needs a Lorentzian helicity-two continuum limit, the normalization of \(G_N\) and the positive vacuum scale. A shared derivation would also have to produce the grounding, the preparation and the sampling law while determining how this return enters the interacting theory. [Original four questions][four]

[original]: https://github.com/the-omega-institute/trureturing-experiments/blob/31a3360bbac4e72767b4f10b344f66482c8b2904/experiments/ch39-omega-research/standalone/ch39-grounded-site-prime19-window/README.md
[charged]: https://github.com/the-omega-institute/trureturing-experiments/blob/a96ad9f9abc5ed2239fe8ef0ec86e855974a0b1e/experiments/ch39-omega-research/standalone/ch39-charged-origin-of-prime-readout/README.md
[smooth]: https://github.com/the-omega-institute/trureturing-experiments/blob/9e0aa5abb133563be86d2c1f06043e0113fe4220/experiments/ch39-omega-research/replay/ch39-prime-power-smooth-residual.md
[control]: https://github.com/the-omega-institute/trureturing-experiments/blob/9e0aa5abb133563be86d2c1f06043e0113fe4220/experiments/ch39-omega-research/replay/ch39-smooth-count-gauge-control.py
[alias]: https://github.com/the-omega-institute/trureturing-experiments/blob/e470a6e0503b6276d4af282a49bebcf61906b3a1/experiments/ch39-omega-research/standalone/ch39-rational-prime-bit/README.md
[charges]: https://github.com/the-omega-institute/trureturing-experiments/blob/35b74b0658a98247b696e9889ff2b9668a5654c2/experiments/ch39-omega-research/replay/ch39-physical-hypercharge-wilson.md#hypotheses-and-index-convention
[gw]: https://arxiv.org/abs/1309.1526v1
[line]: https://arxiv.org/abs/2004.09765v1
[count]: https://arxiv.org/abs/2107.06506v1
[flint]: https://github.com/flintlib/flint/blob/v3.6.0/doc/source/acb_dirichlet.rst#zeros-of-the-riemann-zeta-function
[four]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
