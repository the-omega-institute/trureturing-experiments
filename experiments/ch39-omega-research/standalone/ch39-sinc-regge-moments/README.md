# Sinc windows for Regge moments and prime-19 isolation

Keep the center \(c=1024\), scale \(s=128\), and the grounded neutral return \(P(t)=(145+17\cos(t\log 19))/162\). For positive integers \(m\), put
\[
W_m(t)=\operatorname{sinc}^{2m}((t-c)/s)
       +\operatorname{sinc}^{2m}((t+c)/s),\qquad
\operatorname{sinc}(0)=1,\qquad \operatorname{sinc}(x)=\sin(x)/x\ (x\ne0).
\]
The pinned window is \(W_2\). Over the actual positive zeta ordinates, the pinned bare Regge coefficient has a finite \(p\)th moment under \(W_m\) exactly when \(p<m-\tfrac12\), for real \(p>0\). The modulated Guinand–Weil prime-power sum contains exactly one term for \(1\le m\le7\). Both requirements hold exactly when \(1\le m\le7\) and \(p<m-\tfrac12\). For variance the intersection is \(3\le m\le7\), and \(m=3\) is the first. The tail and Fourier results are written proofs. The finite neutral means below have directed numerical enclosures. [Prescribed window and return][neutral] · [Bare Regge coefficient and matching][regge]

## Moments over all actual zeros

Let \(\gamma\) run over all positive imaginary parts of nontrivial zeta zeros, with multiplicity. Use the probability mass proportional to \(W_m(\gamma)\). In the pinned bare, dimensionless Einstein coefficient,
\[
 b(\gamma)=\frac{2\pi}{3\sqrt5/2}\left(\frac{v}{g_{\rm low} M_P}\right)^2
 \left(\gamma^2+30+\frac14+\frac{2}{15}\right),
\]
the matched prefactor can depend on \(\gamma\). The pinned result bounds the cubic response \(\epsilon\) inside \((4.60,4.61)\times10^{-5}\) over \(0\le u\le1\), and \(v/g_{\rm low}\propto\epsilon^{260/7}\) at the fixed matching inputs. Thus the prefactor has strictly positive, finite uniform bounds, and \(b(\gamma)\asymp \gamma^2\) for large \(\gamma\). The ordinate prescription applies throughout the critical strip. [Matching and response bounds][regge]

For \(t\ge2c\) both sinc denominators in absolute value lie between \(t/(2s)\) and \(3t/(2s)\). Write \(x=(t-c)/s\), so the second sine has argument \(x+16\). The identity
\[
\sin^2 x+\sin^2(x+16)=1-\cos(16)\cos(2x+16)
\]
bounds this sum below by \(1-|\cos(16)|>0\), since \(16/\pi\) is irrational. Convexity gives \(A^m+B^m\ge 2^{1-m}(A+B)^m\) for \(A,B\ge0\). Combining the lower and upper bounds gives \(W_m(t)\asymp t^{-2m}\) for each fixed \(m\). This also explains why sine values at individual zeros require no distribution hypothesis.

The unconditional Riemann–von Mangoldt count gives \(N(2T)-N(T)\asymp T\log T\). For \(T=2^j\) large, the block \(T<\gamma\le2T\) contributes a quantity comparable to \(j\,2^{j(1+2p-2m)}\) to \(\sum_\gamma W_m(\gamma)b(\gamma)^p\). The normalizer is finite and positive by the same estimate with \(p=0\). The series converges when the exponent is negative. At equality the block is comparable to \(j\), so the moment diverges there as well. The argument includes off-line zeros by their ordinates and uses neither RH nor spacing assumptions. [Zero count][count]

The first moment is finite for \(m\ge2\). Once the first moment exists, \(b(\gamma)\to\infty\) makes \(|b-\mathbb E b|^p\) comparable to \(b^p\) on the tail. At \(m=1\) the mean itself diverges. At \(m=2\) the variance is infinite with finite mean. At \(m\ge3\) it is finite.

## The two Fourier packets

Use the angular-frequency convention \(C_f(\xi)=(2\pi)^{-1}\int_{\mathbb R}f(t)e^{-it\xi}\,dt\). Set \(a=1/s\) and \(\lambda=\log 19\). The uniform density \(u_a=\mathbf 1_{[-a,a]}/(2a)\) has characteristic integral \(\operatorname{sinc}(at)\), so \(g_m=u_a^{*2m}\). The convolution is continuous for \(2m\ge2\), strictly positive on \((-B_m,B_m)\) by the positive-length overlap of the convolution intervals, and zero at the endpoints and outside, with \(B_m=2ma=m/64\). Translation and modulation give
\[
\begin{aligned}
 C_{W_m}(\xi)&=2g_m(\xi)\cos(c\xi),\\
 C_{W_m\cos(\lambda\,\cdot)}(\xi)
 &=g_m(\xi-\lambda)\cos(c(\xi-\lambda))
   +g_m(\xi+\lambda)\cos(c(\xi+\lambda)).
\end{aligned}
\]
The tests are entire and decay as \(O((1+|\operatorname{Re} t|)^{-2m})\) on every fixed horizontal strip. The explicit formula therefore applies for every \(m\ge1\), with the contribution at \(n=p^k\) equal to \(-2\log(p)C_f(\log n)/\sqrt n\). Its infinite zero-side sum uses complex zero parameters \((\rho-\tfrac12)/i\). The all-height moment proof and finite neutral means use real ordinates. [Guinand–Weil formula, Lemma 5][gw] · [Pinned angular convention][neutral]

The packet centered at \(+\lambda\) admits the integers
\[
 \left\lfloor 19e^{-m/64}\right\rfloor+1\ \le n\le\
 \left\lceil 19e^{m/64}\right\rceil-1,\qquad n\ge2.
\]
Only \(n=p^k\) contributes a von Mangoldt coefficient. The endpoints cannot be integers because \(e^{\pm m/64}\) is transcendental by the Hermite–Lindemann theorem. The spline would be zero at an endpoint even for a continuous-frequency test placed there. A cosine zero at \(\log(n/19)\) would give \(n/19=e^{q\pi}\), where \(q=(2k+1)/(2c)\) is a nonzero rational. Taking \(\log(-1)=i\pi\) writes \(e^{q\pi}\) as a value of \((-1)^{-iq}\), which is transcendental by Gelfond–Schneider. This excludes exact cosine zeros at every such argument, and the same reasoning covers the rational ratios \(19n\) of the other packet. [Transcendence theorems][baker]

| \(m\) | Integers \(n\ge2\) in the positive-centered packet | Prime powers |
| ---: | :--- | :--- |
| 1–3 | 19 | 19 |
| 4–6 | 18, 19, 20 | 19 |
| 7 | 18, 19, 20, 21 | 19 |
| 8–9 | 17, 18, 19, 20, 21 | 17, 19 |
| 10 | 17–22 | 17, 19 |
| 11–12 | 16–22 | \(2^4,17,19\) |
| 13 | 16–23 | \(2^4,17,19,23\) |

For \(m\le12\) the other packet misses all positive arguments, so at \(m=8,\ldots,12\) both 17 and 19 contribute. For every \(m\ge13\), 23 lies strictly inside the positive-centered packet. Both cosine factors at \(\log23\) are positive, enclosed respectively by \([0.651058691815380,0.651058691815381]\) and \([0.707354597272719,0.707354597272720]\). Thus its coefficient stays positive even if the packets overlap. The coefficient at 19 also stays positive. For \(x\ge0\), \(g_m(x)\le g_m(0)\) since \(g_m\) is symmetric and nonincreasing on \([0,\infty)\). To see the monotonicity, start with \(u_a\) and note that convolution with \(u_a\) has derivative \((f(x+a)-f(x-a))/(2a)\) almost everywhere. For even \(f\) decreasing in \(|x|\), that derivative is nonpositive. The term from the packet centered at \(-\lambda\) has modulus at most \(g_m(2\lambda)|\cos(2c\lambda)|<g_m(0)\), using the same transcendence argument with a nonzero rational multiple of \(\pi\) if the cosine has modulus 1. Hence cancellation cannot restore prime-19 isolation. The unmodulated transform first admits a prime power at \(m=45\), when 2 enters, and the two modulated packet intervals first overlap at \(m=189\). [Band and cosine enclosures](certificate.json)

Consequently the joint range for any real \(p>0\) consists of the integers \(\lfloor p+\tfrac12\rfloor+1\le m\le7\). For \(p\ge13/2\) the joint range is empty.

## Finite neutral return

Within each cutoff \(T\), sum over the same actual positive zeros for both windows and keep \(P\) fixed. The mean is \(M_m(T)=\sum_{\gamma\le T}W_m(\gamma)P(\gamma)/\sum_{\gamma\le T}W_m(\gamma)\). The signed change is \(M_3(T)-M_2(T)\). Both normalizers are certified positive.

| \(T\) | Positive zeros | \(M_2(T)\) | \(M_3(T)\) | \(M_3(T)-M_2(T)\) |
| ---: | ---: | :--- | :--- | :--- |
| 2048 | 1,561 | \([0.881128794316315,0.881128794316317]\) | \([0.881135235546835,0.881135235546837]\) | \([0.000006441230519,0.000006441230521]\) |
| 8192 | 8,049 | \([0.881129280663122,0.881129280663124]\) | \([0.881135241607919,0.881135241607920]\) | \([0.000005960944795,0.000005960944798]\) |

The replay checks the fixed height-pair table's SHA-256 and uses its actual-ordinate column. Each stored integer \(k\) supplies the whole closed box \([k,k+1]2^{-48}\). FLINT regenerates distinct critical-line isolates, checks consecutive isolates straddle each cutoff and independently obtains the total strip count there. The counts certify completeness and multiplicity for the finite calculation. At 192-bit precision, Arb evaluates the two sums and their difference on the input boxes. Integer endpoints in the certificate are outward bounds in units of \(10^{-15}\). The calculation uses only finite zero data. [Pinned height format and origin check][heights] · [FLINT zero isolation and counting][flint]

Use Python 3.12.13 and python-flint 0.9.0 with FLINT 3.6.0. From this experiment directory in a checkout with the pinned commit:

~~~sh
heights_path=experiments/ch39-omega-research/standalone/ch39-grounded-return-smooth-hypercharge/heights.u64be
git show "9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb:$heights_path" > heights.u64be
python3 -B replay.py heights.u64be > replayed.json && diff -u certificate.json replayed.json
~~~

## Scope in the four original questions

- Q1 still requires gauge matching thresholds, higher-loop terms, and the Higgs mass and hierarchy from the common action. The finite statistic uses a neutral site preparation.
- Q2 still requires the non-doubling four-dimensional chiral operator and a unique three-family index or cohomology result. The probability law here samples a scalar ordinate.
- Q3 still requires Yukawa matrices, mixing, the neutrino operator, and a derivation of the baryon-violation selection rule or rate. The return here involves the two eigenvalues in one neutral site state.
- Q4 gains a criterion for finite fluctuations of the pinned bare Einstein coefficient under a prescribed sampling law. The common action must still supply the law and the Regge coupling, produce a Lorentzian helicity-two limit, and derive \(G_N\) and the positive vacuum scale. The integer 3 is a threshold in this family of windows.

[Original four questions][four]

[neutral]: https://github.com/the-omega-institute/trureturing-experiments/blob/31a3360bbac4e72767b4f10b344f66482c8b2904/experiments/ch39-omega-research/standalone/ch39-grounded-site-prime19-window/README.md
[heights]: https://github.com/the-omega-institute/trureturing-experiments/blob/9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb/experiments/ch39-omega-research/standalone/ch39-grounded-return-smooth-hypercharge/README.md#portable-replay-and-evidence
[regge]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros/README.md
[count]: https://arxiv.org/abs/2107.06506v1
[gw]: https://arxiv.org/abs/1309.1526v1
[baker]: https://doi.org/10.1017/CBO9780511565977
[flint]: https://github.com/flintlib/flint/blob/v3.6.0/doc/source/acb_dirichlet.rst#zeros-of-the-riemann-zeta-function
[four]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
