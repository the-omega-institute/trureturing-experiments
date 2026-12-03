# Bare Regge fluctuations in the prime-19 zero window

For the double \(\mathrm{sinc}^4\) window, averaging the dimensionless bare inverse Newton coefficient \(b\) over the actual positive zeta-zero ordinates gives a finite mean and infinite variance. This holds with weights \(W_4\) and with weights \(W_4P_{19}\), each normalized over all positive ordinates with analytic multiplicity. The coupling tail is \(A x^{-3/2}\log x\) to leading order, and the first nonanalytic term in its Laplace transform is \(+2\sqrt{\pi}A s^{3/2}\log(1/s)\). Raising the power to six at the same centers and scale gives finite variance while retaining just the prime 19 in the shifted packet. The asymptotics are a written proof for the stated model, with directed Arb enclosures for the numerical quantities. The results concern the global scalar source conjugate to \(b\). [Window and shell return][window] · [Bare Regge prescription][regge] · [Replay](replay.py) · [Certificate](certificate.json) · [SHA-256 digests](SHA256SUMS)

## Probability law and moment threshold

For \(r\in\{4,6\}\) put \(a=1/128\), \(c=1024\), \(\lambda=\log19\), and \(\operatorname{sinc}(y)=\sin(y)/y\), continued by 1. Use
\[
 W_r(t)=\operatorname{sinc}^r(a(t-c))+\operatorname{sinc}^r(a(t+c)),\qquad
 P_{19}(t)=(145+17\cos(\lambda t))/162.
\]
Write \(\phi(t)=d+e\cos(\lambda t)\) with \((d,e)=(1,0)\) or \((145/162,17/162)\), and \(Z=\sum_{\gamma>0}W_r(\gamma)\phi(\gamma)\). Each occurrence of an ordinate \(\gamma\) has probability \(W_r(\gamma)\phi(\gamma)/Z\). Thus a repeated ordinate contributes its multiplicity. The tilt satisfies \(64/81\le P_{19}\le 1\).

In the pinned cubic bridge, \(b(t)=k(t^2+1823/60)[E_{\rm cub}(u(t))/E_{\rm cub}(1)]^{520/7}\), where \(u(t)=1-1/[2(t^2+1/4)]\). The normalization is
\[
 k=\frac{4\pi}{3\sqrt5}
    \left[\frac{v(1)}{M_P g_{\rm low}(1)}\right]^2
   = 1.893475502664000\ldots\times10^{-8}.
\]
Here \(v(1),g_{\rm low}(1)\) are the pinned one-loop fit at \(u=1\) with \(g_{10}/g_5=1\), \(g_i(1\,{\rm TeV})=(0.467453,0.63811,1.0583)\) and \(M_P=1.22089\times 10^{19}\,{\rm GeV}\). The matching relations give \(v/g_{\rm low}\propto E_{\rm cub}^{260/7}\). The positive rational response has a nonzero denominator on \([0,1]\) and is increasing there. Taylor expansion at \(u=1\) gives \(b(t)=kt^2+O(1)\), and monotonicity gives \(b(t)\le k(t^2+1823/60)\) for \(t\ge14\). The phase and observable are defined by the ordinate alone. [Matching and monotonicity][regge]

For \(y=at\), let \(s_\pm=\sin^2(y\pm8)\). Then \(s_-+s_+=1-\cos(2y)\cos16\). Convexity gives
\[
 s_-^2+s_+^2\ge (1-|\cos16|)^2/2>0,\qquad
 s_-^3+s_+^3\ge (1-|\cos16|)^3/4>0.
\]
For \(|t|\ge2c\), the two shifted denominators have magnitudes between \(a|t|/2\) and \(3a|t|/2\). It follows that \(W_r(t)\asymp |t|^{-r}\) uniformly there. The Riemann–von Mangoldt count is
\[
 N(T)=N_0(T)+O(\log T),\qquad N_0(T)=\frac{T}{2\pi}\left(\log\frac{T}{2\pi}-1\right).
\]
Each dyadic block \((T,2T]\) has \(\asymp T\log T\) actual ordinates. In particular \(Z\) is positive and finite, and the contribution of such a block to \(\mathbb E b^p\) is \(\asymp T^{2p-r+1}\log T\). Hence \(\mathbb E b^p<\infty\) exactly for \(p<(r-1)/2\). This also covers negative moments since \(b\) is positive with a positive lower bound on the support. At the endpoint the truncated moment grows as \((\log T)^2\), with the coefficient below. In particular, for \(r=4\), \(b\) has a mean and the fourth moment of the height diverges along with \(\mathbb E b^2\). The sixth power gives \(\mathbb E b^2<\infty\) and \(\mathbb E b^3=\infty\). [Explicit zero count][count]

## Tail over actual zero ordinates

Set \(f(t)=[\sin^r(at-8)+\sin^r(at+8)]\phi(t)\). Its constant Fourier coefficient is \(f_0=d m_r\), with \(m_r=2\binom{r}{r/2}/2^r\), so \(m_4=3/4\) and \(m_6=5/8\). At fixed nonzero frequency \(\xi\), the unconditional ordinate form of Landau's estimate is
\[
 \sum_{0<\gamma\le T} e^{i\xi\gamma}
 =-\frac{\Lambda(e^{|\xi|})}{2\pi e^{|\xi|/2}}T
   +O_\xi(T/\log T),
\]
where \(\Lambda(x)=0\) away from positive integer prime powers. The nonconstant frequencies of the sine powers are nonzero rational multiples of \(a\), hence their exponentials are transcendental by the Hermite–Lindemann theorem. Frequencies translated by \(\pm\lambda\) and with nonzero rational offset also exponentiate in absolute value to a nonzero algebraic factor times a transcendental exponential. The only prime-power frequencies are \(\pm\lambda\), each with coefficient \(e m_r/2\). Therefore
\[
 \sum_{0<\gamma\le T}f(\gamma)
 =f_0 N_0(T)-\kappa T+O(T/\log T),\qquad
 \kappa=\frac{e m_r\lambda}{2\pi\sqrt{19}}.
\]
The argument uses the original actual-ordinate sum, with zeros counted across the whole critical strip. [Ford–Zaharescu, Lemma 2 and proof of (3.8)][landau]

Since \(W_r(t)\phi(t)=a^{-r}t^{-r}f(t)+O(t^{-r-1})\) for large positive \(t\), Stieltjes integration by parts gives
\[
 \Pr(\gamma>T)=\frac{a^{-r}T^{1-r}}{Z(r-1)}
 \left[\frac{f_0}{2\pi}
       \left(\log\frac{T}{2\pi}+\frac1{r-1}\right)
       -\kappa+O(1/\log T)\right].
\]
Indeed integrating \(t^{-r}\) against the two displayed main terms uses the density \(f_0\log(t/(2\pi))/(2\pi)-\kappa\). The zero-sum error contributes a boundary term and an integral bounded by \(O(T^{1-r}/\log T)\), and the replacement error in the weight is \(O(T^{-r}\log T)\) by the zero count.

Define \(\alpha=(r-1)/2\) and
\[
 A=\frac{a^{-r}d m_r k^\alpha}{4\pi(r-1)Z},\qquad
 B=-\log k-2\log(2\pi)+\frac{2}{r-1}-2\frac ed\frac{\log19}{\sqrt{19}}.
\]
For the dimensionless \(x\to\infty\),
\[
 \boxed{\Pr(b>x)= A x^{-\alpha}\bigl(\log x+B+O(1/\log x)\bigr).}
\]
Replacing the coupling cutoff by \(T=\sqrt{x/k}\) changes only a height interval of width \(O(1/T)\), because \(b(t)=kt^2+O(1)\). This interval contains \(O(\log T)\) ordinates by Riemann–von Mangoldt, so the probability error is \(O(T^{-r}\log T)\). This establishes regular variation of index \(-\alpha\) with the stated normalization and logarithmic factor. The tilt affects \(A\) through \(d/Z\), and changes \(B\) by the prime-19 term. Layer integration gives \(\mathbb E[b^\alpha{\bf1}_{b\le x}]\sim \alpha A(\log x)^2/2\), or equivalently
\[
 \mathbb E[b^\alpha{\bf1}_{\gamma\le T}]
 \sim \frac{a^{-r}d m_r k^\alpha}{4\pi Z}(\log T)^2 .
\]
For \(r=4\), the same count integrated against \(W_4(t)b(t)^2\phi(t)\) gives \(\operatorname{Var}(b\mid\gamma\le T)\sim a^{-4}f_0 k^2 T\log T/(2\pi Z)\). Here the unnormalized second moment equals \(a^{-4}k^2\sum_{0<\gamma\le T}f(\gamma)+O((\log T)^2)\), the cutoff normalization tends to \(Z\), and the cutoff means converge.

## Scalar Laplace response

Let \(L(s)=\mathbb E e^{-s b}\), \(s\ge0\), and \(n=\lfloor\alpha\rfloor\). Write \(\psi=\Gamma'/\Gamma\). The expansion through the first nonanalytic order is
\[
 L(s)=\sum_{j=0}^n\frac{(-s)^j}{j!}\mathbb E b^j
  -\Gamma(1-\alpha)A s^\alpha
     \bigl[\log(1/s)+B+\psi(1-\alpha)+o(1)\bigr],\qquad s\downarrow0 .
\]
To see this, use \(L(s)=1-s\int_0^\infty e^{-s x}\Pr(b>x)\,dx\). Subtract the finite moment terms and set \(u=sx\). The kernel is \(Q_1(u)=1-e^{-u}\) for \(n=1\), or \(Q_2(u)=e^{-u}-1+u\) for \(n=2\), with sign \((-1)^{n+1}\). Integrating by parts \(n\) times gives \(\int_0^\infty Q_n(u)u^{-\alpha}\,du=(-1)^n\Gamma(1-\alpha)\). Its logarithmic moment equals \((-1)^n\Gamma(1-\alpha)\psi(1-\alpha)\) by differentiation in \(\alpha\) for \(n<\alpha<n+1\). The integrals converge at both ends, including with a factor of \(|\log u|\). For the tail remainder after the substitution, the range \(x\) above a fixed sufficiently large bound is dominated by the integrable kernel \(Q_n(u)u^{-\alpha}\), with remainder \(O(1/\log(u/s))\to0\) for each \(u>0\). The bounded-\(x\) range contributes \(O(s^{n+1})\), also for the model asymptotic terms inserted on that range.

In particular the logarithmic coefficient is \(+2\sqrt\pi A\) for \(r=4\) and \(-4\sqrt\pi A/3\) for \(r=6\). Positive \(s\) permits every derivative of \(L\) under the sum, by exponential domination locally in \(\operatorname{Re}s>0\). At \(s=0\), the finite moments give continuous right derivatives through order \(n\). The derivative of order \(n+1\) from \(s>0\) has infinite magnitude at zero by monotone convergence of \(\mathbb E[b^{n+1}e^{-sb}]\). The tail implies \(L(s)=+\infty\) for real \(s<0\). For the annealed scalar free energy \(F=-\log L\), \(F'(0^+)=\mathbb E b\) and \(F''(s)=-\operatorname{Var}_s(b)\) for \(s>0\) under the exponentially tilted law. With \(r=4\), this tends to \(-\infty\) as \(s\downarrow0\). With \(r=6\), \(F''(0^+)=-\operatorname{Var}(b)\). The quenched average of the linear insertion \(s b\) is \(s\mathbb E b\).

## Fourier packets and allowed derivatives

Use angular frequency \(v\) and \(C_f(v)=(2\pi)^{-1}\int_{\mathbb R} f(t)e^{-ivt}\,dt\). With \(u_a=(2a)^{-1}\mathbf 1_{[-a,a]}\), convolution and translation give
\[
 C_{W_r}(v)=2\cos(cv)u_a^{*r}(v),\qquad
 C_{W_r\cos(\lambda\,\cdot)}(v)=\tfrac12[C_{W_r}(v-\lambda)+C_{W_r}(v+\lambda)].
\]
The baseband is \([-ra,ra]\) and the harmonic has support \(\pm\lambda+[-ra,ra]\). The following numbers are rounded from the directed intervals.

| Power \(r\) | Angular half-width | Angular full width | Margin above \(\log18\) | Margin below \(\log20\) | \(C_{W_r\cos(\lambda\,\cdot)}(\lambda)\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 | 0.03125 | 0.0625 | 0.0228172213 | 0.0200432944 | \(128/3\) |
| 6 | 0.046875 | 0.09375 | 0.0071922213 | 0.0044182944 | \(176/5\) |

The exact separation follows from \(\log(19/18)\ge1/19\), \(\log(20/19)\ge1/20\), and \(6/128<1/20\). Neither baseband reaches \(\log2\). At the carrier the central spline values times \(1/a\) are \(1/(3a)\) and \(11/(40a)\). These follow by evaluating the convolution density \(a^{-1}\sum_{j=0}^r(-1)^j\binom{r}{j}(v/a+r-2j)_+^{r-1}/[2^r(r-1)!]\) at \(v=0\). In the paired Guinand–Weil formula the prime term for \(W_rP_{19}\) is \(-2(17/162)C_{W_r\cos(\lambda\,\cdot)}(\lambda)\log19/\sqrt{19}\). It is about \(-6.0489\) for \(r=4\) and \(-4.9904\) for \(r=6\). The isolation here is the support statement for the unmodified window and carrier. The explicit formula uses complex zero parameters in general. The probability and its tail above use real ordinates unconditionally. [Fourier convention and explicit formula][window]

Absolute real-line domination allows differentiating the Fourier integrals for \(W_r,W_rP_{19}\), and the shifted harmonic through orders \(j<r-1\). The same degree range gives absolute integral convergence with the logarithmically growing real digamma weight and absolute convergence of the actual-ordinate sums. For the signed harmonic, absolute failure at and above \(j=r-1\) on the real line follows by integrating over the fixed positive fraction of each carrier period on which \(|\cos(\lambda t)|\ge1/2\). For the actual-ordinate harmonic the same absolute threshold follows from \(|\cos(\lambda\gamma)|\ge\cos^2(\lambda\gamma)\), whose constant term is \(1/2\) and whose oscillatory term is lower order by the fixed-frequency Landau estimate. In particular \(t^2W_4\) and \(t^4W_6\), including carrier modulation, still decay as \(O(|\operatorname{Re}t|^{-2})\) on fixed horizontal strips. Their Fourier transforms are respectively the negative second and the fourth derivatives, with unchanged support inclusion, and the polynomially weighted functions still meet the explicit-formula hypotheses. The fourth derivative under the sinc-fourth-power integral has no such justification, because the \(t^4\) moment fails and the spline is only \(C^2\) at its knots. The polynomial Fourier operations apply to height moments. The full fitted \(b(t)\) carries a height-dependent matching factor, and neither multiplying by it nor inserting \(e^{-s b(t)}\) inherits this support result. The scalar Laplace derivatives use the zero moments directly.

## Directed replay

The table gives outward-rounded bounds on the all-height laws. The finite-cutoff moments and the constants in both tail expansions are in the certificate. The \(r=4\) variance at height \(8192\) is roughly \(2.118\times10^{-5}\) for either law, despite its divergent limit.

| Law | All-height mean of \(b\) | All-height variance of \(b\) | Leading tail coefficient \(A\) |
| --- | ---: | ---: | ---: |
| \(W_4\) | \([0.020176917867,0.020187053917]\) | \(+\infty\) | \([6.4099274332,6.4099431541]\times10^{-8}\) |
| \(W_4P_{19}\) | \([0.020178338832,0.020189842239]\) | \(+\infty\) | \([6.5112793046,6.5112974013]\times10^{-8}\) |
| \(W_6\) | \([0.020051738821,0.020051739929]\) | \([0.000011258500,0.000011263071]\) | \([1.2046162,1.2046163]\times10^{-11}\) |
| \(W_6P_{19}\) | \([0.020052617723,0.020052618980]\) | \([0.000011258676,0.000011263864]\) | \([1.2236554,1.2236555]\times10^{-11}\) |

The all-height sextic return probability is enclosed by \([0.881135241157,0.881135242120]\), strictly below the constant \(145/162\). The same finite-height zero calculation thus confirms the persistence of the negative return bias with the wider isolated packet.

The first coordinate of each pinned dyadic pair encloses an actual positive ordinate. At cutoffs \(2048,8192\), the respective counts \(1561,8049\) were independently checked with FLINT by comparing the total count with the strictly ordered critical-line enclosures. The paired smooth heights play no role in the sums. For the all-height bounds put \(T=8192\) and \(R_0(T)=\tfrac25\log T+10\). The absolute error in replacing \(N(t)\) by \(N_0(t)\) is at most \(R_0(t)\) for \(t\ge T\). For \(q>1\), integration by parts bounds \(\sum_{\gamma>T}\gamma^{-q}\) above by
\[
 \frac{T^{1-q}}{2\pi(q-1)}
 \left(\log\frac{T}{2\pi}+\frac1{q-1}\right)
 +T^{-q}\left(2R_0(T)+\frac{2}{5q}\right).
\]
The missing numerator of moment \(j\), including \(j=0\) for the normalizer, is nonnegative. Bound it above by taking \(q=r-2j\) in this formula and multiplying by \(a^{-r}[(1-c/T)^{-r}+1]\,[k(1+1823/(60T^2))]^j\). This uses \(\phi\le1\) and the pinned monotonic response inequality for \(b\). [Height data and origin check][heights] · [Explicit zero-count bound, Corollary 1.2][count]

Run with Python 3.12.13, python-flint 0.9.0 (FLINT 3.6.0), SymPy 1.14.0 and NumPy 2.5.4. The replay checks the SHA-256 of the height bytes and every pinned model script before use, and reports integer interval endpoints with the units in the certificate. Use the command below or pass the same local inputs named in the script by supplying `--pins DIRECTORY`. Use the height pin's `verify_heights.py` to recheck the dyadic height inputs independently.

~~~sh
python3 -B replay.py | diff -u certificate.json -
~~~

## Relation to the four original questions

The Laplace transform inserts a single spatially constant parameter conjugate to a global random coupling. For a separately specified metric functional \(I[g]\) and the insertion \(e^{-b I[g]}\), the chain rule where \(I[g]>0\) would yield \(F'(I)D^2I+F''(I)DI\otimes DI\). The covariance term has rank at most one on metric variations. It vanishes on directions with \(DI=0\) at positive \(I\). At a zero-source stationary background with \(I[g+h]=O(\|h\|^2)\ge0\) on the variations considered, the sinc-fourth-power nonanalytic term contributes at order \(O(\|h\|^3\log(1/\|h\|))\), leaving the quadratic term determined by \(\mathbb E b\) times the quadratic part of \(I\). A transverse-traceless propagator requires the sourced, gauge-controlled tensor Hessian and its Lorentzian momentum dependence. A local curvature response requires an independent metric or spacetime-dependent source and a definition of how the height law couples to it. The present global source supplies one scalar statistic for Q4.

- **Q1.** The return packet is a neutral shell readout. Charged thresholds, higher-loop running and Higgs observables still require a derivation from the common action.
- **Q2.** The input is a scalar height law. A four-dimensional interacting Weyl measure, a unique three-family selection and mirror exclusion remain open.
- **Q3.** Yukawa matrices, physical mixing, the neutrino operator and the all-orders baryon selection rule require charged dynamics.
- **Q4.** The scalar variance excludes a finite zero-source annealed scalar susceptibility for the original quartic window. The sextic replacement is prescribed. Selecting a law from the action, obtaining a Lorentzian massless helicity-two sector, deriving the measured gravitational normalization and fixing the positive vacuum scale remain open. [Original four questions][four]

[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/31a3360bbac4e72767b4f10b344f66482c8b2904/experiments/ch39-omega-research/standalone/ch39-grounded-site-prime19-window/README.md
[heights]: https://github.com/the-omega-institute/trureturing-experiments/tree/9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb/experiments/ch39-omega-research/standalone/ch39-grounded-return-smooth-hypercharge
[regge]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros/README.md
[landau]: https://arxiv.org/pdf/math/0405459v2#page=9
[count]: https://arxiv.org/abs/2107.06506v1
[four]: https://github.com/the-omega-institute/trureturing-books/blob/922710c051722190bc2a6c31150f900aed569464/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#L585-L591
