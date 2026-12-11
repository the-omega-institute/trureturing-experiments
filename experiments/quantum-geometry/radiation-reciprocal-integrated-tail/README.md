# Infinite late zeros of integrated stress on exact radiation

Let \(g_0=(At)^2(-dt^2+dx^2)\), with \(A>0\), and use the exact mixed Gaussian state of the real massless minimally coupled scalar. Take \(a=At(1+u)>0\), with real \(u\) smooth and compactly supported in \((a_1,b)\times U\), \(\eta_0<a_1<b\), and compare the common incoming state transported on \(g=a^2(-dt^2+dx^2)\) and on \(g_0\) in the same renormalization prescription. Use the all-space Wick difference \(Z(t)=\int\Delta\langle\chi^2\rangle\,dx\) for \(\chi=At\,\phi\) in the late region. Let \(E(t)=\int(At)^4\Delta\rho\,dx\) and \(K(t)=t^2\int(At)^4\Delta\Theta\,dx\).

For each such pulse, \(Z,E,K\) are analytic functions of \(1/t\) near \(1/t=0\). If either integrated stress reading has zeros on an unbounded sequence of late slices, it vanishes identically at sufficiently late times and \(Z\) does as well. For energy zeros the late trace is zero. For trace zeros the late energy equals its limiting constant \(E_\infty\). The Wick conclusion is equivalent to a zero constant \(Z_\infty\) and a parity condition on the combined outgoing covariance amplitude. [Exact state and limits](https://github.com/the-omega-institute/trureturing-experiments/blob/6566c6376d72cfa62ec9b41012d6deeac38ca680/experiments/quantum-geometry/radiation-joint-asymptotic-kernel/README.md) · [Finite integrated stress matching](https://github.com/the-omega-institute/trureturing-experiments/blob/752efa31f405fae9533c954a0c769c3ba5f80d94/experiments/quantum-geometry/radiation-finite-integrated-stress/README.md)

## A half-line Fourier integral on the late tail

Use the sign convention \(G(r)=\langle H(\xi),e^{ir\xi}\rangle\) for a compactly supported distribution \(H\) on the line. If the positive restriction of \(G\) is integrable, then for \(2t>\sup\operatorname{supp}H\)
\[
 \operatorname{Re}\int_0^\infty e^{-2irt}G(r)\,dr
   = \left\langle\operatorname{Im}H,\frac1{2t-\xi}\right\rangle .
\]
Insert \(e^{-\epsilon r}\) and first integrate in the fixed finite number of test-function seminorms required by \(H\). This gives \((\epsilon+i(2t-\xi))^{-1}\) as the paired kernel. On a neighborhood of the support it converges with all fixed derivatives to \(-i/(2t-\xi)\). Positive-radius integrability permits dominated convergence on the Fourier side. Expanding \((2t-\xi)^{-1}\) for \(|t^{-1}|\) sufficiently small converges in the same seminorms. The coefficient of \(t^{-n-1}\) is \(2^{-n-1}\langle\operatorname{Im}H,\xi^n\rangle\).

Conversely, if all these coefficients vanish, the entire Fourier transform of \(\operatorname{Im}H\) has zero Taylor series at zero. Injectivity of the Fourier transform on compactly supported distributions gives \(\operatorname{Im}H=0\), equivalently \(G(-r)=\overline{G(r)}\) on the real line.

## Compact support in the vacuum pair amplitude

Write \(Q=(\partial_t^2-\Delta)a/a\). With \(p=r\theta\), remove the external factors \(r^{-1/2}\) from the late annihilator changes. The compact Duhamel formula gives
\[
 \delta b(r\theta)= i c\,r^{-1/2}
  \int e^{ir(s-\theta\cdot x)}Q(s,x)\chi_Q(s,x)\,ds\,dx
\]
for a real normalization constant \(c\), with \(\chi_Q\) the interacting conformal field. The angle-averaged quantity \(r\langle b(r\theta)b(-r\theta)\rangle\) is the sum of one direct and one quadratic term. The other direct term is zero in the incoming vacuum because the free annihilator is on the far right. In the quadratic term the two external factors cancel against the radial prefactor. It is the Fourier transform, with a real prefactor from \(i^2\), of the pushforward of the compact distribution \((Q\otimes Q)W_Q\) under
\[
 (s,x;s',y)\longmapsto s+s'-\theta\cdot(x-y).
\]
Here \(W_Q\) is the interacting two-point distribution in the incoming vacuum. Its support after multiplication by \(Q\otimes Q\) is compact and its order is finite. Angle integration preserves a common compact support and finite order. Interchanging the two source points takes \(W_Q\) to its conjugate and replaces \(\theta\) by \(-\theta\). Thus the angle-averaged quadratic distribution is real.

For the direct term, one free leg pairs with \(\chi_Q\) to give the interacting solution propagated from an incoming unnormalized plane mode. Multiply that plane mode and its initial velocity by a fixed spatial cutoff that is one on the incoming domain of dependence of the pulse. For \(z\in\mathbb C\), those data are entire and their fixed Sobolev norms are bounded by \(C(1+|z|)^N e^{R|\operatorname{Im}z|}\), uniformly in \(\theta\), for constants \(C,N,R\). Finite-time Sobolev estimates and integration against the compact Duhamel source preserve this estimate. The Paley–Wiener–Schwartz theorem gives a compactly supported distribution in the external radius variable's Fourier dual. The field equation and real cutoff give complex conjugation under \(r\mapsto-r\) before the external factor \(i\) is included. Thus the direct term, including its fixed Wick normalization, is \(i\) times the Fourier transform of a real compactly supported distribution \(H_{\mathrm{dir}}\).

The vacuum amplitude on the positive radius has the integrability required by the half-line formula by the fixed-order radial scattering bounds. Those real-axis bounds also justify the original Wick-slice calculation. The quadratic distribution contributes zero to the real half-line integral for sufficiently late \(t\). Its contribution to the Wick limit from the normal sector can still be nonzero. [Vacuum Wick formula and positive-radius bounds](https://github.com/the-omega-institute/trureturing-experiments/blob/8760914cba050d78d61b8476d2273240a6ef49e0/experiments/quantum-geometry/radiation-vacuum-nonlinear-trace/README.md) · [Paley–Wiener theorem for compact distributions, Theorem 3.41](https://fac.iitg.ac.in/rksri/MA746%20Fourier%20Analysis%20Lecture%20notes%202025.pdf#page=131)

## Compact support in the added Gaussian amplitudes

In the notation of the joint-limit argument, \(d_1,d_2\) are the Fourier transforms of the disturbance Cauchy data at \(b\) for each incoming velocity mode. To obtain the cross amplitude, evaluate at external momentum \(q\omega\) for signed incoming radius \(q\). The compact causal cutoff argument now applies to the entire data for \(\sin(zs)e^{iz\omega\cdot x}/z\) and its time derivative. The apparent singularity at \(z=0\) is removable. Complex conjugation of a real-axis factor extends by \(h^*(z)=\overline{h(\bar z)}\), with the same exponential-type estimate. Thus the real parts \(a_j=\operatorname{Re} d_j(q\omega;q,\omega)\) used in the joint-limit argument extend to even entire functions of finite exponential type and polynomial real-axis growth. The zero mode returns exactly and \(a_j\) vanish to second order at zero. The quotients \(a_1/z\) and \(a_2/z^2\) are therefore entire and obey an exponential-type estimate as well.

In the oscillatory part of the cross term write the positive-radius amplitude as \(f(r)A(r)\), with
\[
 A(z)= e^{ibz}\int_{\mathbb S^2}
    \left(i\,a_1(z,\omega)/z-a_2(z,\omega)/z^2\right)\frac{d\omega}{4\pi}.
\]
The entire amplitude \(A\) is the transform of a real compactly supported distribution \(B\), since \(A(-r)=\overline{A(r)}\). The spectrum on positive radii has an entire continuation
\[
 f_{\mathrm{ent}}(z)=f_{\mathrm{even}}(z)-8\gamma z^3,
\]
where \(f_{\mathrm{even}}\) is real on the real line, even, and is the transform of a compact distribution. For the envelope this follows from the compact autocorrelations in the exact state construction. For the correction, \(F+\gamma\operatorname{Pf}(s^{-2})\) has compact support because \(F=-\gamma/s^2\) outside the cutoff. With the convention \(\widehat h(\omega)=\int e^{-i\omega s}h(s)\,ds\), \(\widehat{\operatorname{Pf}(s^{-2})}=-\pi|\omega|\) follows by differentiating \(\operatorname{pv}(1/s)\). Therefore \(\pi^{-1}\widehat{F''}(2r)\) differs from the corresponding compact transform by \(-8\gamma |r|^3\). The positive-radius polynomial in \(f_{\mathrm{ent}}\) continues that term. On the real axis the cross amplitude for \(r>0\) is integrable by the moment and infrared bounds for \(f\) and the Cauchy coefficients.

The \(f_{\mathrm{even}}\) term gives a real distribution after convolution with \(B\). The cubic term gives \(+8i\gamma B'''\), because the positive-sign transform of \(B'''\) is \(ir^3 A(r)\). The added covariance's disturbance square can be integrated on the whole external radial line, by the even cosine and odd sine parity of its angle averages. Before angular and incoming integrations its products of Fourier-transformed compact Cauchy data have a common compact inverse support. The support at \(b\) is independent of the incoming radius and the bounds on each distribution seminorm grow at most polynomially in that radius. The moments of \(f\) preserve the common support after integration. The oscillatory disturbance-square term therefore vanishes identically beyond that support in time. [Exact state construction](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md) · [Cross term and disturbance-square identities](https://github.com/the-omega-institute/trureturing-experiments/blob/6566c6376d72cfa62ec9b41012d6deeac38ca680/experiments/quantum-geometry/radiation-joint-asymptotic-kernel/README.md)

## The late readings and their zero sets

Combining the terms for sufficiently late \(t\) yields
\[
 Z(t)=Z_\infty+
 \left\langle H_{\mathrm{dir}},(2t-\xi)^{-1}\right\rangle
 -48\gamma\left\langle B,(2t-\xi)^{-4}\right\rangle .
\]
The signs use \(\langle B''', (2t-\xi)^{-1}\rangle=-6\langle B,(2t-\xi)^{-4}\rangle\). In particular the first three inverse-time coefficients of \(Z-Z_\infty\) come from the direct vacuum pair term. The late condition \(Z=0\) is precisely \(Z_\infty=0\) and \(H_{\mathrm{dir}}+8\gamma B'''=0\), by the moment criterion. This latter equality is the parity criterion for the summed amplitude.

The exact late identities are
\[
 E=E_\infty+\frac{Z-tZ'}{2t^2},\qquad
 K=\frac{t^2 Z''-2tZ'+2Z}{2}.
\]
Thus both extend analytically in \(1/t\). Infinitely many zeros approaching \(1/t=0\) give the identically zero analytic germ by the identity theorem. Energy zeros give \(E_\infty=0\) and \(Z-tZ'=0\) on the tail, so \(Z=ct\) there and boundedness forces \(Z=0\). Trace zeros give \(Z=c_1t+c_2t^2\), again forcing \(Z=0\). The criterion concerns the combined amplitude and its normal limit. Injectivity of this combined map on compact conformal pulses is a further question.

## Replay

The standard-library companion uses rational point-supported distributions to verify the Cauchy moments, the cubic correction and its sign, and the two stress multipliers. The continuum argument above gives the support and analyticity for actual compact pulses.

Supply the pinned exact background, vacuum trace and joint-limit READMEs in that order.

    python3 ch39-radiation-reciprocal-integrated-tail.py background.md vacuum-trace.md joint.md
