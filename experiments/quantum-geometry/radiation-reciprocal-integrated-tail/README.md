# Infinite late zeros of integrated stress on exact radiation

Let \(g_0=(At)^2(-dt^2+dx^2)\), with \(A>0\), and use the exact mixed Gaussian state of the real massless minimally coupled scalar. Take \(a=At(1+u)>0\), with real \(u\) smooth and compactly supported in \((a_1,b)\times U\), \(\eta_0<a_1<b\), and compare the common incoming state transported on \(g=a^2(-dt^2+dx^2)\) and on \(g_0\) in the same renormalization prescription. Use the all-space Wick difference \(Z(t)=\int\Delta\langle\chi^2\rangle\,dx\) for \(\chi=At\,\phi\) in the late region. Let \(E(t)=\int(At)^4\Delta\rho\,dx\) and \(K(t)=t^2\int(At)^4\Delta\Theta\,dx\).

For each such pulse, \(Z,E,K\) are analytic functions of \(1/t\) near \(1/t=0\). If either integrated stress reading has zeros on an unbounded sequence of late slices, it vanishes identically at sufficiently late times and \(Z\) does as well. For energy zeros the late trace is zero. For trace zeros the late energy equals its limiting constant \(E_\infty\). In fact either sequence forces \(a=At\) everywhere. The Wick conclusion is equivalent to a zero constant \(Z_\infty\) and a parity condition on the combined outgoing covariance amplitude. [Exact state and limits](https://github.com/the-omega-institute/trureturing-experiments/blob/6566c6376d72cfa62ec9b41012d6deeac38ca680/experiments/quantum-geometry/radiation-joint-asymptotic-kernel/README.md) · [Finite integrated stress matching](https://github.com/the-omega-institute/trureturing-experiments/blob/752efa31f405fae9533c954a0c769c3ba5f80d94/experiments/quantum-geometry/radiation-finite-integrated-stress/README.md)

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
Thus both extend analytically in \(1/t\). Infinitely many zeros approaching \(1/t=0\) give the identically zero analytic germ by the identity theorem. Energy zeros give \(E_\infty=0\) and \(Z-tZ'=0\) on the tail, so \(Z=ct\) there and boundedness forces \(Z=0\). Trace zeros give \(Z=c_1t+c_2t^2\), again forcing \(Z=0\). ## The signed forward amplitude determines the pulse

For \(r>0\) let \(P_\pm(s,x;r,\omega)\) solve \((\partial_s^2-\Delta-Q)P_\pm=0\) with incoming waves \(e^{\pm irs+ir\omega\cdot x}\). Define the two averaged amplitudes
\[
 H_\pm(r)=\int_{\mathbb S^2}\frac{d\omega}{4\pi}\int_{\mathbb R^{1+3}}
    e^{ir(s-\omega\cdot x)}Q(s,x)P_\pm(s,x;r,\omega)\,ds\,dx .
\]
The dependence on \(Q\) is exact. Write \(\mathcal F_+\) for the positive-sign distribution transform in the half-line formula. The direct vacuum term gives \(\mathcal F_+H_{\mathrm{dir}}=\mathfrak h H_+\), where \(\mathfrak h=\hbar/(4\pi^2)\). To see the factor, use plane-wave coefficients \((2\pi)^{-3/2}(2r)^{-1/2}\sqrt{\hbar}\) in the field. The direct contraction with the opposite free momentum selects the incoming creation mode \(P_+\) after \(\theta\mapsto-\omega\). The two mode factors, the radial prefactor and the spherical area give \(\hbar\cdot 4\pi/[2(2\pi)^3]\).

For the Gaussian term, the disturbance Cauchy data \(d_1,d_2\) are the free Duhamel integrals of \(\widehat{Q\psi_r}(r\omega)\) against \(\sin(r(b-s))/r\) and \(\cos(r(b-s))\). Under \(\omega\mapsto-\omega\), the source coefficient is conjugated since \(Q\) is real. Full angular averaging lets us use the original complex coefficient in place of its real part. Using \(i\sin v-\cos v=-e^{-iv}\) in \(A\) and \(\psi_r=(P_+-P_-)/(2ir)\) gives
\[
 ir^3 A(r)=-\tfrac12\bigl(H_+(r)-H_-(r)\bigr).
\]
Thus the late parity criterion forces
\[
 (\mathfrak h-4\gamma) H_+(r)+4\gamma H_-(r)=0\qquad(r>0).
 \tag{1}
\]
At first order in \(Q\), the two amplitudes reduce to \(\int e^{2irs}Q\,ds\,dx\) and \(\int Q\,ds\,dx\). Substitution in the half-line formula gives the two time-dependent terms \((\mathfrak h/2-2\gamma)/(t-s)\) and \(2\gamma/t\) of the spatially integrated linearized Wick kernel. [First-order exact-state kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/4d91467efe6d4688bd782aace1e0a4f703bd8cbf/experiments/quantum-geometry/radiation-exact-spatial-return/README.md#the-exact-delayed-kernel)

Choose an initial time before the support of \(Q\). For \(P_-\) use the two-step transport approximation
\[
  e^{-ir(s-\omega\cdot x)}
  \bigl(1+(ir)^{-1}F_1(s,x,\omega)+(ir)^{-2}F_2(s,x,\omega)\bigr).
\]
With \(P=\partial_s^2-\Delta\), the transport recursion is \(2(\partial_s+\omega\cdot\nabla)F_{j+1}=(P-Q)F_j\), with \(F_0=1\) and zero incoming data for \(j+1>0\). In particular
\[
 F_1(s,x,\omega)=-\frac12\int_{-\infty}^s Q(\sigma,x-\omega(s-\sigma))\,d\sigma .
\]
The residual on any fixed interaction strip is \(e^{-ir(s-\omega\cdot x)}(ir)^{-2}(P-Q)F_2\). Its time-integrated spatial \(L^2\) norm is bounded by \(Cr^{-2}\) uniformly in \(\omega\), since the transport coefficients and their fixed derivatives have uniform bounded spatial support on the strip. The difference from the true mode has zero incoming data. A finite-strip wave energy estimate, including the \(L^2\) norm of the solution, bounds its \(L^\infty_s L^2_x\) norm by \(Cr^{-2}\). The same construction applies to \(P_+\) with rays in the direction \(-\omega\) and the opposite transport sign. In \(H_+\) the two plane phases give \(e^{2irs}\). Each resulting compact time integrand is smooth with bounded derivatives, so integration by parts gives \(H_+(r)=O(r^{-2})\). The \(H_-\) phases cancel, giving
\[
 H_-(r)=\int Q(s,x)\,ds\,dx+\frac1{ir}
         \int\frac{d\omega}{4\pi}\,ds\,dx\, Q(s,x)F_1(s,x,\omega)+O(r^{-2}).
\]
Here \(O(r^{-2})\) also includes the bounded second transport coefficient. Since \(\gamma>0\), equation (1) makes the constant and first-order terms of \(H_-\) vanish. The first-order coefficient is
\[
 \int\frac{d\omega}{4\pi}\,ds\,dx\,Q F_1
   =-\frac14\int\frac{d\omega}{4\pi}\,dy
       \left(\int_{\mathbb R}Q(s,y+\omega s)\,ds\right)^2 .
\]
Change variables to \(y=x-\omega s\) and integrate the real cumulative ray integral times its derivative to obtain the square. The integral is over finite spatial support and its integrand is continuous and nonnegative. Its vanishing makes every light-ray integral zero.

Taking the spatial Fourier transform in \(y\) gives \(\widehat Q(-k\cdot\omega,k)=0\), using \(e^{-i(\tau s+k\cdot x)}\) in spacetime. For each \(k\ne0\) the spherical directions cover \(|\tau|<|k|\). Compact time support makes \(\widehat Q(\cdot,k)\) entire, so it vanishes at every \(\tau\), and continuity handles \(k=0\). Thus \(Q=0\). With the shared incoming data \(a=At\), \(\partial_s a=A\), free Cauchy uniqueness gives \(a=At\) everywhere. [Minkowski Fourier slice formula, Lemma 2.1](https://arxiv.org/pdf/1907.02210#page=3)

This proves uniqueness of the compact conformal return from either sequence of integrated stress zeros at arbitrary finite amplitude in the fixed exact state. If a semiclassical return has matching integrated classical trace on such a sequence, its common late metric forces zero integrated quantum trace there. The same argument then excludes a nonzero compact conformal pulse for that comparison.

## Replay

The standard-library companion uses rational point-supported distributions to verify the Cauchy moments, the cubic correction and its sign, the two stress multipliers, and the sign and normalization of the light-ray square. The continuum argument above gives the support and analyticity for actual compact pulses.

Supply the pinned exact background, vacuum trace and joint-limit READMEs in that order.

    python3 ch39-radiation-reciprocal-integrated-tail.py background.md vacuum-trace.md joint.md
