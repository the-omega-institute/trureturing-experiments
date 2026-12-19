# First variation of the Wick square for a spatial conformal pulse

Let \(g_\lambda=a_\lambda^2\eta_{\rm M}\) on \(t>0\), where \(\eta_{\rm M}\) has signature \((-+++)\), \(a_\lambda=At(1+\lambda u)\), \(A>0\), and \(u\) is real and belongs to \(C_c^\infty((0,\infty)\times\mathbb R^3)\). The massless minimally coupled scalar starts in the conformal plane-wave vacuum on a slice before the pulse. Use the symmetric Hadamard subtraction of the homogeneous radiation calculation, with scale \(M>0\) and zero added finite curvature term. Define
\[
 P_0=\partial_t^2-\Delta,\qquad
 V=\left.\partial_\lambda\frac{P_0a_\lambda}{a_\lambda}\right|_0
   =P_0u+\frac2t\,\partial_tu,\qquad
 F=\left.\partial_\lambda(a_\lambda^2\langle\phi^2\rangle_\lambda)\right|_0 .
\]
Extend \(V\) by zero to \(t\le0\). Set \(\mathfrak h=\hbar/(4\pi^2)\). For any inverse conformal length \(\mu>0\), the response is
\[
 F=-\frac{\mathfrak h}{4}\operatorname{Log}_{\rm ret}(P_0/\mu^2)V
   +\frac{\mathfrak h}{2}
      \left[\log\!\left(\frac{\sqrt2 MAt}{\mu}\right)+\frac56-\gamma_{\rm E}\right]V .
 \tag{1}
\]
Here \(\gamma_{\rm E}\) is Euler's constant. For spatial momentum \(k\) and Laplace parameter \(\Re p>0\), the logarithm has symbol \(\operatorname{Log}[(p^2+|k|^2)/\mu^2]\) on the principal branch. In the convention \(e^{i\omega t+ik\cdot x}\), the real-frequency boundary value comes from \(p\to i\omega+0^+\). Formula (1) is independent of \(\mu\). [Homogeneous subtraction and normalization](https://github.com/the-omega-institute/trureturing-experiments/blob/66f05bcf7900d985eb0c9df8571d292d00e9f2a6/experiments/quantum-geometry/radiation-conformal-retarded-kernel/README.md)

For any fixed conformal time length \(T>0\), an equivalent formula uses the spherical mean \(M_r f(x)=(4\pi)^{-1}\int_{\mathbb S^2}f(x-r\omega)\,d\omega\):
\[
 \begin{aligned}
 (\mathcal K_T^{\rm sp}V)(t,x)
 &=\int_0^\infty
       \frac{\left.\partial_r[rM_r V(t-\tau,\cdot)(x)]\right|_{r=\tau}
                  -V(t,x)\mathbf 1_{\tau<T}}{\tau}\,d\tau,\\
 F&=\frac{\mathfrak h}{2}
     \left[\mathcal K_T^{\rm sp}V
          +\left(\log(\sqrt2 MAtT)+\frac56\right)V\right].
 \end{aligned} \tag{2}
\]
The partial radial derivative holds the source time fixed. The numerator is \(O(\tau)\) near zero and vanishes for sufficiently large \(\tau\) at fixed \(t,x\). At a given observation point the response vanishes if the perturbation vanishes in a neighborhood of its past conformal null cone, including the vertex. In particular a compact pulse supported strictly inside this past cone gives zero first variation there.

## Flat retarded response

Rescale by \(\chi=a_\lambda\phi\). The equation is
\[
 (P_0-Q_\lambda)\chi=0,\qquad Q_\lambda=P_0a_\lambda/a_\lambda .
\]
The background potential \(Q_0\) vanishes. The first-order quadratic interaction Hamiltonian is \(-\tfrac12\int V\chi^2\,d^3x\). It describes the retarded change of the exact incoming Cauchy evolution of \(\chi\). For the flat Wick square with the local external-potential Hadamard subtraction, the first variation away from coincidence follows by the commutator with this Hamiltonian. Perturbative agreement for the external potential identifies the renormalized retarded product with the variation of the exact Wick square, allowing the local normalization freedom. [Hollands and Wald, §4.4, Eq. (122)](https://arxiv.org/pdf/gr-qc/0404074#page=39) · [Drago, Hack and Pinamonti, §3.4, Theorem 3.3 and the Wick square example](https://arxiv.org/pdf/1502.02705#page=35)

For a displacement \(z=(\tau,y)\), let \(r=|y|\). The flat two-point function is \(W_0(z)=\mathfrak h[r^2-(\tau-i0)^2]^{-1}\). The commutator of the squares has expectation \(2(W_0(z)^2-W_0(-z)^2)\). Combining it with the interaction gives the retarded response kernel away from \(z=0\)
\[
 \frac{i}{\hbar}\mathbf 1_{\tau>0}\bigl(W_0(z)^2-W_0(-z)^2\bigr)
   =-\frac{\hbar}{8\pi^3}\mathbf 1_{\tau>0}\delta'(r^2-\tau^2).
 \tag{3}
\]
The prime differentiates the delta distribution with respect to its argument. For \(\tau>0\) the sign comes from \((s+i0)^{-2}=\operatorname{Pf}s^{-2}+i\pi\delta'(s)\), with \(\operatorname{Pf}\) the finite part. Each Wightman square uses boundary values of the same time orientation. In momentum space the convolution of the two massless positive-frequency measures has constant density on the future timelike region. With \(\delta_+(q^2)=\mathbf 1_{q^0>0}\delta(q^2)\) and no Fourier factors in the momentum measure, the center-of-momentum integral is \(4\pi\int_0^\infty \tfrac14\delta(E-2r)\,dr=\pi/2\) for \(E>0\). The timelike momentum continuum and the position-space cone in (3) describe the same commutator. [Anderson, Molina-París and Mottola, Appendix B](https://arxiv.org/pdf/gr-qc/0209075#page=17)

For \(\tau>0\), the change of variable \(s=r^2\) gives
\[
 \int_0^\infty r^2\delta'(r^2-\tau^2)v(x-r\omega)\,dr
   =-\left.\frac1{4\tau}\partial_r[r v(x-r\omega)]\right|_{r=\tau}.
\]
Multiplying by the coefficient in (3) and integrating over \(\omega\) gives \(\mathfrak h\,\partial_r[rM_r V]/(2\tau)\). The spherical mean acts on a plane wave by \(\sin(|k|r)/(|k|r)\). The symbol of \(\partial_r[rM_r]\) is therefore \(\cos(|k|r)\). Formula (2) extends the kernel at the cone vertex with scaling degree \(4\). The off-vertex kernel is homogeneous of degree \(-4\), and dilating the subtraction adds a logarithmic contact term. Two such extensions differ by a constant multiple of \(\delta^{(4)}(z)\), since its derivatives have higher scaling degree. [Brunetti and Fredenhagen, Theorem 5.3](https://arxiv.org/pdf/math-ph/9903028#page=24)

For \(\Re p>0\), the Fourier–Laplace symbol of \(\mathcal K_T^{\rm sp}\) is
\[
 \int_0^\infty\frac{e^{-p\tau}\cos(|k|\tau)-\mathbf 1_{\tau<T}}{\tau}\,d\tau
 =-\tfrac12\operatorname{Log}[(p^2+|k|^2)/\mu^2]
       -\gamma_{\rm E}-\log(\mu T).
 \tag{4}
\]
Subtract \(e^{-\mu\tau}\) in the numerator to use two Frullani integrals with \(p\pm i|k|\). Both arguments have positive real part. Their logarithms add to the principal logarithm of the product. The remaining scalar integral is \(\int_0^\infty(e^{-\mu\tau}-\mathbf 1_{\tau<T})\,d\tau/\tau=-\gamma_{\rm E}-\log(\mu T)\). The real-frequency logarithm has real part \(\log\bigl||k|^2-\omega^2\bigr|\) up to its real scale constant. Its imaginary part is \(\pi\operatorname{sgn}(\omega)\) on \(\omega^2>|k|^2\) and zero on the spacelike region. These are locally integrable and invariant under proper orthochronous Lorentz transformations. Equation (3) and the contact term show that the convolution kernel is supported on the future cone surface \(\{\tau=|y|,\ \tau\ge0\}\).

## Physical subtraction in arbitrary spatial direction

Write \(b=\log a_\lambda\). Split the endpoints symmetrically at \(x_\pm=x\pm\ell e/2\), where \(e\) is any constant unit spatial vector. Subscripts \(e\) denote directional derivatives. Evaluate all coefficients at the midpoint \(x\). With \(\Box_{\rm M}=-P_0\) and \(B=|\mathrm db|_{\eta_{\rm M}}^2\), the world function, van Vleck coefficient and endpoint product satisfy
\[
 \begin{aligned}
 2\sigma_g(x_-,x_+)
    &=a_\lambda^2\ell^2
        \left[1+\frac{\ell^2}{12}(b_{ee}+2b_e^2-B)+O(\ell^3)\right],\\
 U_g(x_-,x_+)&=1+\frac{\ell^2}{12}\operatorname{Ric}_g(e,e)+O(\ell^3),\\
 a_\lambda(x_-)a_\lambda(x_+)
    &=a_\lambda^2\left[1+\frac{\ell^2}{4}b_{ee}+O(\ell^4)\right].
 \end{aligned} \tag{5}
\]
To obtain the first line, parametrize the short affinely parametrized geodesic on \([-1/2,1/2]\) by \(x+\ell s e+\ell^2 z(s)+O(\ell^3)\). Its second-order equation has \(z''=-\Gamma(e,e)\), \(z(\pm1/2)=0\), and \(\Gamma(e,e)=2b_e e-\nabla_{\rm M}b\). Thus \(z=(1/8-s^2/2)\Gamma(e,e)\). Expand the squared-speed integral for \(2\sigma_g\) to relative order \(\ell^2\). The unknown order-\(\ell^3\) displacement contributes only an endpoint derivative with zero integral. Integration by parts reduces the remaining coefficient to the integral of
\[
 |z'|_{\eta_{\rm M}}^2-2\,\eta_{\rm M}(\Gamma(e,e),z)
       +s^2(b_{ee}+2b_e^2).
\]
The integrals of the first two terms sum to \(-|\Gamma(e,e)|_{\eta_{\rm M}}^2/12=-B/12\). The other lines of (5) follow from the leading van Vleck term and the endpoint Taylor expansions. [Pinamonti, Appendix A.2, local world-function and van Vleck expansions](https://arxiv.org/pdf/0806.0803#page=19)

In four dimensions \(\operatorname{Ric}_g(e,e)=-2b_{ee}-\Box_{\rm M}b+2b_e^2-2B\). The leading singular term therefore gives
\[
 \begin{aligned}
 \lim_{\ell\downarrow0}
 \left[a_\lambda(x_-)a_\lambda(x_+)\frac{U_g}{\sigma_g}
                     -\frac2{\ell^2}\right]
 &=2\left[\frac{b_{ee}}4+\frac{\operatorname{Ric}_g(e,e)}{12}
              -\frac{b_{ee}+2b_e^2-B}{12}\right]\\
 &=-\frac{\Box_{\rm M}b+B}{6}=\frac{Q_\lambda}{6}.
 \end{aligned} \tag{6}
\]
In the convention \(H=(\mathfrak h/2)[U/\sigma+v_0\log(M^2\sigma)+\cdots]\), the coincidence log coefficients are \(v_{0,g}=-R_g/12\) and \(v_{0,{\rm flat}}=-Q_\lambda/2\). The curvature identity \(a_\lambda^2R_g=6Q_\lambda\) makes the densitized coefficients agree. Since \(\sigma_g/\sigma_{\rm flat}\to a_\lambda^2\), the densitized physical minus flat parametrix at the same scale tends to
\[
 \frac{\mathfrak h}{2}Q_\lambda\left(\frac16-\log a_\lambda\right).
 \tag{7}
\]
Terms whose log coefficients vanish at coincidence tend to zero along the spacelike split. The endpoint product is essential to the finite limit in (6). At coincidence it gives the density factor \(a_\lambda^2\) in the observable.

The homogeneous computation fixes the flat vertex extension. Indeed (2) at \(k=0\) uses the ordinary homogeneous finite part. The compact-pulse calculation can reproduce any needed homogeneous calibration value by a spatial cutoff equal to one on the portions of the source support in the observation point's conformal causal region. The flat Wick response then has contact coefficient \(\log(\sqrt2 MT)+1\) inside its overall factor \(\mathfrak h/2\), since subtracting the derivative of (7) yields \(\log(\sqrt2 MAtT)+5/6\) as in the pinned homogeneous calculation. This fixes the only flat contact ambiguity and gives (2) for general compact \(u\). Applying (4) gives (1). In the physical massless theory the finite local covariant freedom \(\langle\phi^2\rangle\mapsto\langle\phi^2\rangle+cR_g\) would add \(6cV\) to (1). [Homogeneous calibration](https://github.com/the-omega-institute/trureturing-experiments/blob/66f05bcf7900d985eb0c9df8571d292d00e9f2a6/experiments/quantum-geometry/radiation-conformal-retarded-kernel/README.md) · [Hollands and Wald, Theorem 5.1](https://arxiv.org/pdf/gr-qc/0103074#page=31)

## A strictly interior pulse and a pulse crossing the cone

At \((t,x)=(4,0)\) take \(u(s,y)=b_*(s)h(|y|)\) with \(0\le b_*\in C_c^\infty((1,2))\) nonzero. A smooth radial \(h\) supported in the unit ball yields \(F(4,0)=0\). The sampled radii are \(4-s\in(2,3)\), and \(V\) vanishes at the vertex. For a compact radial \(h\) equal to one on a neighborhood of \([2,3]\), all its radial derivatives vanish on the sampled cone and (2) gives
\[
 \begin{aligned}
 F(4,0)&=\frac{\mathfrak h}{2}
       \int_1^2\frac{b_*''(s)+2b_*'(s)/s}{4-s}\,ds\\
       &=\mathfrak h\int_1^2
          \frac{s^2-s(4-s)+(4-s)^2}{s^2(4-s)^3}\,b_*(s)\,ds>0.
 \end{aligned} \tag{8}
\]
The second equality integrates the derivatives of \(b_*\) by parts. These support statements use the first variation in the specified incoming vacuum. For a different incoming two-point function, a smooth state-dependent part enters the retarded commutator and must be evaluated from that covariance. The computed field square contributes to the trace through its wave operator. A coupled stress-tensor equation also requires the local curvature terms and other stress components.

## Replay

Run `python3 -B ch39-radiation-spatial-conformal-wick.py`. The replay checks the cone distribution's spatial symbol, the logarithm and its contact, rational conformal jet cancellation, and two compact pulse fixtures. Supply the pinned homogeneous README path as the optional argument if the neighboring file has changed.
