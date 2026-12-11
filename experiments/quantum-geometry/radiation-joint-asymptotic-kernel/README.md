# Joint late energy and trace limits on exact semiclassical radiation

Use the spatially flat radiation metric \(g_0=(At)^2(-dt^2+dx^2)\), \(A>0\), and its exact mixed Gaussian state of the real massless minimally coupled scalar. The state adds a smooth velocity covariance to the conformal vacuum. Its velocity spectrum \(f(q)\,dq\) is the one constructed for exact radiation, with conformal Wick square \(J(t)=Dt-\gamma/t^2\) for \(t\ge\eta_0\), \(\gamma>0\). Let \(a(t,x)=At(1+u(t,x))>0\), with real \(u\) smooth and compactly supported in a cylinder \((a_1,b)\times U\), \(\eta_0<a_1<b\). Transport the same incoming state and use the same local stress prescription. Write
\[
 E(t)=\int (At)^4\Delta\rho(t,x)\,dx,\qquad
 K(t)=t^2\int (At)^4\Delta\Theta(t,x)\,dx ,
\]
where \(\Delta\rho\) and \(\Delta\Theta\) compare the comoving energy and trace on the common late geometry. There are arbitrarily small nonzero \(u\) in any such nonempty cylinder with \(\lim E(t)=\lim K(t)=0\). These are two spatially integrated asymptotic constraints. [Exact radiation state](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

## The transparent zero-frequency mode

Set \(Q=(\partial_t^2-\Delta)a/a\). For an incoming velocity mode of signed radius \(q\) in direction \(\omega\), use \(\psi_q^0(t,x)=\sin(qt)e^{iq\omega\cdot x}/q\), extended at \(q=0\). Write \(\psi_q\) for its propagation under \(\partial_t^2-\Delta-Q\). On every fixed interaction strip the unnormalized solutions are smooth in signed \(q\), with all fixed derivative norms at most polynomial in \(|q|\). To obtain these estimates for the difference, use the equation with compact source \(Q\psi_q^0\), zero incoming data, and differentiate the source in \(q\) on its compact support. Standard finite-time energy and Sobolev estimates then apply. The \(q=0\) solution is exactly \(a/A\) by incoming Cauchy uniqueness, so its difference from \(t\) is zero for \(t>b\).

Use the spatial Fourier convention \(\widehat h(p)=\int e^{-ip\cdot x}h(x)\,dx\). Let \(d_1(p;q,\omega),d_2(p;q,\omega)\) be the transformed position and velocity data at \(b\) of \(\psi_q-\psi_q^0\). They and their fixed radial derivatives are Schwartz in \(p\), with bounds polynomial in \(|q|\). Both \(d_j(\cdot;0,\omega)\) vanish exactly. For real \(Q\), changing \(q\) to \(-q\) conjugates the spatial mode. Therefore \(a_j(q,\omega)=\operatorname{Re}d_j(q\omega;q,\omega)\) is even and \(O(q^2)\). The quotients \(a_j/q^2\) extend smoothly at zero. These identities persist under all parameter derivatives of a fixed-support smooth pulse family.

## Large-time behavior of the integrated Wick difference

Write \(Z(t)=\int\Delta\langle\chi(t,x)^2\rangle\,dx\), with \(\chi=a\phi\). The outgoing vacuum contribution to \(Z\) already satisfies \(Z\to Z_\infty\), \(tZ'\to0\) and \(t^2Z''\to0\) by the normalized radial pairing estimates. For the added Gaussian covariance split \(|\psi_q|^2-|\psi_q^0|^2\) into the interference term and the square of the disturbance. Fourier evaluation of the interference term is valid because the disturbance is spatially compact at each fixed time. The free data evolve by cosine and the sine divided by the radius. Thus, before integrating against \(f(q)\,dq\,d\omega/(4\pi)\), the interference term is
\[
 \frac{a_1}{q}\,[\sin(q(2t-b))+\sin(qb)]
 +\frac{a_2}{q^2}\,[\cos(qb)-\cos(q(2t-b))].
\]
Here \(a_j=a_j(q,\omega)\) denotes the transformed-data coefficient. The even extension of the given velocity spectrum has two continuous derivatives. In its construction the correction is the cosine transform of \(F''\) with \(F''=O(|t|^{-4})\). For \(j\le2\), \(t^j F''\) and its fixed-order time derivatives belong to \(L^1\), so the \(j\)-th spectral derivative exists and decays faster than any power at infinity. The same properties of the positive envelopes follow from differentiating the convergent scaled bump series and using its summable weights at every polynomial order. This argument requires only two derivatives of the extended spectrum at zero.

The sine amplitude extends as the odd function \(fa_1/q\) and the cosine amplitude as the even function \(fa_2/q^2\). They have two integrable weak derivatives on the whole radial line. The same holds after multiplying by \(q^j\), \(0\le j\le2\). Fourier integration by parts and the Riemann–Lebesgue lemma give \(o(t^{-2})\) decay for each of the oscillatory integrals and its first two time derivatives. In particular the interference term tends to the integral of its constant part.

For the square of the disturbance, Plancherel and the three-dimensional radial volume give the constant amplitude
\[
 \tfrac12\big(p^2|d_1|^2+|d_2|^2\big)
\]
at radius \(p\). The cosine amplitude is \((p^2|d_1|^2-|d_2|^2)/2\) and the sine amplitude is \(p\,\operatorname{Re}(d_1\overline{d_2})\). The phases are \(2p(t-b)\) and momenta are inserted as \(p\theta\). After averaging over outgoing directions the first amplitude and the cosine amplitude extend evenly in \(p\), and the sine amplitude extends oddly. They are Schwartz with seminorms polynomial in the incoming radius. Integrating over incoming modes preserves these bounds by the moments of \(f\). Thus both oscillatory terms with their time derivatives decay faster than any inverse power. The constant amplitude is integrable even at zero, because the three-dimensional radial volume has already cancelled the \(p^{-2}\) in the squared sine propagator.

It follows for the full state difference that \(Z\) has a finite limit \(Z_\infty\), \(t Z'\to0\), and \(t^2 Z''\to0\). Off the pulse all geometric terms cancel between the two metrics. The integrated trace and comoving energy therefore satisfy
\[
 K(t)=\tfrac12(t^2 Z''-2t Z'+2Z),\qquad
 t^2(E(t)-E_\infty)=\tfrac12(Z-tZ').
\]
In particular \(K(t)\to Z_\infty\), and the second rescaled difference tends to \(Z_\infty/2\). [Integrated vacuum trace and its radial bounds](https://github.com/the-omega-institute/trureturing-experiments/blob/8760914cba050d78d61b8476d2273240a6ef49e0/experiments/quantum-geometry/radiation-vacuum-nonlinear-trace/README.md) · [Exact-state integrated energy](https://github.com/the-omega-institute/trureturing-experiments/blob/4dbd1b9b51468ad29b04c04b50ea850442814b1a/experiments/quantum-geometry/radiation-exact-asymptotic-energy-kernel/README.md)

## Two independent first variations

Both limiting functionals are smooth in any fixed finite-dimensional smooth compact pulse family. For the energy this follows from the work formula and weighted particle-kernel estimates. For \(Z_\infty\), use the normal vacuum moment with weight \(1/|p|\), the constant interference terms, and the constant square integral above. Their integrable bounds persist under parameter differentiation. In the interference terms the quotients at zero stay smooth because the identities at \(q=0\) hold for every parameter. The pure quadratic terms have zero derivative at the background. The uniform bounds on the first parameter derivatives of the oscillatory amplitudes also let one identify the derivative of the limiting value with the limit of the first-order Wick response.

For \(V=t^{-1}(\partial_t^2-\Delta)(tv)\) in the pulse direction \(v\), that Wick formula at spatial frequency zero has late limiting kernel \(2(L-\gamma/t)\), with \(L=\int_0^\infty(Dt-J(t))dt\). The source \(Ds\) term is a compact free return and gives zero at late times. Letting the observation time tend to infinity in the remaining first-order formula gives \(D Z_\infty(0)[v]=2\int(L-\gamma/t)V\,dt\,dx\). With the known energy derivative, integration by parts gives
\[
 D E_\infty(0)[v]=\int v(t,x)(D/t^2+20\gamma/t^5)\,dt\,dx,\qquad
 D Z_\infty(0)[v]=\int v(t,x)(4L/t^2-12\gamma/t^3)\,dt\,dx .
\]
The weights are linearly independent on any open time interval, as multiplying a relation by \(t^5\) gives a polynomial whose constant and quadratic coefficients force both coefficients to vanish. [First-order Wick response on exact radiation](https://github.com/the-omega-institute/trureturing-experiments/blob/4d91467efe6d4688bd782aace1e0a4f703bd8cbf/experiments/quantum-geometry/radiation-exact-spatial-return/README.md)

Choose two compact normalized bumps near times where the two weight vectors are independent. Use the same compact spatial profile of integral one. The two integrals remain independent for sufficiently concentrated bumps. Choose a third direction with disjoint support, so the three-dimensional pulse family has rank two at zero. The implicit function theorem parametrizes its common zero set near zero by the third coordinate. This yields nonzero compact pulses preserving both limits and satisfying \(E(t)=o(t^{-2})\), \(\int\Delta\Theta(t,x)\,dx=o(t^{-6})\). Recovering the local stress or a semiclassical solution from these two numbers would require further equations.

## Replay

The companion checks both weighted variation formulas and the transverse rank on two disjoint rational polynomial time fixtures. It also verifies the interference identity and the trace and energy scaling. The analytic proof uses smooth compact pulses and the explicit spectral regularity of the exact state.

Supply the pinned background, linear trace, finite vacuum trace and exact energy READMEs in that order.

```sh
python3 ch39-radiation-joint-asymptotic-kernel.py background.md linear-trace.md vacuum-trace.md exact-energy.md
```
