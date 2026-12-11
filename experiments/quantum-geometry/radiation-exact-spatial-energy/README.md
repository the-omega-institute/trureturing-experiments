# Late comoving energy on exact semiclassical radiation

Use the spatially flat radiation metric \(g_0=(At)^2(-dt^2+dx^2)\), \(A>0\), with the massless minimally coupled scalar. Take the exact late semiclassical radiation state given by the conformal vacuum plus a centered Gaussian velocity covariance. The conformal Wick-square departure from the vacuum satisfies \(J(t)=Dt-\gamma/t^2\) for \(t\ge\eta_0>0\), with \(\gamma=\mathfrak h/360\) and \(\mathfrak h=\hbar/(4\pi^2)>0\). Keep the radiation normalization, renormalization and local gravitational couplings of the exact background. Let \(u\in C_c^\infty((a,b)\times\mathbb R^3)\) be real, where \(\eta_0<a<b\). Transport the incoming state under \(g_\lambda=(At)^2(1+\lambda u)^2(-dt^2+dx^2)\). Write \(\delta\rho\) for the first variation of renormalized energy density seen by the late comoving observer.

The values of \(\delta\rho(T,x)\) for all \(x\), at any infinite set of distinct times \(T\ge b+\eta_0\), determine \(u\). At any finite set of such times there is an infinite-dimensional space of compact pulses for which the first variations of both energy and trace vanish, including their time derivatives through any fixed finite order. These pulses can lie in any nonempty open source cylinder with time interval \((a,b)\). [Exact radiation state and its late trace](https://github.com/the-omega-institute/trureturing-experiments/blob/4d91467efe6d4688bd782aace1e0a4f703bd8cbf/experiments/quantum-geometry/radiation-exact-spatial-return/README.md)

## Energy from the smooth state covariance

Put \(P=\partial_t^2-\Delta\), \(V=t^{-1}P(tu)\), \(r=|x-y|\), and \(v=t-s-r\). The smooth scaled covariance departure \(C(t,x;s,y)\) is the difference of two averages of \(J\), over intervals of length \(r\) centered at \((t+s)/2\) and \((t-s)/2\). It is radial in \(x-y\). On the past null cone \(r=t-s\), for \(t\ge b+\eta_0\) and \(s\in\operatorname{supp} V\), it is
\[
 C=Ds+\frac{L-\gamma/s+\gamma/t}{r}-\frac{\gamma}{r^2},\qquad
 L=\int_0^\infty(Dq-J(q))\,dq .
\]
Here and below a time inequality on the source variable concerns its projection onto the time axis. In differentiating \(C\), first vary the observation time and the distance independently, then restrict to the cone.

Taking the retarded first variation in one slot uses \(G_0 V\), where \(G_0=\delta(v)/(4\pi r)\). The two slots give equal contributions at coincidence and cancel the factor \(1/2\) of the classical minimal energy. With the overall \(a_0(t)^{-4}\) suppressed, differentiating the first slot Green factor and applying the corresponding derivative to \(C\) gives
\[
 (4\pi r)^{-1}\left[\delta'(v)\Lambda+
 \delta(v)(-C_t/t+C/t^2-C_r/r)\right],\qquad
 \Lambda=C_t-C_r-C/t .
\]
The temporal combination in each slot is \(\partial_t-1/t\) after scaling, and the spatial contraction differentiates the radial Green factor and the radial covariance. For the spatial Fourier transform let \(\kappa=|k|\) and \(M(r)=\sin(\kappa r)/(\kappa r)\), with \(M=1\) at \(\kappa=0\). Radial integration with \(r^2 dr\) pairs \(\delta'(t-s-r)\) with \(rM(r)\Lambda(r)\) by a **positive** radial derivative. This yields the state energy kernel \(M[\partial_r(r\Lambda)-rC_t/t+rC/t^2-C_r]+M' r\Lambda\).

For \(l_\pm=(t-s\pm r)/2\) and \(p_\pm=(t+s\pm r)/2\), differentiation of the two interval averages gives
\[
 C_t-C_r=\frac{C+J(l_-)-J(p_-)}{r}.
\]
On the cone, \(l_-=0\), \(p_-=s\), \(l_+=r\), \(p_+=t\). Since \(J(0)=J'(0)=0\), one has \(r\Lambda=sC/t-J(s)\) there and \(\partial_r(r\Lambda)=(1-r/t)C_r-C/t+J'(s)/2\). The other endpoint identity on the cone is \(C_t+C_r=(-C+J(t)-J(r))/r\). Thus the Fourier transform of \(a_0^4\delta\rho\) contributed by the Gaussian velocity state relative to vacuum is
\[
 \int_a^b\widehat V(s,k)\left[
 M\left(\frac{J(r)-J(t)}t+\frac{rC}{t^2}+\frac{J'(s)}2\right)
  +M'\left(\frac{sC}{t}-J(s)\right)
 \right]ds ,\qquad r=t-s .
 \tag{1}
\]
The state difference is smooth and every local geometric subtraction is common at the observation point. Formula (1) uses the minimal stress directly.

## The jump of the full energy

The vacuum part outside the pulse is \(-[3\partial_t\widehat F_{\mathrm v}/t-3\widehat F_{\mathrm v}/t^2+\kappa^2\widehat F_{\mathrm v}]/6\), where \(\widehat F_{\mathrm v}=(\mathfrak h/2)\int_a^b \cos(\kappa(t-s))\widehat V(s,k)/(t-s)\,ds\) is the normalized vacuum Wick response. [Vacuum energy and Cauchy transform](https://github.com/the-omega-institute/trureturing-experiments/blob/af357c7056087a3f74aa5fb062b4603c4fdb3b46/experiments/quantum-geometry/radiation-spatial-trace-return/README.md)

For fixed real \(k\), analytically continue the formula for \(t\ge b+\eta_0\) to \(z\in\mathbb C\setminus([a,b]\cup\{0\})\) by using the late expressions for \(J\) and \(C\) in (1). At \(\kappa=0\) the formula uses the entire extension of \(M\) in \(r\). With \(w(s)=\widehat V(s,k)\), the vacuum singular terms of the integrand after suppressing \(w\) are
\[
 \frac{\mathfrak h}{4z(z-s)^2}+\frac{\mathfrak h}{4z^2(z-s)}-\frac{\mathfrak h\kappa^2}{12(z-s)} .
\]
In (1) the terms with poles at \(z=s\) follow from \(J(r)=Dr-\gamma/r^2\), the term \(-\gamma/r^2\) in \(C\), and \(M'=-\kappa^2r/3+O(r^3)\). They are \(-\gamma/[z(z-s)^2]-\gamma/[z^2(z-s)]+\gamma\kappa^2s/[3z(z-s)]\), modulo terms holomorphic near \([a,b]\). Replacing \(s/z\) by \(1\) in the last singular numerator only changes a holomorphic term. Therefore the full energy has the same jump as
\[
 \frac{d}{z}\int_a^b\frac{w(s)}{(z-s)^2}\,ds+
 \left(\frac{d}{z^2}-\frac{d\kappa^2}{3}\right)\int_a^b\frac{w(s)}{z-s}\,ds,\qquad
 d=\frac{\mathfrak h}{4}-\gamma=\frac{89\mathfrak h}{360}>0 .
\]
The upper-minus-lower jump of the simple Cauchy transform is \(-2\pi i w(q)\). Integration by parts expresses the double denominator integral as \(-\int w'(s)/(z-s)\,ds\), so its jump is \(+2\pi i w'(q)\). Zero full energy on the analytic domain gives
\[
 w'(q)=\left(\frac1q-\frac{\kappa^2q}{3}\right)w(q),\qquad a<q<b.
 \tag{2}
\]
The solutions are multiples of \(q e^{-\kappa^2q^2/6}\). Compact support inside \((a,b)\) forces a zero multiplier.

## Infinite observation sets

For each fixed finite time strip beyond the pulse, the Fourier energy data admit all spatial \(k\)-derivatives, because the spherical integrations stay within the finite causal expansion of the spatially compact source. Both \(M,M'\) and the cosine are analytic in \(|k|^2\) near zero. Induct on the order of a multi-index \(\alpha\) of spatial Fourier differentiation. Once all lower-order source jets have vanished for each \(s\), the energy jet \(\partial_k^\alpha\) at \(k=0\) is just the energy kernel evaluated at \(\kappa=0\) with input \(w_\alpha(s)=\partial_k^\alpha\widehat V(s,0)\). This includes the vacuum contribution.

At zero frequency the integrand is rational in \(z\) and can be expanded at reciprocal time \(1/z=0\). In fact the \(D\) terms of (1) reduce to \(D(1/2-s^2/z^2)\). All remaining terms are sums of bounded inverse powers of \(z\) and \(z-s\), with fixed smooth coefficients in \(s\in[a,b]\). They have a uniform convergent power series in \(1/z\) near zero. The zero-frequency kernel is also analytic near every finite observation time, since \(\operatorname{supp} V\) lies strictly before \(b\). An infinite bounded set of distinct observation times gives an accumulation point of zeros there. An unbounded set gives an accumulation point in reciprocal time. Either case gives a zero energy jet throughout the analytic domain by the identity theorem. Apply (2) at \(\kappa=0\) with \(w_\alpha\) to complete the induction. Spatial compact support makes \(\widehat V(s,\cdot)\) entire. Its vanishing jets at zero therefore imply \(V=0\), and \(P(tu)=0\) with zero incoming data gives \(u=0\).

## Finite observation sets and compact returns

For fixed late times \(T_i\) and an integer \(m\ge0\), choose \(p(s)=s^3\prod_i(T_i-s)^{m+4}\). For any real \(h\in C_c^\infty((a,b)\times U)\) and \(N>\deg p+2\), set \(V=pP^Nh\). At \(\kappa>0\), writing \(M=\sin(\kappa r)/(\kappa r)\) and \(M'=\cos(\kappa r)/r-\sin(\kappa r)/(\kappa r^2)\) shows that the maximum source denominators in the energy kernel are \(s^3\) and \(r^4\). The \(j\)-th late time derivative, \(0\le j\le m\), increases the maximum \(r\) exponent by at most \(j\). Multiplying by \(p\) clears all denominators at every selected \(T_i\), leaving polynomial coefficients times sine or cosine, of degree at most \(\deg p+2\). At \(\kappa=0\) the kernel has \(M=1\) and \(M'=0\), with the same upper bound on the polynomial degree. For the trace, use the Wick kernel with derivatives through \(m+2\), for which those denominator and degree bounds still hold. Integration by parts moves \((\partial_s^2+\kappa^2)^N\) onto the cleared test, where it successively lowers the polynomial degree and gives zero. The compact metric commutator used in the trace construction provides \(su\) with \(P(su)=spP^Nh\). The map from \(h\) to \(u\) is injective by wave uniqueness for compact sources and \(p>0\) on \((a,b)\). This gives the infinite-dimensional kernel for both simultaneous readings.

At the first nonzero finite Taylor order of a smooth semiclassical family that returns exactly to \(g_0\) outside the pulse interval, the geometric energy variation is zero on the late slices. If the classical comoving energy there has zero variation at that order, the quantum energy variation must vanish separately on those slices. With infinitely many all-space late slices, the compact coefficient of the metric at that order is forced to vanish by the result above. The conclusion uses the specified Gaussian state and the fixed late classical energy. The trace formulation permits any late classical matter whose trace vanishes. [Finite trace jets and the compact semiclassical return condition](https://github.com/the-omega-institute/trureturing-experiments/blob/4d91467efe6d4688bd782aace1e0a4f703bd8cbf/experiments/quantum-geometry/radiation-exact-spatial-return/README.md)

## Replay

The standard-library replay checks the state energy kernel using independent radial derivatives on a polynomial Wick fixture. It also checks the coefficient and the differential equation of the jump, plus the denominator bounds used at each finite slice. Supply the pinned exact-state trace and vacuum energy READMEs in that order when running the companion.

```sh
python3 ch39-radiation-exact-spatial-energy.py trace.md vacuum.md
```
