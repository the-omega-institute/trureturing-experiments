# Ordered quantum readings of the growing radiation coefficient

Use the homogeneous continuum linear response about \(a=A\eta\), with \(\eta>0\), \(A>0\), and background proper time \(t=A\eta^2/2\). The incoming minimally coupled massless scalar is in the conformal plane-wave vacuum. The deterministic retarded constraint defines a growing amplitude \(\mathcal P(S)\) for a smooth compact conformal-energy source \(S(\eta)\). Its proper-time weight is \(\omega\), and \(\omega(t)<0\) for sufficiently large \(t\). The matter fluctuations below are defined by a spatial-volume limit at fixed radiation geometry. The metric response used to pull the source back to a time test is the continuum response.

## Pulling the response back to a time test

Write \(\mathfrak h=\hbar/(4\pi^2)\). The response weight acts on the source \(\sigma=(t^{-1/4}\widehat G)'\), where \(\widehat G=4\eta^{1/2}\int_{\eta_i}^\eta S(s)ds/\mathfrak h\). The change of variables gives
\[
 \mathcal P(S)=\frac{4}{\mathfrak h}(2/A)^{1/4}
           \int_{\eta_i}^\infty\omega(t(\eta))S(\eta)d\eta .
\]
If \(\xi_\rho\) is the spatially averaged centered energy reading and \(\chi\) is a real smooth compact proper-time switch, insert \(S=a^4\chi\xi_\rho\). Then
\[
 \mathcal P(a^4\chi\xi_\rho)=\int j(t)\xi_\rho(t)dt,\qquad
 j(t)=m(t)\chi(t),\qquad
 m(t)=\frac{4}{\mathfrak h}(2/A)^{1/4}a(t)^3\omega(t).
 \tag{1}
\]
The factor \(a^3\) results from \(dt=a\,d\eta\). A conserving external scalar stress uses the switched energy density and the isotropic pressure obtained from its distributional proper-time conservation law. Equation (1) gives the source pairing directly. Each such pairing is a centered Wick-stress observable with the usual spacetime smearing. It defines a growth-amplitude measurement by duality with the deterministic response.

The weight is smooth on every compact subinterval of the regular incoming interval. For a bounded adjoint input \(\varphi\), put \(H_\varphi(r)=\int_r^\infty E_*(t,r)\varphi(t)dt\), where \(E_*\) is the exponentially weighted proper-time remainder. The kernel is smooth up to the diagonal with \(E_*(r,r)=0\). Its fixed-order derivatives in the second argument have integrable bounds in \(t\), locally uniformly in \(r>t_i\). This follows by Taylor expansion at the diagonal and exponential decay of the weight for large \(t-r\). Differentiating \(H_\varphi\) once therefore needs only bounded \(\varphi\). If \(\varphi\) has \(k\) bounded continuous derivatives on a late interval, \(H_\varphi\) has \(k+2\), by differentiating the boundary terms. The adjoint equation for \(\psi\) has the form
\[
 (\mathcal B^*\varphi)(q)
  =a_*\int_q^\infty H_\varphi(r)dr+
       \int_0^\infty e^{-p_*x}k_{\rm s}(x)H_\varphi(q+x)dx .
\]
The first term converges by the column bound and the second has an integrable convolution kernel. The same bounds for derivatives on late intervals, together with compact-interval differentiation on the preceding regular interval, justify bootstrap in \(\psi=1-\mathcal B^*\psi\). Thus \(\psi\) has a smooth representative and \(\omega'(s)=-a_*e^{-p_* s}s^{1/4}\psi(s)\). On a compact interval where \(m<0\), every nonnegative smooth compact test \(g\) is realized as \(j=-g\) by the nonnegative switch \(\chi=g/(-m)\).

## Spatial-volume limit and ordered covariance

Put the scalar field first on cubic coordinate tori of volume \(\mathcal V\). Quantize each nonzero reciprocal mode in the same conformal vacuum. Use a fixed Gaussian homogeneous canonical factor. Write \(Y_\mathcal V(j)=\int j(t)\xi_{\rho,\mathcal V}(t)dt\), where the spatial mean and the subtraction of its reference expectation are included. Let
\[
 X_\mathcal V(j)=2\sqrt{\mathcal V}\,Y_\mathcal V(j)/\hbar .
\]
One real oscillator of nonzero momentum magnitude \(P\) contributes \(\mathcal V^{-1/2}(2D_j a^\dagger a+B_j a^2+\overline B_j(a^\dagger)^2)\). In the coordinate \(z=2\eta\), set
\[
 q_j(z)=\frac{j(t(z))\mathcal H(z)}{2a(z)^3},
 \qquad b_j=q_j'+q_j/z,\qquad
 \mathcal H=\partial_\eta\log a=2/z.
\]
The plane-wave solution \(e^{-iP\eta}/(a\sqrt{2P})\) gives
\(P B_j(P)=\widehat b_j(P)\), with the Fourier sign \(e^{-iPz}\). Indeed the proper-time derivative term plus the gradient term has pair amplitude \(a^{-4}e^{-2iP\eta}(i\mathcal H+\mathcal H^2/(2P))\). Changing \(dt\) to \(a\,dz/2\), multiplying by \(P\), and integrating by parts gives the stated transform. The number coefficient has magnitude \(O(P+P^{-1})\) on each fixed compact window, and \(|B_j|\le C/P\) at the origin with arbitrarily fast inverse-power decay at infinity. The homogeneous oscillator contribution tends to zero on the vacuum in \(L^2\).

For each fixed family of windows the ordered characteristic functions in the reference vacuum converge as follows.
\[
 \lim_{\mathcal V\to\infty}
 \left\langle\prod_{j=1}^m e^{i s_j X_\mathcal V(j)}\right\rangle_0
 =\exp\!\left[-\frac12\sum_j s_j^2 K(j,j)
                    -\sum_{i<j}s_i s_j K(i,j)\right],
 \qquad
 K(i,j)=\pi^{-2}\int_0^\infty\widehat b_i(P)
                                    \overline{\widehat b_j(P)}\,dP .
 \tag{2}
\]
To verify the volume limit, retain a fixed positive momentum annulus. Each scalar vacuum ordered product has zero first term and second ordered moments \(2B_i\overline B_j/\mathcal V\), with per-oscillator remainder \(O(\mathcal V^{-3/2})\). There are \(O(\mathcal V)\) oscillators on the annulus. The cell volume is \((2\pi)^3/\mathcal V\), including both real sine and cosine modes. This gives the annular Gaussian exponent. The vacuum \(L^2\) norm of each removed contribution is bounded by its low and high squared-pair coefficient sums. The \(P^{-1}\) bound and rapid upper decay make these tend to zero uniformly as the annulus widens. The spectral bound for the difference of each removed exponential from the identity and telescoping products then give (2).

For disjoint windows the real cross covariance in (2) vanishes. Its imaginary part for the left and right windows is
\[
 \operatorname{Im}K(1,2)=\pi^{-2}
       \int\!\!\int\frac{b_1(z)b_2(v)}{v-z}\,dz\,dv .
\]
With two nonnegative \(q\)'s supported close enough that \((v-z)^2<zv\) throughout the support product, integration by parts makes this strictly negative. Reversing the two exponentials changes the limiting characteristic phase. Both growth-amplitude readings may use nonnegative physical switches, because their two effective windows have the common negative sign in (1), which leaves \(K\) invariant. Choosing pairs on a common fixed late interval with separation \(d\) also gives the sharp normalized imaginary covariance deficit \(\pi^4/[2\log^2(2R/d)]\) to leading order, by applying the compressed Carleman calculation to the freely selectable \(q_j\). One can also let the gap and the reciprocal mesh \(h=2\pi\mathcal V^{-1/3}\) tend to zero together. In this radiation geometry the exact Fourier coefficients agree with those of the joint-window calculation. The homogeneous contribution to the normalized pair covariance is \(O(\mathcal V^{-1})\|b_i\|_2\|b_j\|_2\), because its fixed canonical momentum gives a time coefficient bounded by the mass of the unnormalized window, which is bounded by \(\|b\|_2\). Thus the \(O(h)\) uniform covariance estimate and the full classification of optimal weak limits transfer. For example a gap \(d=h^3\) gives unit prelimit variances after exact reference standardization and an ordered weak limit whose diagonal variances are \(1/2\) and whose left-to-right cross term is \(-i/2\).

## Can a switch cancel the quantum source?

For every nonzero compact smooth switch supported where \(m<0\), the limiting variance in (2) is strictly positive. Indeed \(\operatorname{Var}(X(j))=\pi^{-1}\int |b_j|^2dz\), and \(b_j=0\) would imply \((zq_j)'=0\). Compact support would force \(q_j=0\), hence \(m\chi=0\). The same implication applies to signed combinations of switches. If they have disjoint supports and at least one coefficient is nonzero, their effective energy test is nonzero, so the variance of their combined growth reading stays positive in the spatial-volume normalization. In particular compensating the projection of a prescribed classical history with two pulses cannot make the corresponding quantum fluctuations vanish. This conclusion uses the deterministic amplitude map on each measured time test and the centered incoming stress.

The growing coefficient is an observable of the scalar stress together with its prescribed deterministic retarded response. The construction gives its ordered statistics through centered stress measurements and uses a continuum response kernel throughout.

## Replay

The companion verifies the proper-time measure in exact arithmetic and compares the two equivalent integrals for the imaginary covariance of separated switches. It checks a positive variance for signed combinations of disjoint tests. [Source weight](https://github.com/the-omega-institute/trureturing-experiments/blob/3641abac6f212d9e36f1007f02b77b9a61c3a5c9/experiments/quantum-geometry/radiation-retarded-source-weight/README.md) · [Joint lattice limit](https://github.com/the-omega-institute/trureturing-experiments/blob/063aeed4441300911cbe53b90b2bad0a77055edf/experiments/quantum-geometry/radiation-window-joint-rate/README.md) · [Optimal-window weak limits](https://github.com/the-omega-institute/trureturing-experiments/blob/a7a967b924e601532367e924ab536ab7a04888a7/experiments/quantum-geometry/radiation-window-sharp-weak-limit/README.md)

~~~sh
python3 -B ch39-radiation-quantum-growth-projection.py
~~~
