# Pulse memory of the exact infrared radiation solution

Use the exact continuum radiation solution \(a_0(\eta)=A\eta\) for \(\eta\ge\eta_0>0\). The minimally coupled massless scalar has the mixed quasifree state constructed by adding a positive Gaussian velocity spectrum \(f(k)\,dk\) to the incoming conformal vacuum. At \(\eta=0\) the added conformal field has zero displacement, and the specified random velocity has no zero-mode atom. The added conformal Wick square \(J_f\) obeys \(J_f(\eta)=D\eta-\gamma/\eta^2\) for \(\eta\ge\eta_0\), with \(D>0\), \(\gamma=\mathfrak h/360\) and \(\mathfrak h=\hbar/(4\pi^2)\). On that interval this state cancels the geometric trace and its energy correction exactly. The curvature couplings remain fixed. [Infrared radiation solution](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

Take a real smooth compact metric perturbation \(a_\lambda=a_0(1+\lambda u)\) supported in a positive conformal time interval \((a,b)\) with \(\eta_0<a<b\). Propagate the same incoming state through the pulse. The rescaled field is \(\chi_\lambda=a_\lambda\phi_\lambda\), its wave equation has conformal potential \(a_\lambda''/a_\lambda\), and the first variation of the potential is \(V=u''+2u'/\eta\). The comparison is to the fixed unpulsed state and geometry. After the pulse the geometries coincide, so local trace renormalization terms cancel between the two responses.

## Response of the Gaussian velocity contribution

Write \(I(t)=\int_0^t J_f(\tau)\,d\tau\), with \(J_f(t)=\int_0^\infty f(k)\sin^2(kt)/k^2\,dk\). The flat frequency-\(k\) solution with unit initial velocity is \(y_k(t)=\sin(kt)/k\). Its derivative with respect to \(\lambda\) is
\[
 \delta y_k(t)=\int_a^{\min(t,b)} V(s)\,y_k(t-s)y_k(s)\,ds .
\]
Integrating \(2y_k(t)\delta y_k(t)\) against \(f\) gives the full first-order response from the added positive covariance,
\[
 \delta J_f(t)=2\int_a^{\min(t,b)}
       V(s)\,[I(t)-I(s)-I(t-s)]\,ds .
 \tag{1}
\]
For a single \(k\), the corresponding term in \(I(t)\) is \(t/(2k^2)-\sin(2kt)/(4k^3)\). The identity
\(4\sin(kt)\sin(ks)\sin(k(t-s))=\sin(2ks)+\sin(2k(t-s))-\sin(2kt)\)
gives (1) without separately integrating the singular \(k^{-2}\) and \(k^{-3}\) terms. Each combined kernel is bounded at zero on finite time intervals. The moments of \(f\) control the time derivatives and high momentum integrals on those intervals.

For \(t>b+\eta_0\), each argument of \(I\) in (1) is above \(\eta_0\), and \(I(t)=Dt^2/2+\gamma/t+C_f\) there. The \(D\) term in (1) integrates to zero, since compact support gives \(\int sV(s)\,ds=\int s^2V(s)\,ds=0\). The incoming vacuum contribution after the pulse is \((\mathfrak h/2)\int V(s)/(t-s)\,ds\) by the retarded Wick-square calculation. Thus the full outgoing state variation at fixed outgoing metric is
\[
 \delta J(t)
 =K+(\mathfrak h/2-2\gamma)\int_a^b\frac{V(s)}{t-s}\,ds
       +\frac{2\gamma\mu_0}{t},\qquad
 K=-2\int_a^b V(s)(C_f+\gamma/s)\,ds,\qquad
 \mu_j=\int_a^b s^j V(s)\,ds .
 \tag{2}
\]
The infrared term alters the Stieltjes coefficient but leaves it strictly positive. [Pinned retarded vacuum contribution](https://github.com/the-omega-institute/trureturing-experiments/blob/c0c868b40cd273e81cd23cb9b042592e9efd4c56/experiments/quantum-geometry/radiation-conformal-retarded-kernel/README.md)

## Outgoing trace and energy

Since the background outside the pulse is identical, its trace variation there is
\[
 \delta T(t)=\frac{\delta J''-2\delta J'/t+2\delta J/t^2}{2A^4t^4}.
 \tag{3}
\]
The time variable \(t\) in these formulas is the conformal time \(\eta\). If (3) vanishes throughout any open interval in \(t>b+\eta_0\), the analytic function (2) solves the homogeneous Euler equation throughout that late interval and by analytic continuation throughout the late half-line. The homogeneous solutions are combinations of \(t^2\) and \(t\). Boundedness forces both coefficients to vanish, so \(\delta J=0\). Taking \(t\to\infty\) in (2) gives \(K=0\), and then multiplying by \(t\) and taking the limit gives \((\mathfrak h/2)\mu_0=0\). The remaining Stieltjes transform is identically zero. Its convergent moment expansion and polynomial density on the compact support give \(V=0\). The equation \((t^2 u')'=t^2V\) and compact support then give \(u=0\). A nonzero compact pulse therefore cannot return to the same radiation solution with zero outgoing trace variation across any such interval.

The conformal energy of the rescaled scalar after the pulse changes at first order by
\[
 \delta\mathcal E_f=\frac12\int_a^b V(s)J_f'(s)\,ds
      =\frac D2\mu_0+\gamma\int_a^b\frac{V(s)}{s^3}\,ds .
\]
Indeed the oscillator energy \((y_k'^2+k^2y_k^2)/2\) has derivative \((a_\lambda''/a_\lambda)y_ky_k'\) while the pulse acts. For the incoming vacuum the post-pulse conformal Minkowski energy is quadratic in the outgoing Bogoliubov coefficient, so its first variation vanishes. On the common outgoing metric this gives
\[
 a_0^4\,\delta\rho=\delta\mathcal E_f-\frac{\delta J'}{2t}+\frac{\delta J}{2t^2},
 \qquad \delta p=\frac{\delta T+\delta\rho}{3}.
 \tag{4}
\]
Differentiating (4) gives \((a_0^4\delta\rho)'=-a_0^4\delta T/t\), the exact first-order energy conservation identity in the outgoing region.

From (2),
\[
 \delta J(t)=K+\frac{\mathfrak h\mu_0}{2t}
                 +(\mathfrak h/2-2\gamma)\sum_{j\ge3}\frac{\mu_j}{t^{j+1}},
 \qquad t>b+\eta_0 .
\]
If \(K\ne0\), the leading trace variation is \(K/(A^4t^6)\). If \(K=0\) and \(\mu_0\ne0\), it is \(3\mathfrak h\mu_0/(2A^4t^7)\). If both vanish and \(u\ne0\), there is a first nonzero \(\mu_j\) at \(j\ge3\). In that case the leading trace is \((j+2)(j+3)(\mathfrak h/2-2\gamma)\mu_j/(2A^4t^{j+7})\). A constant change of the classical radiation normalization could offset the constant in (4) but would leave (3) unchanged.

## Replay

The replay checks the three-sine Duhamel kernel, the identities for compact test pulses, and the energy and trace coefficients. It also compares the exact late-time expression with the same formula computed from its primitive and tests the three leading trace cases.

~~~sh
python3 -B ch39-radiation-infrared-pulse-memory.py
~~~
