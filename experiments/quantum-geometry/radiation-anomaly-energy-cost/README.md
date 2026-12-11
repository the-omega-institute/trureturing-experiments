# Excitation energy required for late radiation anomaly cancellation

Use the homogeneous isotropic continuum model \(a(\eta)=A\eta\) with a minimally coupled massless scalar and the fixed zero-cosmological-constant stress prescription. Put \(\mathfrak h=\hbar/(4\pi^2)\). In the plane-wave covariance use a measurable occupation \(n(k)\ge0\) and pair coefficient \(m(k)\) satisfying \(|m|^2\le n(n+1)\). Allow cancellation between the occupation and pair terms at low momentum. We consider Hadamard states with finite conformal excitation energy
\[
 E=2\mathfrak h\int_0^\infty k^3 n(k)\,dk .
\]
An additional homogeneous zero-momentum covariance contributes a polynomial of degree at most two to the conformal Wick square and a nonnegative conformal energy. The energy bound below also applies in its presence. The exact future field equation requires
\[
 J(\eta)=C\eta^2+D\eta-\frac{\mathfrak h}{360\eta^2}
 \qquad (\eta\ge\eta_0>0).
\]
The positive Gaussian infrared construction provides at least one finite-energy state in this class. Its exact energy and pressure match the radiation metric after the normalization of \(A\) and the classical radiation constant. [Exact infrared state and trace equation](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

## Positive lower bound and exact start-time scaling

Take a real test \(q\in C_c^\infty((1,2))\) whose moments of orders zero through two vanish and whose inverse-square moment is nonzero. For instance \(q=-\rho'''\) with a nonzero nonnegative smooth bump \(\rho\) has \(-\int q(t)t^{-2}\,dt=24\int\rho(t)t^{-5}\,dt>0\). Use the Fourier convention \(\widehat q(k)=\int e^{-ikt}q(t)\,dt\). Define
\[
 L_q=-\frac1{360}\int_1^2 q(t)t^{-2}\,dt,\qquad
 b(k)=|\widehat q(2k)|,\quad
 C_q=\sup_{k>0}\frac{b(k)}{k^2},\qquad
 D_q^2=\int_0^\infty\frac{b(k)^2}{k}\,dk .
\]
The vanishing moments imply \(b(k)=O(k^3)\) at zero. The Fourier transform decreases faster than any power, so \(C_q,D_q\) are finite and positive. Choose the sign of \(q\) so that \(L_q>0\).

With \(q_{\eta_0}(t)=q(t/\eta_0)/\eta_0\), the exact trace equation fixes the sampled Wick square to \(L_q\mathfrak h/\eta_0^2\). The moment cancellations remove the time-independent occupation and all homogeneous polynomial terms. The remaining integral is absolutely convergent, even when \(\int kn=\infty\), because \(|m|\le n+\sqrt n\) and Cauchy–Schwarz gives
\[
 \left|2\mathfrak h\int_0^\infty k m(k)\widehat q(2\eta_0 k)\,dk\right|
 \le \eta_0^2 C_q E+\sqrt{2\mathfrak h E}\,D_q .
\]
One obtains the paired expression by applying the time test before the low-momentum cutoff is removed. At any positive low cutoff the occupation term multiplies \(\int q=0\). Smooth Hadamard Cauchy covariance gives the resulting distributional Wick square, and the bound supplies the absolute limit of the tested pair integral. Thus, with \(x=E\eta_0^4/\mathfrak h\), every solution satisfies \(L_q\le C_q x+\sqrt{2x}\,D_q\). In particular,
\[
 x\ \ge\
 \left(\frac{\sqrt{2D_q^2+4C_q L_q}-\sqrt2 D_q}{2C_q}\right)^2>0 .
\]
An optional homogeneous zero mode only adds to \(E\) and leaves the tested Wick square unchanged.

For the infimum over this spectral class the start-time scaling is exact:
\[
 E_{\min}(\eta_0)=\eta_0^{-4}E_{\min}(1),\qquad
 0<E_{\min}(1)<\infty .
\]
Indeed \(n_{\eta_0}(k)=n_1(\eta_0 k)\), \(m_{\eta_0}(k)=m_1(\eta_0 k)\) preserve the covariance inequality. The corresponding point-split differences rescale by the flat massless dilation, so smoothness and the Hadamard condition persist. They give \(J_{\eta_0}(\eta)=\eta_0^{-2}J_1(\eta/\eta_0)\) and \(E_{\eta_0}=\eta_0^{-4}E_1\). Rescaling in the opposite direction gives equality of infima. Homogeneous zero-mode Cauchy data can be dilated as well. The upper bound comes from the finite-energy exact construction. This statement concerns conformal excitation energy density and allows the geometric normalization to match the resulting total conserved radiation density.

## Sharp energy optimization for a single time test

Work in units \(\eta_0=1\). Let \(B=2\mathfrak h\int k\,\operatorname{Re}[m(k)\widehat q(2k)]\,dk\) denote the sampled Wick square. To maximize \(B\) at fixed energy, the optimal phase of \(m\) aligns the integrand and saturates the covariance inequality. For \(\lambda>C_q\) put \(d(k)=\lambda k^2\). Direct minimization over \(n\ge0\) gives
\[
 \inf_{n\ge0}\big[d n-b\sqrt{n(n+1)}\big]
     =\frac{\sqrt{d^2-b^2}-d}{2},\qquad
 n_\lambda=\frac12\left(\frac{d}{\sqrt{d^2-b^2}}-1\right).
\]
For \(b=0\) the minimizer is \(n=0\). The infimum of \(\lambda E-B\) is consequently \(-H_q(\lambda)\) with
\[
 H_q(\lambda)=\mathfrak h\int_0^\infty k
                 [d(k)-\sqrt{d(k)^2-b(k)^2}]\,dk .
 \tag{1}
\]
Equality is attained by the phase-aligned pure mode covariance with this \(n_\lambda\). Its pair magnitude is \(b/(2\sqrt{d^2-b^2})\). At zero the ratio \(b/d=O(k)\) gives \(n_\lambda=O(k^2)\), \(|m_\lambda|=O(k)\), and at infinity both decrease faster than any power. Thus it has finite energy and a smooth two-point difference from the vacuum. Purity follows from the modewise saturation and the dense real space of compact Cauchy tests in the corresponding one-particle norm. In this case the squeeze parameters are bounded and tend to zero at both ends, so the norm is equivalent to that of the original conformal vacuum. The real density transfers by the bounded invertible symplectic squeeze on the momentum Hilbert space.

The bound \(B\le\lambda E+H_q(\lambda)\) reaches its optimum for any prescribed target \(B>0\). The aligned state has
\[
 B_\lambda=\mathfrak h\int_0^\infty
            \frac{k\,b(k)^2}{\sqrt{\lambda^2k^4-b(k)^2}}\,dk .
 \tag{2}
\]
This is strictly decreasing and continuous for \(\lambda>C_q\) and tends to zero as \(\lambda\to\infty\). The maximum \(C_q\) is reached at a positive finite momentum \(k_*\), since \(b(k)/k^2\to0\) at both endpoints. This quotient is smooth near a positive maximum. It is bounded below there by \(C_q-O((k-k_*)^2)\). For (2) the resulting lower bound near \(k_*\) is proportional to \(\int_{-\epsilon}^{\epsilon}[\lambda-C_q+u^2]^{-1/2}\,du\), which diverges as \(\lambda\downarrow C_q\). Thus every positive target determines a unique \(\lambda>C_q\). The optimal energy to reach that target is \((B-H_q(\lambda))/\lambda\), attained by the displayed state. In particular (2) with \(B=L_q\mathfrak h\) yields a computable lower bound for the full late-time constraint.

At \(\lambda=C_q\), (1) stays finite. The pointwise optimizer has diverging energy near a maximizing momentum and cannot attain the critical infimum at finite energy. On bounded annuli avoiding that set the critical minimizers are finite. As the excluded sets shrink and the annuli exhaust the momentum line their integral deficits converge to (1) by domination. The maximizing set has measure zero because \(b(k)^2-C_q^2 k^4\) is real analytic and has a nonzero value somewhere. For \(\lambda<C_q\) the functional is unbounded below because \(b>\lambda k^2\) on an open interval and large aligned occupation there lowers the functional without bound. These single-test optimizers solve the relaxed variational problem. The energy infimum with an entire half-line of trace constraints obeys the bounds and scale law above.

## Replay

The companion compares the analytic optimizer with the covariance inequality and tests the multiplier equation using the transform of a compact spline. Its independent time moment comes from a positive Laplace integral. This fixes the test target without evaluating the oscillator variational formula.

~~~sh
python3 -B ch39-radiation-anomaly-energy-cost.py
~~~
