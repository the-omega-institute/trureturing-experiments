# Running-coupling cutoff limit and the local vorticity response

The positive oscillator realization has a finite nontrivial kinetic correction at fixed momentum if its coupling tends to zero as the reciprocal of the cutoff logarithm. The limiting transverse wave has a real oscillator pole. For a positive coefficient of the logarithmic correction, the assembled local vorticity response has a spacelike contribution. [Positive cutoff realization](https://github.com/the-omega-institute/trureturing-experiments/pull/1658) · [Research issue #1659](https://github.com/the-omega-institute/trureturing-experiments/issues/1659)

## Remove the cutoff at fixed nonzero momentum

Fix \(K>0\), the original massive doublet, and the positive oscillator bath with bare wave kinetic coefficient one and algebraic shift stiffness \(-\kappa=-K^2/2\) in the inverse. Use zero bare static wave–shift mixing and the single wave counterterm that sets the wave Schur inverse at zero frequency to \(\omega_0^2\). Let
\[
 L_\Lambda=\log(\Lambda/\mu),\qquad
 g_\Lambda L_\Lambda\longrightarrow\gamma>0
\]
for a fixed reference frequency \(\mu>0\). The fixed-momentum ultraviolet matrix of the matter cut is \(\rho(s,K)=K^2s^2\mathcal C+O_K(s)\), with \(\mathcal C\succ0\). In the finite-cutoff response,
\[
 \Pi_\Lambda(0)=\frac{K^2}{2\pi}\mathcal C\,\Lambda^2+O_K(\Lambda),
 \qquad
 \Pi_\Lambda(z)-\Pi_\Lambda(0)=
 \frac{K^2}{\pi}\mathcal C\,z^2L_\Lambda+O_K(1).
\]
The second estimate is uniform for \(z\) on compact subsets off the real cuts. Expanding \(1/(s^2-z^2)-1/s^2\) in the tail gives \(z^2/s^4\) plus an integrable remainder after multiplication by the spectral measure. At regular real frequencies the same estimate holds for the boundary value, using the finite-frequency Cauchy integral before taking the cutoff limit.

Write \(D_0=D_\Lambda(0)\), \(\delta D=D_\Lambda(z)-D_0\), and \(u_0=(1,-(D_0)_{bA}/(D_0)_{bb})^{\mathsf T}\). The exact Schur difference is
\[
 S_\Lambda(z)-S_\Lambda(0)
 =u_0^{\mathsf T}\delta D u_0-
 \frac{(\delta D_{Ab}+(u_0)_b\delta D_{bb})^2}
      {(D_0)_{bb}+\delta D_{bb}} .
\]
This follows by completing the constrained quadratic form around the static shift. Here \((D_0)_{bb}=-\kappa-g_\Lambda(\Pi_\Lambda(0))_{bb}\) tends to minus infinity and \((u_0)_b\to-\mathcal C_{bA}/\mathcal C_{bb}\). The changes \(\delta D\) stay bounded on each specified frequency compact set. The last quotient tends to zero and the first term converges. The resulting inverse is
\[
 S_\infty(z,K)=\omega_0^2-z^2(1+\ell^2 K^2),
 \qquad
 \ell^2=\frac{\gamma}{240\pi^2(1+3\sqrt3)}.
\]
The coefficient uses \(\mathcal C_{AA}-\mathcal C_{Ab}^2/\mathcal C_{bb}\), because the static shift converges to its minimizing direction. Finite-frequency matter absorption in the inverse is multiplied by \(g_\Lambda\) and vanishes at regular frequencies. The limiting wave response has real poles at \(\pm\omega_0/\sqrt{1+\ell^2 K^2}\). The positive stiffness at every finite cutoff gives a projected spectral probability measure in squared frequency for the canonically normalized wave. Its Stieltjes transform is \(S_\Lambda(z)^{-1}\). The transforms converge off the real axis, and their kernels vanish at infinity, so the measures converge vaguely to \((1+\ell^2K^2)^{-1}\delta_{\omega_0^2/(1+\ell^2K^2)}\) by uniqueness. Thus the finite-frequency continuum weight disappears. The remaining fraction of the original canonical weight leaves every bounded frequency interval.

## The vorticity test of metric causality

Assemble the limiting transverse wave responses with \(\omega_0=K/\sqrt2\) at every \(K>0\). Use the canonically normalized perturbation of the æther covector. Its spatial curl is a local gauge-invariant observable since a linear coordinate change adds a spatial gradient to that covector. The double curl of the retarded wave response has Fourier multiplier
\[
 (K^2\delta_{ij}-k_i k_j)\,
 \frac{\theta(t)\sin(\omega_\ell(K)t)}{(1+\ell^2 K^2)\,\omega_\ell(K)},
 \qquad
 \omega_\ell(K)=\frac{K}{\sqrt{2(1+\ell^2 K^2)}} .
\]
The right derivative at \(t=0\) has multiplier \((K^2\delta_{ij}-k_i k_j)/(1+\ell^2 K^2)\), with differentiation valid on Schwartz spatial tests. The same assembled time response is obtained from the fixed-\(K\) cutoff measures under Schwartz spatial tests. For each time the sine divided by frequency is continuous in squared frequency and vanishes at infinity, while the projected response is bounded by \(|t|\) uniformly in \(K\) and the cutoff. After the double curl this still permits dominated convergence in spatial momentum. The right derivative of the limiting response uses the remaining finite-frequency weight. At each finite cutoff the canonical right derivative uses the full probability measure. The two operations therefore give different derivatives. The inverse transform of \(1/(1+\ell^2 K^2)\) is \(Y_\ell(r)=e^{-r/\ell}/(4\pi\ell^2r)\). Thus away from the origin the derivative has tensor \((-\Delta\delta_{ij}+\partial_i\partial_j)Y_\ell\). Its trace is \(-2Y_\ell/\ell^2\), nonzero at every positive radius. A kernel supported in the metric forward cone would pair to zero with every spatial test supported away from the origin for an initial open interval of positive times. Its right derivative would then vanish on all such tests. The noncontact Yukawa derivative rules out that support for the assembled limit. [Earlier local vorticity test](https://github.com/the-omega-institute/trureturing-experiments/pull/1622)

The exact massless density gives a closed-form cutoff integral with the same ultraviolet coefficient. The replay uses that reference to check the running Schur inverse at several imaginary frequencies and evaluates the noncontact vorticity trace. The massive transfer in this fixed-momentum limit follows from the stated large-energy bound.

~~~sh
python3 ch39-aether-spin-one-cutoff-running.py
~~~
