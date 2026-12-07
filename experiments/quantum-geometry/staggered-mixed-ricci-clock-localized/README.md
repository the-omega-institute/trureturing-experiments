# A localized cubic direction in the reduced compact lapse Hessian

The third-order mixing survives spatially varying coefficients in the exact compact constraint data. Smooth trace and matter packets tangent to the homogeneous lapse condition give a negative spatial Hessian of order the cube of the wave number. The statement uses the conformal and matter-position chart at fixed trace momentum. [Frozen symbol](https://github.com/the-omega-institute/trureturing-experiments/pull/1535) · [Exact compact constraint data](https://github.com/the-omega-institute/trureturing-experiments/pull/1531) · [Research issue #1536](https://github.com/the-omega-institute/trureturing-experiments/issues/1536)

## Reduced lapse functional

Use plane-symmetric configurations \(\gamma=e^{2w(x)}\delta\), matter positions \(\phi_h(x),\phi_l(x)\), zero matter momenta, and \(\pi^{ij}=(q/3)\sqrt\gamma\gamma^{ij}\) at a fixed nonzero constant \(q\). The momentum constraint holds exactly throughout this family. This canonical slice keeps the trace momentum fixed as the lapse varies. The positive lapse square root \(u\) comes from the lowest eigenvalue \(\ell\) of the operator
\[
  -4f\Delta_\gamma+c\mathcal R-U_m+\lambda B,\qquad
  B=-2e^{-4w}w''\phi_h'\phi_l'.
\]
After fixing the eigenfunction normalization, the remaining homogeneous condition is \(\ell=q^2/(3S)\). The reduced spatial functional at fixed trace momentum is \(q^2/(3S)-\ell\). The first term is constant. Its Hessian can be restricted to directions with \(\ell'=0\). [Ground-state lapse equation](https://arxiv.org/pdf/1106.2131)

Normalize \(\int e^{3w}u^2=1\). Write \(a\) for the lapse operator form and \(b(u,v)=\int e^{3w}uv\) for the normalization form. The mixed term in \(a(u,u)\) is
\[
 -2\lambda\int e^{-w}u^2 w''\phi_h'\phi_l'.
\]
On a direction \((\zeta,\chi_h,\chi_l)\) tangent to \(\ell'=0\), differentiating the generalized eigenvalue equation gives
\[
 \ell''=(a''-\ell b'')(u,u)-2\langle j,(a-\ell b)_\perp^{-1}j\rangle,
 \qquad j=(a'-\ell b')(u,\cdot).
\]
The inverse acts orthogonally to the ground state in the \(b\) inner product. The spectrum has a positive gap on this complement. A component of \(u'\) imposed by differentiating the normalization pairs to zero with \(j\) since \(j(u)=\ell'=0\).

## Localized packets and the quadratic form

For wave number \(n\), take \(\zeta_n=\kappa(x)\cos(nx)\), \(\chi_l=\sigma\kappa(x)\sin(nx)\), and \(\chi_h=0\), where the smooth cutoff \(\kappa\) is supported in an interval with \(\lambda\phi'_h\) of a fixed nonzero sign. Choose \(\sigma\) so that \(\sigma\lambda\phi'_h>0\) there. The only third-order term in the Hessian of \(-\ell\) at fixed \(u\) is
\[
 4\lambda\int e^{-w}u^2\phi_h'\zeta_n''\chi_l'
 =-2 n^3 \int e^{-w}u^2 |\lambda\phi_h'|\kappa^2+O(n^2).
\]
Each packet derivative falling on the fixed cutoff costs one less power of \(n\). The oscillating part of \(\cos^2(nx)\) integrates by parts against a smooth coefficient. All other terms in \(a''-\ell b''\) have at most two derivatives across the two varied fields.

The first variation \(j\) has \(H^{-1}\) norm \(O(n)\). For terms with \(\zeta_n''\), integrate by parts once before estimating against an \(H^1\) test function. The remaining terms have at most one derivative of the packet. The elliptic form is coercive on the ground-state complement by its spectral gap and positive leading coefficient. Its inverse is bounded from \(H^{-1}\) to \(H^1\), so the response term costs \(O(n^2)\). The normalized lapse therefore leaves the leading negative term in place.

For these oscillating variations \(\ell'(\zeta_n,\chi_h,\chi_l)=O(n^{-m})\) for every fixed \(m\), since the first variation integrates against smooth coefficients after all derivatives on the packets are moved by parts. If the derivative is nonzero on the support interval as a linear functional, choose a fixed smooth supported direction \(\psi\) with \(\ell'(\psi)=1\) and subtract that first variation times \(\psi\). If it vanishes there, the packets are tangent already. The correction preserves the cubic coefficient and localization. The squared \(L^2\) norms of the pair tend to \(\int\kappa^2>0\). Hence the tangent-direction Rayleigh quotients in this chart tend to minus infinity at rate \(n^3\). In particular the chart Hessian has no bounded extension as a form on \(H^s\) pairs for \(s<3/2\).

This result concerns the Hessian in the conformal and matter-position chart restricted to the linearized homogeneous condition. An actual curve of fixed-\(q\) exact constraint data must also account for its second-order displacement. The time-dependent Cauchy problem remains open.

## Rational Fourier replay

The exact replay isolates the weak-background contribution from \(\phi_h'=-\epsilon\sin x\) with \(u=1+O(\epsilon)\). It uses the trigonometric envelope \(1+\frac12\cos y\), \(y=x-\pi/2\), to check the variable-gradient term without approximating the ground state. Its reduced leading coefficient for \(\lambda\epsilon=1\) in the linear coefficient calculation is \(-8n^3/9-4n/9\). The localized result above uses smooth support inside a sign interval and the exact eigenfunction weight.

~~~sh
python3 ch39-mixed-ricci-clock-localized.py
~~~
