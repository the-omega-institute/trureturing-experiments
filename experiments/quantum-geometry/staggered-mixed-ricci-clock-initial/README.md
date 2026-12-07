# Compact initial data with an active mixed Ricci term

The negative homogeneous trace sector of the stable clock model admits exact continuum constraint data on a compact torus. A constant trace momentum shifts the lowest eigenvalue of the lapse operator to zero. In the example below both scalar fields and the mixed Ricci density are nonzero on the initial surface. [Quadratic compact constraint](https://github.com/the-omega-institute/trureturing-experiments/pull/1529) · [Research issue #1530](https://github.com/the-omega-institute/trureturing-experiments/issues/1530)

## Momentum and lapse equations

Use the two-derivative action of #1529, with shear and trace coefficients \(a,b\), spatial curvature coefficient \(c\), spatial lapse-gradient coefficient \(f\), and mixed Ricci coefficient \(\lambda\). Write \(S=a+3b\). Assume \(a,c>0,\ 0<f<2c,\ a+b\ne0,\ S/(a+b)>0,\ S<0\). Choose a metric \(\gamma\), canonical matter positions \(\phi_A\) and zero canonical momenta for the matter. Take gravitational momentum
\[
 \pi^{ij}=(q/3)\sqrt{\gamma}\,\gamma^{ij}
\]
with \(q\) constant on the torus. The covariant divergence of the metric density is zero, so the momentum constraints hold exactly. The canonical relation gives \(K=q/S\), trace-free curvature zero, and gravitational kinetic density divided by volume density \(q^2/(3S)\).

Put
\[
 U_m=\tfrac12\sum_A(|\partial\phi_A|_\gamma^2+m_A^2\phi_A^2),\qquad
 B=\mathcal R^{ij}\partial_i\phi_h\partial_j\phi_l.
\]
For \(v=\sqrt N>0\), the lapse-dependent Hamiltonian at fixed canonical data is the integral of
\[
  \sqrt\gamma\left[(q^2/(3S)-c\mathcal R+U_m-\lambda B)v^2
                   -4f|\partial v|_\gamma^2\right].
\]
Varying \(v\) gives
\[
 L v=\frac{q^2}{3S}v,\qquad L=-4f\Delta_\gamma+c\mathcal R-U_m+\lambda B .
\]
Thus a negative lowest eigenvalue \(\ell\) of \(L\) gives a real trace momentum with \(q^2=3S\ell\). The positive ground eigenfunction on the connected torus gives the lapse, up to a spatially constant normalization. This is an application of the ground-state lapse condition to the specified momentum and matter profiles. [Donnelly and Jacobson, equations (20)–(22)](https://arxiv.org/pdf/1106.2131)

## A smooth family and its leading charge

Use \(2\pi\)-periodic spatial coordinates, \(\gamma=e^{2w}\delta,\ w=\epsilon\cos x\), \(\phi_h=\epsilon\cos x\) and \(\phi_l=\epsilon\cos(2x)\). Take \(a=c=f=3,\ b=-4,\ m_h=3,\ m_l=2\), and any prescribed finite \(\lambda\). In this metric,
\[
 B=8\epsilon^3 e^{-4\epsilon\cos x}\sin^2x\cos^2x.
\]
For positive \(\epsilon\) it is nonnegative and has a strictly positive mean. The sign changes with \(\epsilon\). The density affects the exact lapse eigenvalue when \(\lambda\ne0\).

Integration by parts gives the conformal identity
\[
 \int dV_\gamma\,(4f|\partial v|_\gamma^2+c\mathcal Rv^2)
 =\int dx\, e^w \left[
 4f|\partial v+(c/f)v\partial w|^2
 - (4c^2/f-2c)v^2|\partial w|^2\right].
\]
The trial \(v=e^{-cw/f}\) has a negative Rayleigh quotient for sufficiently small nonzero \(\epsilon\). The curvature and matter terms contribute strictly negatively at order \(\epsilon^2\). The mixed term is of order \(\epsilon^3\).

The lowest eigenvalue at \(\epsilon=0\) is simple and separated from the first nonzero eigenvalue of the flat torus Laplacian. The normalized eigenpair depends smoothly on \(\epsilon\). Equivalently, at the flat eigenpair the derivative of the eigenvalue equation and normalization reduces to the invertible Laplacian on mean-zero functions and the constant-mode equation. With the unweighted mean of \(v\) fixed at one, its first-order correction is \(-(c/f)\cos x\). Substitution into the conformal identity shows that
\[
 \ell(\epsilon;\lambda)
   =-\epsilon^2\left[
         (4c^2/f-2c)\langle|\partial\cos x|^2\rangle
         +\tfrac14(1+4+m_h^2+m_l^2)\right]+O(\epsilon^3)
   =-\tfrac{15}{2}\epsilon^2+O(\epsilon^3).
\]
Here the brackets denote the normalized flat volume average. Comparing eigenvalues with and without the mixed term gives
\[
  \ell(\epsilon;\lambda)-\ell(\epsilon;0)=\lambda\epsilon^3+O(\epsilon^4).
\]
Indeed the derivative of the simple eigenvalue with respect to \(\lambda\) is the \(v^2dV_\gamma\)-weighted mean of \(B\), and \(8\langle\sin^2x\cos^2x\rangle=1\).

With \(S=-9\), choose \(q(\epsilon)=\epsilon\sqrt{3S\,\ell(\epsilon;\lambda)/\epsilon^2}\) and extend the smooth positive radicand at zero. This gives \(q^2=(405/2)\epsilon^2+O(\epsilon^3)\), a positive lapse, and exact momentum and lapse constraints at every sufficiently small \(\epsilon\). The leading homogeneous velocity \(\dot\zeta_0=q/(3S)\) cancels the quadratic trace and matter potential energies. The construction establishes the initial constraints. A nonlinear evolution for this family and a local gauge-closed lattice model remain open.

## Rational coefficient replay

The replay expands the conformal Rayleigh form through third order and integrates the cosine monomials with exact rational moments. It checks the coefficient \(-15/2\), the mixed coefficient \(1\) before multiplying by \(\lambda\), and the homogeneous trace cancellation.

~~~sh
python3 ch39-mixed-ricci-clock-initial.py
~~~
