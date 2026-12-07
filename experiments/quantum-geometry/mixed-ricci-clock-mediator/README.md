# Finite-speed massive mediation of the mixed TT vertex

A canonical massive mode can mediate the mixed TT vertex with a finite propagation speed. In the two-field model with purely spatial derivative mixing, an exactly luminal infrared tensor and a nonzero mixed exchange imply a front wider than that unit cone. [Quartic clock support](https://github.com/the-omega-institute/trureturing-experiments/pull/1555) · [Research issue #1556](https://github.com/the-omega-institute/trureturing-experiments/issues/1556)

## Two-field channel

Use one canonical transverse-traceless (TT) polarization \(h\) and one canonical massive polarization \(X\) with mass \(M>0\). In the preferred time coordinate the kinetic matrix is the identity. Write the squared bare speeds as \(a,b\) and the spatial derivative mixing as \(\mu\). For spatial momentum of magnitude \(k\), the squared-frequency matrix is
\[
 W(k)=\begin{pmatrix}a k^2&\mu k^2\\\mu k^2&M^2+b k^2\end{pmatrix},
 \qquad C=\begin{pmatrix}a&\mu\\\mu&b\end{pmatrix}.
\]
Assume \(C\) is positive definite. The two free poles are
\[
 \omega_\pm^2=
 \tfrac12\left[M^2+(a+b)k^2
 \pm\sqrt{(M^2+(b-a)k^2)^2+4\mu^2k^4}\right].
\]
At small momentum the light pole is \(a k^2-\mu^2k^4/M^2+O(k^6)\), so its infrared speed is \(\sqrt a\).

The two principal front speeds are the square roots of the eigenvalues of \(C\). One can diagonalize \(C\) in the spatial part of the equations and use the wave propagator at each speed, with the constant mass matrix acting as a spatially local source. This gives the cone with the greater speed. It is sharp even for the \(h\) displacement kernel when \(\mu\ne0\). Along \(k=iR\), the leading matrix is \(-R^2 C+\operatorname{diag}(0,M^2)\). For sufficiently large \(R\), the matrix cosine has a fastest \(\cosh\) term with a positive \(h,h\) coefficient, since the fastest eigenvector of \(C\) has nonzero \(h\) projection. Its exponential rate attains the maximal principal speed in the compact-support growth bound.

Requiring the largest front speed to be at most one is equivalent to \(I-C\) positive semidefinite. For \(a=1\), its determinant is \(-\mu^2\), so a unit cone requires zero mixing. Values \(a,b<1\) allow nonzero mixing provided \(\mu^2\le(1-a)(1-b)\) and the gradient matrix remains positive.

## Mediator exchange and static curvature square

Couple \(X\) to a mixed matter contraction \(J\) by \(\beta XJ\). The spatial bilinear mixing is \(-\mu k^2Xh\) in the Lagrangian. Eliminating \(X\) at small frequencies and momenta adds
\[
 \frac{(\beta J-\mu k^2 h)^2}{2(M^2+b k^2-\omega^2)}
\]
to the quadratic or prescribed-source form. On the light pole the \(X/h\) ratio is exactly \(-\mu k^2/(M^2+b k^2-\omega_-^2)\). Since the linear TT spatial curvature is \(k^2h/2\), the leading effective mixed curvature coupling is \(-2\beta\mu/M^2\).

For the static quartic correction, the same elimination gives \(+2\mu^2/M^2\) multiplying the squared linear curvature in the Lagrangian. This contributes a negative quartic shift to the small-\(k\) light frequency square. The full two-field model with positive \(C\) has stable poles and finite fronts. The finite-speed construction here supplies one tensor channel. A nonlinear covariant clock model with additional polarizations and an interacting quantum theory remain open.

## Rational replay

Take \(a=b=1/2,\ \mu=1/8,\ M^2=3/4,\ \beta=2\). The squared front speeds are \(3/8\) and \(5/8\), and the squared poles at \(k=2\) are \(7/4\) and \(3\). The effective mixed coupling is \(-2/3\), and the static Lagrangian curvature-square coefficient is \(1/24\). The replay also checks a positive gradient matrix whose infrared tensor is luminal and whose nonzero mixing makes the fastest front wider.

~~~sh
python3 ch39-mixed-ricci-clock-mediator.py
~~~
