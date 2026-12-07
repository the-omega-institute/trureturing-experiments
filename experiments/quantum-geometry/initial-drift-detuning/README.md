# Initial detuning in the tuned rotating material reference

The transport speed of the exact positive-pressure reference crosses the signed scalar characteristic speed transversally on the chosen initial ray of the rotating-current family. At the tuned point the initial physical drift is \(c_s=\sqrt7/5\). Its derivative has a nonzero cold limit. The geometric characteristic has zero initial derivative in the same physical normalization. [Tuned family and cold cutoff](https://github.com/the-omega-institute/trureturing-experiments/tree/a124c10149dc351a78dab8fe208b60d9dc7ca750/experiments/quantum-geometry/cold-pressure) · [Research issue #1870](https://github.com/the-omega-institute/trureturing-experiments/issues/1870)

## Material speed from the coupled initial jet

Start from the exact pressure-supported data with constant prescribed normal-energy density and balanced current proportional to \(-(\cos z,\sin z,0)\). The correction is equivariant under \(x,y\) translations. The spatial metric is diagonal conformal to the constant curved seed, and the velocity lies in the \(x,y\) plane. At \(z=0\) the physical velocity points along \(e_x\). Tune the current amplitude to \(v=c_s\) there, as in the cold-cutoff construction. Use spatial periods \(2\pi\) and a Gaussian chart in a neighborhood of the initial slice. Such a chart may be taken on each smooth local positive-pressure development. [Pressure-supported local evolution](https://github.com/the-omega-institute/trureturing-experiments/tree/4d85ed0de57fc81dbe33f2492a5cf15106edd6db/experiments/quantum-geometry/pressure-reference)

Use \(b^i\) for the fluid coordinate drift, \(v=|b|_\gamma\) for its physical magnitude, \(L=\log n\), and \(\mathcal D=\sqrt{\det\gamma}\,n(1-v^2)^{-1/2}\) for the positive coordinate number density. The equation of state is \(p_{\rm f}=w\rho_{\rm f}\) with \(0<w<1\). The divergence \(\partial_i(\mathcal D b^i)\) vanishes on the whole marked initial slice, since the profiles depend only on \(z\) and \(b^z=0\). Number conservation gives \(\dot{\mathcal D}=0\) on that slice. Write \(K=\operatorname{tr}_\gamma K_{ij}\) and \(H_x=K(e_x,e_x)\), using \(K_{ij}=\dot\gamma_{ij}/2\) in Gaussian time. Then at the selected cell
\[
 \dot L=-K-\frac{v\dot v}{1-v^2}.
\]

For the longitudinal Euler row, the coordinate geodesic terms are
\[
 -\Gamma^x_{\mu\nu}(1,b)^\mu(1,b)^\nu
      +b^x\Gamma^0_{\mu\nu}(1,b)^\mu(1,b)^\nu .
\]
At the point in question, \(\partial_x\) of every background field vanishes. The metric is diagonal and \(\Gamma^x_{xx}=0\). The two Gaussian connection terms have orthonormal \(x\) projection \((-2+v^2)H_xv\). The derivative of the orthonormal speed itself gains \(H_xv\) from the metric. The pressure term in the same Euler row is \(-w(1-v^2)v\dot L\), because the spatial pressure derivative has no \(x\) projection there. Together,
\[
 \dot v=-(1-v^2)v(H_x+w\dot L).
\]
Solving the two linear equations in \(\dot v,\dot L\) gives the exact values
\[
 \dot L=\frac{-K+v^2 H_x}{1-wv^2},\qquad
 \dot v=\frac{(1-v^2)v(wK-H_x)}{1-wv^2}.
\]
The denominator has a strictly positive lower bound even as \(w\) tends to zero at fixed drift. These identities use the fully coupled exact initial data and the fluid equations on the positive-pressure development.

## Derivative along the scalar ray

At the selected initial ray covector \(k\parallel dx\), the physical signed scalar speed is \(c_s\), so its initial group velocity points along \(x\). The normalized geometric principal coefficients depend on the metric, æther and mediator field values. The stress of the fluid is algebraic in the first-order Euler variables, and the independent geometric derivative variables keep the geometric principal block separate. On the marked initial data, the æther is aligned with the Gaussian normal, its covariant spatial tilt and its time derivative are zero, and the mediator and its first time derivative are zero. The normalized physical scalar dispersion at this aligned field value is \(c_s\) in every direction. Variation of the spatial metric is absorbed by the instantaneous orthonormal frame. Consequently the first time derivative of this physical speed is zero at the initial cell, and the initial ray has no \(z\) derivative term because its spatial direction is along \(x\).

More explicitly, along the scalar ray let \(e_i=k_i/|k|_\gamma\), so the normalized material transport speed is \(b^ie_i\). At the tuned cell \(b^i=ve^i\). The derivative of \(b^ie_i\) is the derivative of \(|b|_\gamma\) at such an alignment, even if the ray turns. Both have the same projection of the velocity derivative and the same contribution from differentiating \(\gamma\). The derivative of the speed difference \(\Delta=v_{\rm scalar}-b^ie_i\) at the selected time is therefore \(-\dot v\). Multiplying both speeds by \(|k|_\gamma/|k|_{\rm coord}\) converts to their coordinate principal rates. At equality the derivative of that common factor cancels from the difference.

On the vacuum seed \(H_x=-K_0/2\), \(K_0>0\). Smooth dependence of the projected constraints on matter amplitude and \(w\) gives \(H_x\le-K_0/4\) and \(K>0\) for sufficiently small parameters. At \(v=c_s\), this yields
\[
 \dot v\ge\frac{9\sqrt7}{250}K_0,\qquad
 \lim_{(a,w)\to(0,0)}\dot v=\frac{9\sqrt7}{125}K_0.
\]
Here \(a\) is the prescribed matter amplitude. The limit is a limit of the initial coefficients. At each fixed small positive \(a,w\) the smooth positive-pressure evolution has a simple initial crossing of the scalar and transport speeds. Its two material acoustic speeds are distinct from the transport speed when \(w>0\). Variable-spatial-coefficient cold evolution, a common cold solution and the physical finite-frequency subsidiary constraints remain open.

## Replay

The exact fixture divides the speed derivative by \(v\), so the normalized tuned velocity square \(7/25\) gives rational arithmetic.

~~~sh
python3 -B ch39-initial-drift-detuning.py
~~~
