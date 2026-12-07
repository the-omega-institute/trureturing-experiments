# Spatial support of the curvature-square clock

The free quartic clock pole has no finite spatial propagation cone when its dispersion is stipulated at all wave numbers. The intrinsic curvature commutator has the same support obstruction. A stable finite-stencil replay has a sharp front at each mesh, with front speed diverging under refinement. [Curvature-square clock](https://github.com/the-omega-institute/trureturing-experiments/pull/1539) · [Research issue #1554](https://github.com/the-omega-institute/trureturing-experiments/issues/1554)

## Clock response and curvature commutator

Use the preferred time \(t\) and free trace equation
\[
 \partial_t^2\zeta=\Delta\zeta-\gamma\Delta^2\zeta,\qquad \gamma>0 .
\]
For the point-displacement and point-velocity kernels the spatial Fourier multipliers are
\[
  C_t(k)=\cos(t\omega(k)), \qquad
  G_t(k)=\frac{\sin(t\omega(k))}{\omega(k)},\qquad
  \omega(k)^2=|k|^2+\gamma |k|^4 .
\]
The latter is the retarded response for \(t>0\). The local intrinsic scalar curvature is \(\mathcal R_{\rm lin}=-4\Delta\zeta\) in the scalar gauge. It is invariant under the linearized spatial gauge transformation on the flat clock slice. With kinetic term \(A\dot\zeta^2\), the free equal-time canonical commutator uses momentum \(2A\dot\zeta\). At positive time the curvature–curvature commutator therefore has multiplier \(-i(16|k|^4/(2A))G_t(k)\).

Restrict the complex wave vector to one axis with coordinate \(z\). The power series for \(C_t\) and \(G_t\) make both entire in \(z\) when written in terms of \(p(z)=z^2+\gamma z^4\). On \(z=R(1+i)\), the real part of \(p\) is \(-4\gamma R^4\). If \(w^2=p(z)\), then
\[
  |\operatorname{Im}w|^2=\frac{|p|-\operatorname{Re}p}{2}\ge 4\gamma R^4.
\]
The magnitudes of \(\cos(tw)\) and \(\sin(tw)\) are at least \(\sinh(t|\operatorname{Im}w|)\). Dividing the latter by \(w\) changes the growth by a polynomial factor, and the extra multiplier for either curvature readout is polynomial as well. Thus at every \(t>0\) each of these entire multipliers grows on this ray at least as fast as \(e^{2t\sqrt\gamma R^2}\) up to polynomial factors and constants.

A compactly supported spatial distribution has a Fourier–Laplace transform bounded by a polynomial times \(e^{L|\operatorname{Im}z|}\) for some finite \(L\). This necessary condition follows by testing the distribution against the complex exponential times a fixed cutoff around its support. The displayed multipliers violate it. In particular the free intrinsic curvature commutator has unbounded spatial support on each positive-time slice. A full interacting or operational signaling result would require additional dynamics and observables. [Paley–Wiener–Schwartz growth bound](https://www.iitg.ac.in/rksri/MA746%20Fourier%20Analysis%20Lecture%20notes%202025.pdf)

## Centered lattice replay

In one dimension use spatial spacing \(a\), time step \(\tau\), nearest-neighbor Laplacian \(\Delta_a\), and the centered recurrence
\[
 u^{n+1}=2u^n-u^{n-1}+\tau^2(\Delta_a-\gamma\Delta_a^2)u^n.
\]
The largest positive spatial frequency square is \(4/a^2+16\gamma/a^4\), attained at the highest lattice wave number. The strict stability bound is therefore
\[
 \tau^2(1/a^2+4\gamma/a^4)<1.
\]
The spatial stencil spans two cells in each direction. For centered zero-velocity data \(u^0=\delta_0\) and \(u^1=u^0+\tfrac12\tau^2(\Delta_a-\gamma\Delta_a^2)u^0\), the first extreme coefficient is \(-\tau^2\gamma/(2a^4)\). The only term reaching a new extreme at a later step comes from the previous extreme via the next-nearest coefficient. At \(n\ge1\),
\[
 u^n_{\pm 2n}=\tfrac12(-\tau^2\gamma/a^4)^n\ne0.
\]
The lattice curvature readout extends this support by one cell. The sharp propagation-front speed \(2a/\tau\) is greater than \(2\sqrt{a^2+4\gamma}/a\) under the strict bound, so it diverges as \(a\) tends to zero with \(\gamma>0\) fixed. This calculation concerns support. The weight at the extreme front can be small.

For the discrete retarded kernel use \(S^0=0,\ S^1=\tau\delta_0\). Its extreme coefficient at distance \(2(n-1)\) cells is \(\tau(-\tau^2\gamma/a^4)^{n-1}\). With the normalized local initial canonical bracket, the discrete free commutator follows the same recurrence. Applying \(-4\Delta_a\) at each end multiplies the extreme coefficient by \(16/a^4\) and extends the support to \(2n\) cells at tick \(n\).

The rational replay uses \(\gamma=1\) and \(\tau=a^2/4\) at four spacings. It checks strict stability, both extreme amplitudes through seven ticks for displacement and retarded data, and the curvature fronts.

~~~sh
python3 ch39-mixed-ricci-clock-support.py
~~~
