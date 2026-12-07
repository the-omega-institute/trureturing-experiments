# Spatial Ricci resonance under refinement at fixed masses

The mixed spatial Ricci vertex can retain a nonzero transverse-traceless (TT) coefficient on exact resonances as both physical masses stay fixed and the grid spacings tend to zero. The corresponding spacetime Ricci vertex remains zero. The surviving coefficient refers to a preferred time slicing. [Spatial Ricci coupling](https://github.com/the-omega-institute/trureturing-experiments/pull/1520) · [Research issue #1521](https://github.com/the-omega-institute/trureturing-experiments/issues/1521)

## Exact small resonance

Use continuous Fourier symbols on the infinite spatial lattice. Write \(\tau\) for the time step, \(a_i=c_i\tau\) for the spatial spacings, \(s=\tau^2/4\), and assume \(\sum_i c_i^{-2}<1\). For a mode of mass \(m\) and physical spatial momentum \(\ell\), its positive time-step phase is
\[
  2\arcsin\sqrt{s\left(m^2+\sum_i \frac{4}{a_i^2}\sin^2(a_i\ell_i/2)\right)}.
\]
For sufficiently small \(\tau\) the strict CFL condition \(s m_h^2+\sum_i c_i^{-2}<1\) holds.

Fix masses \(m_h>m_l>0\) and a transverse staggered symbol \(P>0\). Choose spatial momenta
\[
   p_h=(0,P_\tau,0),\qquad p_l=(-K_\tau,P_\tau,0),\qquad k=(K_\tau,0,0),
   \qquad P_\tau=\frac{2}{a_y}\arcsin(a_yP/2).
\]
With this choice \(p_h=p_l+k\). Let \(A=m_l^2+P^2\), \(H^2=m_h^2+P^2\), \(\Delta=m_h^2-m_l^2\), \(d=\Delta/(2H)\), and set
\[
   U = \frac{4}{a_x^2}\sin^2(a_x K_\tau/2), \qquad U_*=d^2.
\]
The heavy, light and graviton half-angle sines are \(\sqrt{s}H,\ \sqrt{s(A+U)},\ \sqrt{sU}\), respectively. Taking the sine of the heavy minus graviton half angle and squaring the desired equality with \(\sqrt{s(A+U)}\) yields
\[
   d-sHU=\sqrt{U(1-sH^2)(1-sU)}.
\]
Squaring this equality reduces to
\[
   F_s(U) = U_* - U + s U(U+A)=0 .
\]

For sufficiently small positive \(s\), \(F_s(U_*)>0>F_s(2U_*)\), and \(F_s\) is strictly decreasing throughout this bracket. At its unique root there, \(d-sHU>0\), \(U<H^2\), \(s\max(H^2,A+U)<1\), and \(a_x^2U<4\). The first inequality restores the positive square root. The second gives a positive heavy minus graviton half angle in \((0,\pi/2)\), so the sine and its square determine that angle uniquely. Thus \(K_\tau=(2/a_x)\arcsin(a_x\sqrt U/2)\) gives exact heavy = light + graviton phase conservation. The root satisfies \(0<U-U_*=sU(U+A)\le 2sU_*(2U_*+A)\). In particular
\[
  P_\tau=P+O(\tau^2), \qquad
  K_\tau=\frac{m_h^2-m_l^2}{2\sqrt{m_h^2+P^2}}+O(\tau^2).
\]

## Curvature coefficient and preferred slicing

In the scalar Fourier product use the heavy momentum \(p_h\) and the conjugate light momentum \(-p_l\). The \(yy\) component of the symmetric point-split tensor then gives \(\sin^2(a_y P_\tau)/a_y^2=P^2(1-a_y^2P^2/4)\), and the \(zz\) and \(yz\) components vanish. Spatial Ricci on this TT mode multiplies the metric by \(U/2\). In the normalization of the earlier experiment the unit plus coefficient, before the overall coupling and oscillator normalization, is
\[
   C_\tau=\frac{U}{2\sqrt 2}P^2(1-a_y^2 P^2/4)
   =\frac{(m_h^2-m_l^2)^2P^2}{8\sqrt 2\,(m_h^2+P^2)}+O(\tau^2).
\]
The massless shell makes the time second-difference symbol exactly \(-U\), equal to the spatial Laplacian symbol. The spacetime linearized Ricci coupling is therefore zero at every mesh along the branch.

The time slicing specifies the spatial TT screen and its transverse scalar momentum. For the same limiting four-momenta, using the heavy rest frame to define the slice makes both scalar spatial momenta collinear with the output and gives zero screen contraction. In a Lorentz-covariant continuum tensor built from the two independent momenta and the Minkowski metric, conservation forces the coefficient of \(p_h\otimes p_h\) to vanish because \(p_h\cdot k\ne 0\). The other terms are trace or contain \(k\) and vanish under a TT contraction. [Unequal-mass three-point selection rule, Appendix B.2](https://doi.org/10.1007/JHEP02(2021)217)

The result concerns exact symbol resonances and the continuum limit of a specified vertex coefficient. An interacting continuum model and nonlinear gauge closure remain open.

## Exact rational replay

The replay uses masses \(m_h=3,\ m_l=2\), \(P=4\), and spacings \((4\tau,3\tau,3\tau)\). It verifies CFL, the root bracket, the unsquaring conditions, and the coefficient error bound for five mesh sizes. The limiting graviton momentum is \(1/2\), and the limiting unit plus coefficient is \(\sqrt{2}\). Floats are used only to display the rational enclosures and bounds.

~~~sh
python3 ch39-mixed-ricci-refinement.py
~~~
