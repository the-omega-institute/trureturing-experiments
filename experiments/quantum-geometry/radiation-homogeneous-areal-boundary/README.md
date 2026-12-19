# Exact homogeneous material-area trajectories and the positive-trace boundary

The spatially constant sector of the exact expanding material-area Hamiltonian has a closed classical solution. Depending on the initial momentum, it approaches either a radiation singularity, a Kasner-type singularity at zero transverse area, or a curvature singularity at positive transverse area. The last case exhibits finite backward escape in the global logarithmic canonical chart. Its singularity occurs at finite proper time as well as finite area reading.

## Nonlinear canonical dynamics

Let \(a(t)>0\) be the prescribed smooth expanding reference scale and \(\mathcal H=a'/a>0\). The transverse area is \(a^2\). Fix the positive isentropic matter coefficient \(m_*=C_{\rm mat}D_0^{4/3}\), where \(D_0\) is the conserved material reading. Write \(R=-W>0\), \(C=3M^2m_*>0\), and use the homogeneous shape \(u\). The canonical one-form per coordinate length is \(-R\,du\). The exact reduced energy per coordinate length is

\[
 H_t=\mathcal H(t)\left(R+C a^2 e^u/R\right).
\]

The spatial derivatives vanish, so \(j=0\) and the constitutive energy has its rest value. The reduction is valid on the timelike expanding chart. [Exact reciprocal areal model](https://github.com/the-omega-institute/trureturing-experiments/blob/6a9350b4a37145fc26ba1f180a3faa0146b39dca/experiments/quantum-geometry/radiation-areal-reciprocal-quantization/README.md)

The Hamilton equations for \((u,W)\), with \(W=-R\), give

\[
 R'=C a'a\, e^u/R,\qquad
 u'=-a'/a+R'/R.
\]

Thus \(Y=u-\log R+\log a\) has derivative zero. Equivalently, \(\lambda=a e^u/R>0\) is conserved. Here fixed units for the positive arguments of the logarithms are understood. For any initial data \(a_0>0,R_0>0,u_0\), the solution is

\[
 R(a)=R_0+C\lambda(a-a_0)=D+C\lambda a,\qquad
 u(a)=\log(\lambda R(a)/a),\qquad
 D=R_0-C\lambda a_0 .
\]

It is defined precisely where \(a>0\) and \(R(a)>0\). These formulas follow by integrating \(dR/da=C\lambda\) and by the conserved relation. Conversely differentiation verifies the original nonlinear equations.

The canonical transform also identifies the source of the simple flow. The one-form satisfies

\[
 -R\,du-H_t\,dt=-R\,dY-dR-C e^Y\,da .
\]

After discarding the exact differential \(-dR\), the canonical pair is \(Y,-R\) and its scale-factor-time Hamiltonian is \(C e^Y\). The negative sign of the conjugate momentum is the expanding branch condition. If the spatial circle has coordinate length \(L_x\), both sides of the canonical one-form are multiplied by \(L_x\), and the global conjugate momentum is \(-L_x R\).

For \(D<0\), set \(a_c=-D/(C\lambda)>0\). As \(a\downarrow a_c\), \(R\) tends to zero, \(u\) tends to minus infinity and \(q=\log(R/R_*)\) tends to minus infinity. The logarithmic conjugate momentum \(P=Ru\) tends to zero. The exact reduced energy per coordinate length is \(\mathcal H(R+C\lambda a)\), which stays finite if the prescribed expanding reference is smooth at \(a_c\). The positive-\(R\) branch cannot continue through that reading with \(R>0\). A compact interval of reference time can therefore have incomplete classical trajectories even though the reciprocal quantization defined in the logarithmic coefficient chart has unitary time evolution on that interval.

## Proper time and the geometry at the three boundaries

The spatial metric in this homogeneous gauge is

\[
 \gamma=\operatorname{diag}(a^2 e^{3u},a^2,a^2).
\]

The coordinate volume density is \(V=a^3 e^{3u/2}=(\lambda a R)^{3/2}\). The gauge-preserving lapse is \(N=3M^2\mathcal H V/R\), because the coefficient of the scalar constraint trace is \(2R/(3M^2 V)\) and the prescribed log area has derivative \(2\mathcal H\). The material shift vanishes in the homogeneous rest sector. [Smooth material area reduction](https://github.com/the-omega-institute/trureturing-experiments/blob/f75c317fe7d7f61fc1fd7703e87fbfbcee43136e/experiments/quantum-geometry/radiation-material-areal-gauge/README.md)

The physical proper time \(\tau\) and the longitudinal scale factor \(b_x\) therefore satisfy

\[
  \frac{d\tau}{da}=\frac{3M^2 V}{aR}
                   =3M^2\lambda^{3/2}\sqrt{aR},\qquad
  b_x=a e^{3u/2}=\lambda^{3/2}R^{3/2}a^{-1/2}.
\]

The rest energy density is

\[
                     \rho=m_*V^{-4/3}
                          =\frac{m_*}{\lambda^2 a^2 R^2}.
\]

Here the homogeneous physical flow follows the perfect radiation fluid stress tensor with pressure \(\rho/3\), in the same Einstein equations as the canonical reduction. These expressions give three different limits.

* If \(D<0\), then \(R=C\lambda(a-a_c)\) and \(d\tau/da\) is proportional to \((a-a_c)^{1/2}\) at leading order. Consequently \(a-a_c\) is proportional to \((\tau-\tau_c)^{2/3}\), \(b_x\) is proportional to \(\tau-\tau_c\), and the transverse scale tends to the positive limit \(a_c\). The radiation density diverges as \((\tau-\tau_c)^{-4/3}\).
* If \(D=0\), then \(R=C\lambda a\), \(u\) is constant, \(V\) is proportional to \(a^3\), and \(\tau-\tau_c\) is proportional to \(a^2\). All spatial scale factors are proportional to \((\tau-\tau_c)^{1/2}\), and \(\rho\) is proportional to \((\tau-\tau_c)^{-2}\).
* If \(D>0\), then \(R\) tends to the positive constant \(D\) as \(a\downarrow0\). Now \(\tau-\tau_c\) is proportional to \(a^{3/2}\), \(b_x\) is proportional to \((\tau-\tau_c)^{-1/3}\), and the two transverse scales are proportional to \((\tau-\tau_c)^{2/3}\). These are the leading Kasner powers \((-1/3,2/3,2/3)\). The density diverges as \((\tau-\tau_c)^{-4/3}\).

The proper-time distance is finite in every case, by direct integration near the indicated endpoint.

For the radiation stress tensor, its trace vanishes and in an orthonormal frame the Einstein equations give \(R_{\mu\nu}R^{\mu\nu}=(4/3)\kappa^2\rho^2\), with the positive Einstein coupling \(\kappa\). Thus the Ricci tensor contraction diverges even when the leading scale-factor powers are \((1,0,0)\) at the positive-area endpoint. In particular a regular \(C^2\) Lorentzian metric cannot extend the homogeneous solution through the endpoint along its comoving worldline with continuous curvature there. This identifies a curvature singularity of the reduced classical radiation branch.

The finite logarithmic-chart reciprocal quantum Hamiltonian is defined on its entire Hilbert space with unitary evolution over compact expanding reference intervals. The comparison establishes classical wave-packet propagation only along compact classical trajectories. Determining the quantum limit at the classical singular endpoint, and relating its continuation to geometric observables, requires further analysis. [Physical-time semiclassical propagation](https://github.com/the-omega-institute/trureturing-experiments/blob/aa088ff500e113a484c45becba910350a73991bd/experiments/quantum-geometry/radiation-areal-semiclassical-propagation/README.md)

## Replay

The companion checks pinned sources, the conserved coordinate and affine solution, and the three endpoint scalings by finite evaluations approaching the boundary.

~~~sh
python3 -B ch39-radiation-homogeneous-areal-boundary.py
~~~
