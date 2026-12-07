# The homogeneous lapse of the stable mixed Ricci clock

A stable dispersion relation on each nonzero Fourier mode leaves a separate constraint on a compact flat torus. For the two-derivative clock action below, the second variation of the homogeneous lapse constraint is the sum of the positive reduced oscillator energies and the homogeneous metric kinetic energy. The sign of the homogeneous trace coefficient determines whether that trace can balance a standing wave at quadratic order. [Nonzero-mode clock calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/1525) · [Research issue #1528](https://github.com/the-omega-institute/trureturing-experiments/issues/1528)

## Varying the homogeneous lapse

Use a flat spatial three-torus, open time, zero background matter, and the clock gauge \(T=t\). The spatial metric is \(\gamma_{ij}\), \(K_{ij}\) is its extrinsic curvature with positive expansion sign, and \(\alpha_i=\partial_i\log N\). The gravitational density is \(N\sqrt\gamma\) times
\[
  aK_{ij}K^{ij}+bK^2+c\mathcal R+f\alpha_i\alpha^i
     +\lambda\mathcal R^{ij}\partial_i\phi_h\partial_j\phi_l .
\]
Use canonical free scalar terms with positive masses and no cosmological constant. There is no lapse mass, lapse–trace mixing, or lapse–intrinsic-curvature cross term. The action is invariant under time relabeling in the clock gauge.

Write \(N=N_0(t)\nu(t,x)\) with \(\nu\) of spatial mean one. Vary \(\log N_0\) at fixed \(\nu,\gamma,N^i\) before setting the homogeneous lapse gauge. The variation of each \(K_{ij}\) and each matter normal velocity \(\Pi_A=(\dot\phi_A-N^i\partial_i\phi_A)/N\) has a factor \(-1\). The intrinsic curvature, spatial gradients and \(\alpha_i\) are fixed by this spatially constant scaling. The negative variation gives the exact constraint
\[
 \mathcal C=\int N\sqrt\gamma\left[
  aK_{ij}K^{ij}+bK^2-c\mathcal R-f\alpha_i\alpha^i
  +\tfrac12\sum_A(\Pi_A^2+|\partial\phi_A|^2+m_A^2\phi_A^2)
  -\lambda\mathcal R^{ij}\partial_i\phi_h\partial_j\phi_l\right]=0 .
\]
This is the global lapse direction that remains after solving its local elliptic part. [Global lapse in the Hamiltonian formulation](https://arxiv.org/abs/1106.2131)

## Quadratic constraint on linear modes

The first derivative of \(\mathcal C\) vanishes as a functional at the flat solution because the linear scalar curvature is a spatial divergence. The mixed Ricci term starts at third order. For any twice differentiable family of exact solutions through this background, the quadratic coefficient of \(\mathcal C\) is therefore determined by its first-order data alone.

Let \(D=a+b\) and \(S=a+3b\). Use a spatial gauge with scalar trace \(\zeta\) and transverse-traceless metric \(h^{\mathrm{TT}}\) on nonzero modes. Write \(n_\perp\) for the mean-zero lapse perturbation and \(q=\Delta\beta\) for the longitudinal shift. At nonzero modes the linear constraints give
\[
 q=(S/D)\dot\zeta_\perp,\qquad n_\perp=-2c\zeta_\perp/f .
\]
The momentum constraint sets the transverse shift to zero in this gauge at nonzero wave number when \(a>0\). The scalar curvature and lapse-gradient terms in the quadratic constraint, before imposing these equations, are
\(-2c|\partial\zeta|^2-4c\,\partial n\cdot\partial\zeta-f|\partial n|^2\).
The shear and trace kinetic terms are the same quadratic forms as in the action. Their reduction gives \(2aS/D\) times the squared trace velocity. If \(V\) is the volume of the torus, \(\zeta_0\) its homogeneous trace coordinate and \(h_0^{\mathrm{TF}}\) the homogeneous trace-free metric, the coefficient is
\[
 \begin{aligned}
 \mathcal C_2={}&V\bigl[3S\dot\zeta_0^2+(a/4)|\dot h_0^{\mathrm{TF}}|^2\bigr] +E_+,\\
 E_+={}&\int\left[
 \frac{2aS}{D}\dot\zeta_\perp^2+
 \left(\frac{4c^2}{f}-2c\right)|\partial\zeta_\perp|^2+
 \frac a4|\dot h_\perp^{\mathrm{TT}}|^2+\frac c4|\partial h_\perp^{\mathrm{TT}}|^2+
 \tfrac12\sum_A(\dot\phi_A^2+|\partial\phi_A|^2+m_A^2\phi_A^2)
 \right].
 \end{aligned}
\]
The homogeneous trace normalization is \(\delta\gamma_{ij}=2\zeta_0\delta_{ij}+h_{0,ij}^{\mathrm{TF}}\). Static flat moduli have no quadratic charge.

Assume \(a,c>0,\ 0<f<2c,\ D\ne0,\ S/D>0\). These conditions give positive kinetic and gradient coefficients for the propagating modes. If \(S>0\), the equation \(\mathcal C_2=0\) forces all the oscillator energies and both homogeneous velocities to vanish. If \(S<0\), a homogeneous trace velocity can balance the positive energy. Set the homogeneous shear velocity to zero, and choose \(\dot\zeta_0^2=E_+/(-3SV)\). The linear oscillator energy is constant in time, and the linear homogeneous trace equation makes its velocity constant. A real standing wave also has zero quadratic total spatial momentum. Passing these quadratic tests leaves nonlinear integrability open. [Related compact-lapse calculation for transverse-traceless waves](https://github.com/the-omega-institute/trureturing-experiments/pull/1479)

## Exact replay

The rational calculations first check the scalar constraint reduction and all the energy signs for \(a=c=f=1,\ b=0\). For \(a=c=f=3,\ b=-4\) one has \(S=-9,\ D=-1\), a scalar kinetic coefficient \(54\), and a positive spatial coefficient \(6\). With normalized spatial volume, unit homogeneous trace velocity and a scalar standing mode initially \(\zeta_\perp=0,\ \dot\zeta_\perp=\cos x\), the charges are \(-27\) and \(27\). The standing-mode norm uses the exact torus average of \(\cos^2x\), namely \(1/2\).

~~~sh
python3 ch39-mixed-ricci-clock-homogeneous.py
~~~
