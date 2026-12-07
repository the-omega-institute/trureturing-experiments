# A dynamical clock for the mixed spatial Ricci vertex

A scalar clock supplies a generally covariant continuum action for the mixed spatial Ricci vertex. The clock gradient still selects a slicing on the flat solution. A positive quadratic lapse coefficient leads to a long-wave scalar instability in the regular model below when the scalar kinetic term and the leading tensor terms are positive. When the quadratic lapse coefficient vanishes, a spatial lapse-gradient term permits a stable quadratic regime. [Fixed-mass vertex #1522](https://github.com/the-omega-institute/trureturing-experiments/pull/1522) · [Research issue #1524](https://github.com/the-omega-institute/trureturing-experiments/issues/1524)

## Covariant coupling and cubic normalization

Use signature \((-+++)\) and a scalar \(T\) with timelike gradient. Let \(X=-g^{\mu\nu}\partial_\mu T\partial_\nu T\), \(u_\mu=-\partial_\mu T/\sqrt X\), and \(h_{\mu\nu}=g_{\mu\nu}+u_\mu u_\nu\). The projected derivative \(D\) and intrinsic Ricci tensor \(\mathcal R_{\mu\nu}\) belong to the hypersurfaces \(T=\text{constant}\). With indices raised by the spatial metric, add
\[
  S_{\mathrm{mix}}=\lambda\int \sqrt{-g}\,\mathcal R^{\mu\nu}D_\mu\phi_h\,D_\nu\phi_l\,d^4x.
\]
This is invariant under local diffeomorphisms with all three scalar fields transformed. For compactly supported variations, let \(E_g^{\mu\nu}=2(\sqrt{-g})^{-1}\delta S/\delta g_{\mu\nu}\) and \(E_\Phi=(\sqrt{-g})^{-1}\delta S/\delta\Phi\) for each scalar. The Lie derivatives of \(g,\Phi\) and integration by parts give
\[
  \nabla_\mu E_g^\mu{}_\nu=E_T\nabla_\nu T+E_h\nabla_\nu\phi_h+E_l\nabla_\nu\phi_l .
\]
The quadratic clock sector can be built from the intrinsic and extrinsic curvature, \(X^{-1/2}\), and its projected derivative. A shift-symmetric clock term \(P(X)\) gives zero stress and vanishing clock variation at \(g=\eta,\ T=t\) when \(P(1)=P'(1)=0\). The other clock corrections below are at least quadratic around that solution. The massive scalar backgrounds are zero. [Covariant clock slicing and the ADM operator basis](https://arxiv.org/abs/1304.4840)

On this background, the linear intrinsic Ricci tensor is \(-\Delta h_{ij}^{\rm TT}/2\) on a transverse-traceless (TT) metric perturbation. For signed scalar wavevectors \(p+q=k\), its polarization \(\epsilon\) has \(\epsilon k=0\), so
\[
  -\epsilon^{ij}p_i q_j=\epsilon^{ij}p_i p_j
  =\tfrac14\epsilon^{ij}(p_i-q_i)(p_j-q_j).
\]
This is the continuum point-split contraction. In the fixed-mass fixture with \(m_h=3,\ m_l=2\), transverse momentum \(4\) and graviton momentum \(1/2\), the energies \(5,\ 9/2,\ 1/2\) obey the continuum shells at unit tensor speed. The unit-plus coefficient with \(\lambda\) stripped off is \(\sqrt2\). The spacetime Ricci coefficient is zero on that relativistic graviton shell. This comparison of on-shell vertices uses the tensor sector with unit speed and zero Ricci-square coefficient in the action below. [Exact lattice refinement](https://github.com/the-omega-institute/trureturing-experiments/pull/1522)

## Quadratic clock constraints

Use the clock as the time coordinate. Let \(N=1+n\) be the lapse, \(\gamma_{ij}\) the spatial metric, and \(K_{ij}\) its extrinsic curvature with positive expansion sign. Consider the action density \(N\sqrt\gamma\) times
\[
 a K_{ij}K^{ij}+bK^2+c\mathcal R+d n^2+e n\mathcal R
 +f D_i nD^i n+g\mathcal R^2+h\mathcal R_{ij}\mathcal R^{ij}+\mu nK .
\]
Coefficient \(d=2P''(1)\) for the \(P(X)\) normalization above, since \(X=N^{-2}\) in this coordinate. Treat the displayed couplings as constant in time. The mix with the two massive scalars contributes first at cubic order, so the free matter modes are separate in this quadratic calculation.

In the scalar part use \(\gamma_{ij}=e^{2\zeta}\delta_{ij}\) and longitudinal shift \(N_i=\partial_i\beta\). Work at fixed squared wave number \(t=|k|^2>0\), put \(v=\dot\zeta\) and \(q=\Delta\beta\), and integrate by parts in space. The linear extrinsic curvature is \(v\delta_{ij}-\partial_i\partial_j\beta\), so its shear and trace squares are \(3v^2-2vq+q^2\) and \((3v-q)^2\). The integrated second variation of \(\sqrt\gamma\mathcal R\) contributes \(2t\zeta^2\) in the quadratic Lagrangian. Its first variation is \(-4\Delta\zeta\). The linear Ricci tensor is \(-\partial_i\partial_j\zeta-\delta_{ij}\Delta\zeta\), with squared norm \(6t^2\zeta^2\). These give the coefficients
\[
 D=a+b,\quad S=a+3b,\quad L=d+ft,\quad C=c+e,\quad Q_0=2ct+(16g+6h)t^2 .
\]
The mode Lagrangian is
\[
 Dq^2-2Svq+3Sv^2+L n^2+4Ct\,n\zeta+\mu n(3v-q)+Q_0\zeta^2 .
\]
Use the two constraints together. Their coefficient matrix and determinant are
\[
  M=\begin{pmatrix}D&-\mu/2\\-\mu/2&L\end{pmatrix},
  \qquad H=DL-\mu^2/4 .
\]
If \(H\ne0\), substitute \((q,n)=-M^{-1}(-Sv,3\mu v/2+2Ct\zeta)\). The reduced coefficients are
\[
 A=\frac{2a(SL-3\mu^2/4)}{H},\qquad
 Q=Q_0-\frac{4C^2D t^2}{H}.
\]
The remaining \(-4a\mu Ct\,v\zeta/H\) is a time boundary term for these fixed coefficients. Thus \(\omega_s^2=-Q/A\) when \(A\ne0\). The TT Lagrangian has kinetic \(a/4\) and potential \((-ct+ht^2)/4\), hence \(\omega_T^2=(ct-ht^2)/a\). The scalar mode has positive quadratic kinetic energy when \(A>0\).

## Long-wave test and singular cases

Assume \(a,c>0\), so the tensor propagates stably at sufficiently small \(t>0\). In the following cases, scalar stability means nonnegative \(\omega_s^2\) with \(A>0\).

- For \(H(0)\ne0\), \(Q=2ct+O(t^2)>0\) at sufficiently small \(t>0\). Whenever the scalar has positive kinetic energy there, \(\omega_s^2<0\). This includes \(D=0\) with \(\mu\ne0\), where treating the shift and lapse successively by dividing by \(D\) would miss the regular reduction.
- For \(H(0)=0\) and \(Df\ne0\), the constraints are invertible at each \(t>0\). If \(\mu\ne0\), then \(A=2aS/D-a^2\mu^2/(D^2ft)\). Positive kinetic energy in the infrared requires \(f<0\), and \(Q=(2c-4C^2/f)t+(16g+6h)t^2>0\) there. The instability persists even with the singular kinetic coefficient.
- For \(H(0)=0,\ Df\ne0,\ \mu=0\), necessarily \(d=0\). Here \(A=2aS/D\) and \(Q=(2c-4C^2/f)t+(16g+6h)t^2\). With \(A>0\), a negative coefficient of \(t\) gives a stable positive frequency square. When it vanishes the quadratic stability condition is \(16g+6h\le0\). For \(a=c=f=1\) and all other coefficients zero, \(\omega_s^2=\omega_T^2=t\). A second example with \(f=2,\ g=-1\) gives \(\omega_s^2=8t^2\) and \(\omega_T^2=t\).
- At nonzero \(t\) where \(H=0\) the matrix reduction is undefined. It is also undefined when \(H\) vanishes identically. The constrained analysis above covers only modes with \(H\ne0\), and the frequency formula requires \(A\ne0\).

The regular instability extends the same sign test used in ghost condensation to the displayed coefficients and the mixed Ricci vertex. The stable lapse-gradient case reduces to the familiar healthy scalar in nonprojectable Hořava gravity for the corresponding two-derivative coefficients. Quadratic stability leaves the nonlinear initial-value problem, a local gauge-closed lattice action, and the interacting continuum quantum theory open. [Ghost condensation, §7](https://arxiv.org/abs/hep-th/0312099) · [Blas, Pujolàs and Sibiryakov, two-derivative stability](https://arxiv.org/abs/0909.3525)

## Exact replay

The rational replay checks both constraints, the reduced action, and tensor and scalar signs at three nonzero wave numbers in five clock sectors. It also checks both continuum energy shells and the unit-plus coefficient of the mixed vertex.

~~~sh
python3 ch39-mixed-ricci-clock.py
~~~
