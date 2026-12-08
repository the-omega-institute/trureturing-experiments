# Full material spatial gauge for the marked pressure reference

The invertible identity-winding material labels give a local spatial gauge for the marked pressure model. In a regular parent canonical chart with the usual diffeomorphism constraint algebra, all spatial constraints solve algebraically for the label momenta. The remaining canonical scalar constraint has a closed bracket with a lapse correction determined by the normal label velocity. [Research issue #2000](https://github.com/the-omega-institute/trureturing-experiments/issues/2000) · [Marked partial spatial reduction](https://github.com/the-omega-institute/trureturing-experiments/pull/1999)

## Canonical spatial elimination

Work locally where \(Z\) is a smooth spatial diffeomorphism with identity winding and \(F^A{}_i=\partial_i Z^A\) is invertible. Take a regular canonical chart after the algebraic auxiliary constraints are solved. Assume its spatial and scalar constraints satisfy the standard hypersurface-deformation brackets. Our sign convention is \(\{Z,C[b]\}=F b\) and \(\{C[b],H[N]\}=H[b\cdot\nabla N]\), while \(\{H[N],H[M]\}\) is a spatial constraint. These identities are assumed before imposing the scalar row and modulo the spatial constraints alone. The exact pressure material contribution to the spatial row is \(\Pi_A F^A{}_i\). Thus

\[
 C_i=C_i^{\rm other}+(F^\top\Pi)_i,\qquad
 \Pi=-F^{-\top}C^{\rm other}.
\]

Set \(Z=x\) in the material spatial gauge. The independent canonical one-form for the other fields is unchanged by pullback, because the label term \(\int\Pi_A\delta Z^A\) vanishes on this gauge section. In the scalar constraint substitute the displayed momentum and fix the spatial labels. The result is \(H_{\rm red}\), the sum of the other fields' scalar row and the local pressure material Hamiltonian at the solved momentum. This eliminates the spatial constraints on the chart. The corresponding use of material coordinates in the dust case is described by Brown and Kuchař. Here the material energy is the pressure-fluid Legendre transform and no time gauge is imposed. [Material-coordinate spatial reduction with dust](https://doi.org/10.1103/PhysRevD.51.5600)

## The normal velocity in the scalar bracket

Let \(u^A=\{Z^A,H[1]\}\) be the normal label velocity, and let \(v=F^{-1}u\). The local material momentum enters the scalar row without derivatives, so \(\{Z,H[N]\}=N u\). In proper normal time the physical spatial fluid velocity is \(-v\). With the local spatial metric \(\gamma\), set \(s=v^\top\gamma v\) and \(m_0=C D_0^{1+w}(\det F)^{1+w}(\sqrt{\det\gamma})^{-w}\). The pressure Legendre transform gives

\[
 v^i=\frac{(1-s)^{(1-w)/2}}{(1+w)m_0}\,\gamma^{ij}(F^\top\Pi)_j.
\]

For \(0\le w<1\) the norm of the canonical momentum depends strictly monotonically on the speed, so this relation specifies a unique timelike velocity at finite momentum near the reference. After the spatial constraint, \(F^\top\Pi=-C^{\rm other}\). A normal deformation with lapse \(N\) is tangent to the spatial material gauge when accompanied by the shift \(-Nv\). [Marked pressure Legendre transform](https://github.com/the-omega-institute/trureturing-experiments/tree/0f7c77afcb67d0534c28b686edbe0f7fff1b85d6/experiments/quantum-geometry/material-enthalpy-recoil)

For the second-class system ordered as \((Z-x,C)\), the mixed constraint bracket is pointwise multiplication by \(F\). The spatial-spatial block vanishes on the spatial constraint surface. The inverse there has upper-right block \(-F^{-\top}\), lower-left block \(F^{-1}\), and zero diagonal. In the Dirac bracket of two scalar constraints, the parent scalar-scalar bracket vanishes after the spatial solve. The two off-diagonal blocks give \(-H[Nv\cdot\nabla M]\) and \(+H[Mv\cdot\nabla N]\). Consequently the remaining canonical bracket is

\[
 \bigl\{H_{\rm red}[N],H_{\rm red}[M]\bigr\}_{\rm red}
 =H_{\rm red}\bigl[v\cdot(M\nabla N-N\nabla M)\bigr].
\]

The field-dependent lapse is evaluated at the current point of the reduced phase space. In iterated brackets its coefficients are differentiated by the canonical bracket. This yields classical first-class scalar closure on the regular material spatial chart. The construction starts from the parent diffeomorphism algebra and the local pressure action. A self-adjoint representation of the remaining nonlinear scalar constraint is still open. [Constrained Hamiltonian bracket](https://doi.org/10.4153/CJM-1950-012-1)

## The marked pressure term in the parent scalar bracket

The material self-bracket itself can be checked directly. Write \(q=(1+w)/2\) and the local normal-time Lagrangian as \(L=-m_0(1-s)^q\). At fixed label velocity \(u=Fv\), vary the label gradient by \(\delta F^A{}_i=u^A\zeta_i\). Then \(F^{-1}\delta F=v\zeta^\top\), \(\delta m_0=(1+w)m_0(v\cdot\zeta)\), and \(\delta s=-2s(v\cdot\zeta)\). The Legendre identity at fixed \(\Pi\) gives \(\delta\mathcal H_{\rm mat}=-\delta L\), so

\[
 u^A\frac{\partial\mathcal H_{\rm mat}}{\partial F^A{}_i}
 =(1+w)m_0(1-s)^{q-1}v^i
 =\gamma^{ij}(F^\top\Pi)_j.
\]

In the scalar self-bracket the derivatives of the undifferentiated coefficients cancel. The derivatives of the lapse smearing remain and contract this identity with \(N\partial_i M-M\partial_i N\), giving precisely the material portion of the parent spatial row. The complete æther and mediator parent bracket after auxiliary reduction is the hypothesis used in the spatial gauge argument. [Relativistic fluid actions and ADM variables](https://arxiv.org/abs/gr-qc/9304026) · [Hypersurface-deformation brackets](https://doi.org/10.1016/0003-4916(73)90096-1)

## Replay

```sh
python3 -B ch39-material-spatial-gauge.py
```

The rational replay checks the spatial solve and the Dirac matrix, including a skew spatial-spatial block before restriction. A radiation control checks the exact normal label velocity and evaluates the lapse correction at fixed real spatial data, including the material self-bracket coefficient. The complete constraint-bracket statement uses the parent hypersurface-deformation algebra above.
