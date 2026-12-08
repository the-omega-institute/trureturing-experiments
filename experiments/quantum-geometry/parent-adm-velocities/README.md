# The regular parent ADM chart for the marked pressure model

The lapse gradient in the Einstein–æther and polar mediator action shifts two sets of normal velocities. The Legendre transform restores a Hamiltonian linear in the lapse, with an explicit spatial divergence in the scalar density. The same chart allows the mixed pressure and other-field terms of the normal bracket to be evaluated before imposing the constraints. [Research issue #2025](https://github.com/the-omega-institute/trureturing-experiments/issues/2025) · [Material spatial reduction](https://github.com/the-omega-institute/trureturing-experiments/pull/2003)

## Solving the algebraic constraints

Use signature \((-+++)\) on spatial torus slices. Let \(n\) be the future unit normal, \(n^\flat=-Ndt\), \(\gamma\) the spatial metric and \(K=\mathcal L_n\gamma/2\) its extrinsic curvature. Write \(L_i=D_i\log N\). For the æther covector and each polar mediator covector choose independent spatial covectors \(a,b\) and put
\[
u^\flat=\Gamma n^\flat+a,\qquad
X=c\,n^\flat+b,\qquad
\Gamma=\sqrt{1+\gamma^{ij}a_i a_j},\qquad
c=\frac{\gamma^{ij}a_i b_j}{\Gamma}.
\]
These formulas impose \(u^\mu u_\mu=-1\) and \(u^\mu X_\mu=0\) on the future branch. They parameterize the regular algebraic constraint manifold before gauge fixing. The æther uses the four usual first-derivative terms with \(c_{13}=0\). For the mediator use the modified action with \(F=dX\), electric part \(P_\mu{}^\nu u^\rho F_{\rho\nu}\), projected two-form \(P_\mu{}^\rho P_\nu{}^\sigma F_{\rho\sigma}\), and divergence \(P^{\mu\nu}\nabla_\mu X_\nu\), where \(P_\mu{}^\nu=\delta_\mu{}^\nu+u_\mu u^\nu\). The kinetic term is one half the squared electric part. The curl, divergence and mass terms have their original negative signs in the action. The additional acceleration coupling is proportional to \(X^\mu u^\rho\nabla_\rho u_\mu\). [Einstein–æther Legendre analysis](https://arxiv.org/abs/1207.6530) · [Modified exterior and divergence model](https://github.com/the-omega-institute/trureturing-experiments/pull/1702)

## Eliminating the lapse gradient from the velocity inversion

For a scalar \(\xi\) and a spatial covector \(\alpha\), the spatial part of \(\nabla_n(\xi n^\flat+\alpha)\) is
\((\mathcal L_n\alpha)_\Sigma-K\cdot\alpha+\xi L\).
Its coefficient along \(n^\flat\) is \(n\xi+L\cdot\alpha\). The spatial covariant derivatives only use \(K,D\alpha,D\xi\). The contraction of the exterior derivative with \(n\) is spatially \((\mathcal L_n\alpha)_\Sigma+D\xi+\xi L\). Its spatial two-form part is \(d_\Sigma\alpha\). These identities follow from \(\nabla_n n=L^\sharp\), \(\nabla_i n=K_i{}^j\partial_j\) in a spatial frame, and \(d n^\flat\) having no purely spatial part.

Define the shifted covector velocities
\[
V_a=(\mathcal L_n a)_\Sigma+\Gamma L,\qquad
V_b=(\mathcal L_n b)_\Sigma+c L .
\]
In differentiating \(\Gamma\) and \(c\), the normal Lie derivative of the inverse spatial metric is \(-2K^{ij}\). The resulting normal scalars are
\[
\begin{aligned}
n\Gamma+L\cdot a&=\frac{a\cdot V_a-K(a^\sharp,a^\sharp)}{\Gamma},\\
nc+L\cdot b&=\frac{a\cdot V_b+b\cdot V_a-2K(a^\sharp,b^\sharp)}{\Gamma}
-\frac{c}{\Gamma^2}\left(a\cdot V_a-K(a^\sharp,a^\sharp)\right).
\end{aligned}
\]
Here dot products use the inverse spatial metric. Thus all first derivatives of \(u\) and of every \(X\) depend on the lapse gradient only through the shifted velocities. The pressure material action reads the metric, the label coframe \(F^A{}_i=\partial_i Z^A\), and the normal derivative of \(Z\), with no lapse gradient. The Einstein–Hilbert term is in ADM form after its usual boundary term is removed.

At the aligned reference \(a=b=0\), the kinetic Hessian of the other fields splits into \(M_P^2\) times the metric form \(K_{ij}K^{ij}-(1+c_2)(\operatorname{tr}K)^2\), the \(M_P^2 c_{14}\) æther velocity block, and the unit mediator electric blocks, with the common positive spatial volume factor. At \(c_{13}=0\), the trace coefficient relative to \((\operatorname{tr}K)^2\) is \(-2/3-c_2\). The projected mediator divergence is spatial at the aligned reference, while the acceleration interaction is affine in velocities and contributes zero Hessian. With \(M_P^2>0\), \(c_{14}>0\), and \(2/3+c_2>0\), all these blocks are nondegenerate. At comoving material rest the pressure Hessian for the normal label velocity is \((1+w)mF^{-\top}\gamma F^{-1}\) for positive mass density parameter \(m\), \(0\le w<1\), and invertible \(F\). Smooth inversion therefore gives a local pointwise Legendre chart near this aligned reference. [Pressure Legendre transform](https://github.com/the-omega-institute/trureturing-experiments/pull/1995)

## The lapse term and the mixed bracket

The spatial projections of the normal Lie derivatives of \(a,b\) are \(N^{-1}(\partial_t-\mathcal L_{\mathbf N})\) in the corresponding spatial covector coordinates, with \(\mathbf N\) the ADM shift. Thus replacing ordinary normal velocities by the shifted ones in the canonical pairing contributes the Hamiltonian term
\[
- J^i\partial_i N,\qquad J^i=\Gamma p_a^i+\sum_X c_X^{\mathrm{normal}}p_{b_X}^i ,
\]
where \(c_X^{\mathrm{normal}}=a\cdot b_X/\Gamma\), and \(p_a,p_{b_X}\) are canonical momentum densities. Writing \(\mathcal H_0\) for the pointwise Legendre transform in the shifted velocities and the metric velocity, the exact scalar generator of the other fields on the torus is
\[
H_{\rm other}[N]=\int N(\mathcal H_0+\partial_i J^i).
\]
The independent shift couples to the canonical spatial Lie derivatives. The divergence term is independent of metric momentum, so at fixed canonical data
\[
\frac{\delta H_{\rm other}[N]}{\delta\pi_\gamma^{ij}}=2N K_{ij}.
\]
This also exhibits the term \(-\Gamma D_iN\) in the normal transformation of \(a_i\), and \(-c_X^{\mathrm{normal}}D_iN\) for \(b_{X,i}\).

The pressure Hamiltonian density \(\mathcal H_{\rm mat}(\gamma,Z,F,\Pi)\) contains the metric without its spatial derivatives and is independent of the other momenta. Its cross bracket with the other scalar can only use the \((\gamma,\pi_\gamma)\) pair. In the convention \(\{q,p\}=1\), it is
\[
\{H_{\rm mat}[N],H_{\rm other}[M]\}
=2\int NM K_{ij}\frac{\partial\mathcal H_{\rm mat}}{\partial\gamma_{ij}}.
\]
It cancels in the full scalar-scalar bracket by symmetry in \(N,M\), at arbitrary data in this chart. The pressure self-bracket is the material spatial row with the standard lapse-gradient smearing. The other-fields' scalar self-bracket remains to be derived before the complete parent algebra is established. [Pressure self-bracket](https://github.com/the-omega-institute/trureturing-experiments/pull/2003)

## Replay

    python3 -B ch39-parent-adm-velocities.py

The exact rational replay uses nonzero tilt, mediator, curvature and lapse gradient. It checks the normal-velocity redefinition, including the inverse-metric derivative, and the Legendre lapse correction using explicit canonical momenta. It also checks the trace block and antisymmetry of the mixed metric bracket.
