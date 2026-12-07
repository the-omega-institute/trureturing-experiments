# Direct tensor emission within the metric principal cone

A dynamical preferred frame admits a direct tensor emission vertex even when every physical linear characteristic on the flat vacuum lies within the metric cone. The massive matter doublet below has two different spatial kinetic eigenvalues and a mass matrix that does not commute with its spatial kinetic matrix. The unequal-mass vertex comes from variation of the matter spatial gradient term. [Research issue #1561](https://github.com/the-omega-institute/trureturing-experiments/issues/1561) · [Passive mediator comparison](https://github.com/the-omega-institute/trureturing-experiments/pull/1559)

## Covariant action and flat vacuum

Use signature \((-+++)\). Take Einstein–aether gravity with positive gravitational kinetic normalization and a unit timelike vector \(u\), with the standard aether couplings
\[
 c_1=c_2=c_4=1/4,\qquad c_3=-1/4.
\]
For a real scalar doublet \(\phi\) set \(s^{\mu\nu}=g^{\mu\nu}+u^\mu u^\nu\) and add the Lagrangian density \(\sqrt{-g}\,\mathcal L_m\), where
\[
 \mathcal L_m =
 \tfrac12 (u^\mu\partial_\mu\phi)^{\mathsf T}
                  (u^\nu\partial_\nu\phi)
 -\tfrac12 s^{\mu\nu}(\partial_\mu\phi)^{\mathsf T}C
                                  (\partial_\nu\phi)
 -\tfrac12\phi^{\mathsf T}M^2\phi .
\]
The vacuum \(g=\eta,\ u=\partial_t,\ \phi=0\) has zero aether multiplier and zero stress tensor. Its matter kinetic operator decouples from the linear metric and aether equations because the matter action is quadratic in \(\phi\). The physical tensor, spin-one and spin-zero squared speeds in the gravity and aether sector are \(1,\ 1/2,\ 3/11\). The spin-two energy is positive, the spin-one energy sign is that of \((2c_1-c_1^2+c_3^2)/(1-c_{13})=1/2\), and the spin-zero energy sign is that of \(c_{14}(2-c_{14})=3/4\). [Jacobson and Mattingly, wave speeds](https://arxiv.org/abs/gr-qc/0402005) · [Eling, energy signs, Eqs. 39–41](https://arxiv.org/abs/gr-qc/0507059)

In the \(u\)-rest frame the matter squared frequencies are the eigenvalues of \(A(r)=M^2+r^2 C\) at \(r=|\mathbf p|\). For \(M^2>0\) they are positive, and the principal matter squared speeds are the eigenvalues of \(C\). The tensor mode has a pure spatial TT metric representative with \(\delta u=0\). Set \(g_{ij}=\delta_{ij}+\kappa h_{ij}\) on that mode. The only variation of the quadratic matter Lagrangian that contributes to this external polarization is then
\[
 \delta\mathcal L_m=\tfrac{\kappa}{2}h_{ij}
                   (\partial_i\phi)^{\mathsf T}C(\partial_j\phi).
\]
The time kinetic factor is unchanged, and the density and mass variations vanish by the trace condition. There is no flat-vacuum bilinear mixing which would attach another field to the external tensor or matter eigenstates. For minimal relativistic matter \(C=I\), the off-diagonal matrix element between orthogonal mass eigenstates vanishes. A preferred rest frame can support a nonzero amplitude. [Nieves and Pal, general medium form factors, §4](https://arxiv.org/abs/0712.4345)

## Equal momentum magnitudes give an emission shell

Let \(0<C\preceq I\) and \(M^2>0\) be real symmetric \(2\times2\) matrices with \([M^2,C]\ne0\). For every \(r\), the eigenvalues \(E_H(r)^2>E_L(r)^2>0\) of \(A(r)\) are distinct. A repeated eigenvalue would make \(A(r)\) scalar and would imply \([M^2,C]=0\). In the orthonormal eigenbasis \((v_H,v_L)\) of \(A(r)\), the \(LH\) component of \([A(r),C]\) is
\[
 (E_L(r)^2-E_H(r)^2)\,v_L^{\mathsf T}Cv_H .
\]
A nonzero real two-dimensional skew matrix has a nonzero off-diagonal component in every orthonormal basis. The commutator is independent of \(r\), so the matter vertex factor is nonzero at equal incoming and outgoing momentum magnitudes.

Choose \(r^2>\lambda_{\max}(M^2)\). The matrix bound \(A(r)\preceq(\lambda_{\max}(M^2)+r^2)I\) gives \(0<k=E_H(r)-E_L(r)<2r\). Take
\[
 \mathbf p=(p_\perp,0,k/2),\qquad
 \mathbf q=(p_\perp,0,-k/2),\qquad
 p_\perp^2=r^2-k^2/4>0 .
\]
The momentum transfer is \(k\hat{\mathbf z}\). Its energy in the unit-speed TT sector is \(k\), so the three legs are exactly on shell. The plus polarization \(e_+=\operatorname{diag}(1,-1,0)/\sqrt2\) gives \(e_+^{ij}p_iq_j=p_\perp^2/\sqrt2\). The coefficient of the amputated cubic matrix element is \(\kappa (v_L^{\mathsf T}Cv_H)e_+^{ij}p_iq_j\), up to the external phase convention.

At fixed incoming \(\mathbf p\) vary the emitted radial momentum \(k'\) in the direction \(\hat{\mathbf z}\). The derivative of the energy residual \(E_H(|\mathbf p|)-E_L(|\mathbf p-k'\hat{\mathbf z}|)-k'\) at the equal-magnitude shell is
\[
 -1-\frac{k\,v_L^{\mathsf T}Cv_L}{2E_L(r)}<0 .
\]
This follows by differentiating the simple lower eigenvalue of \(A\) with respect to its squared radius. The radial root persists on an open set of emission directions. With canonical free external states the tree TT decay rate is positive, since the phase-space Jacobian is finite and the matrix element remains nonzero on a neighborhood. Commuting real symmetric \(M^2,C\) admit a common species basis in which the direct tensor coupling is species-diagonal.

## Exact replay

Set
\[
 C=\operatorname{diag}(1/4,3/4),\qquad
 M^2=\tfrac12\begin{pmatrix}5&3\\3&5\end{pmatrix}-\tfrac{13}{16}C.
\]
The mass matrix is bounded below by \((25/64)I\). With \(r^2=13/16\), the normalized heavy and light eigenvectors are \((1,1)/\sqrt2\) and \((1,-1)/\sqrt2\), with energies \(2\) and \(1\). The spatial momenta are \((3/4,0,\pm1/2)\) and the emitted tensor momentum is \((0,0,1)\). The plus coefficient is \(-9\kappa/(64\sqrt2)\), the cross coefficient is zero in this basis, and the radial derivative is \(-5/4\).

The characteristic check concerns propagation of the flat-vacuum physical linear modes. The vertex is a first-gradient interaction using a vector preferred frame. Nonlinear metric–matter evolution and an interacting continuum quantum theory remain open for this model.

~~~sh
python3 ch39-aether-direct-emission.py
~~~
