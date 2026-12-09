# The parent hypersurface-deformation algebra on the regular marked chart

The classical parent constraints of the modified æther, polar mediator and marked pressure model obey the usual hypersurface-deformation algebra throughout the regular ADM chart. The proof derives the normal bracket by varying the unfixed action on the graph of the Legendre transform. It applies to each fixed smooth positive external material density used in the pressure reduction. [Research issue #2026](https://github.com/the-omega-institute/trureturing-experiments/issues/2026) · [Regular Legendre chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2027)

## Canonical and normal variations

Use the closed torus, signature \((-+++)\), and the canonical variables \((q,p)\) of the regular chart. The coordinates \(q\) are the spatial metric \(\gamma\), æther tilt covector \(a\), spatial polar mediator covectors \(b_X\), and material labels \(Z\). Solve the unit and orthogonality conditions before the Legendre transform as in the chart construction. The unfixed action is
\[
S_{\rm can}=\int dt\,\left(\int_\Sigma p\dot q-H[N]-C[B]\right).
\]
Here \(N>0\) is the lapse and \(B\) is the shift. Both functionals are linear in their smearings. In particular, integrating the canonical lapse-gradient term by parts puts it in the scalar density. The shift generator is \(C[B]=\int p\,\mathcal L_B q\).

We evaluate the variation of this unfixed action at histories with \(B=0\) identically. For a smooth test \(E(t,x)\) compactly supported in time, use the spacetime descriptor \(\xi=E n=(E/N)\partial_t\) on this history. The metric Lie variation gives
\[
\delta N=\dot E,\qquad
\delta B^i=\gamma^{ij}(E\partial_jN-N\partial_jE),\qquad
\delta\gamma_{ij}=2E K_{ij}.
\]
The shift variation must be retained even though its initial value is zero.

The remaining variations follow by pulling spacetime tensors back to the fixed coordinate slice. For a covector \(\xi_0 n^\flat+\alpha\) with spatial part \(\alpha\), the variation of its pullback under \(E n\) is
\(E((\mathcal L_n\alpha)_\Sigma+\xi_0 D\log N)-\xi_0 dE\).
Consequently the two types of covectors vary as
\[
\delta a_i=E V_{a,i}-\Gamma\partial_i E,\qquad
\delta b_{X,i}=E V_{b_X,i}-c_X^{\rm normal}\partial_iE.
\]
The scalar labels give \(\delta Z^A=E nZ^A\). These variations preserve the reconstructed algebraic constraints because the spacetime tensors satisfy them identically. The displayed configuration variations equal \(\{q,H[E]\}\) on the Legendre graph. For the covectors this uses the divergence in the scalar density, whose momentum derivative gives the terms with \(dE\). For \(\gamma\) and \(Z\) it uses the ordinary pointwise Legendre derivative. [Projectable spacetime descriptors](https://arxiv.org/abs/gr-qc/9612037) · [Lapse divergence term](https://github.com/the-omega-institute/trureturing-experiments/pull/2027)

## Variational proof of the strong normal identity

On the graph \(p=P(q,\dot q,N,B)\) the canonical action agrees with the ADM Lagrangian action, with its boundary term accounted for. The momentum Euler derivative vanishes at every history on this graph by the definition of the Legendre transform. Hence varying the graph action only requires the correct variations of \((q,N,B)\). One may use the canonical variation of \(p\) even though it is independent of the induced graph variation. The first variation takes the chosen vector \(\xi\) on the given history. Dependence of this descriptor on the history does not alter that first variation. Covariance and compact support in time give zero action variation, and periodicity removes the spatial boundary terms.

Let \(G=H[E]\), and choose \(\delta q=\{q,G\}\), \(\delta p=\{p,G\}\). The bulk part of the canonical kinetic variation is \(\partial_t G\), where the derivative holds canonical fields fixed. The bulk action variation at zero shift is therefore
\[
\int dt\,\left(\partial_tG+\{G,H[N]\}
      -H[\delta N]-C[\delta B]\right)=0 .
\]
Inserting \(\partial_tG=H[\dot E]\) cancels the lapse variation. For any fixed smooth spatial \(e\), take \(E(t,x)=\eta(t)e(x)\) with arbitrary compactly supported \(\eta\). The remaining integrand is \(\eta(t)\) times the difference of the two spatial functionals at the given history.

The inverse Legendre map realizes each regular phase point by a choice of configuration velocities at a chosen time on such a history, for any prescribed positive lapse and zero shift. No canonical equation of motion is required for these histories. The fundamental lemma in time thus gives
\[
\{H[e],H[N]\}=C[\gamma^{ij}(e\,\partial_j N-N\,\partial_j e)]
\]
at every regular phase point. Positive lapses linearly span all smooth real smearings on the compact torus, extending the identity by linearity. Neither the scalar row nor a spatial row was imposed in the argument.

The spatial Lie generator also acts on the conjugate momenta by their dual spatial Lie derivatives. Thus \(\{C[b],C[c]\}=C[[b,c]]\). The scalar density is a weight-one spatial density, including the divergence of the momentum density, so \(\{C[b],H[N]\}=H[b^i\partial_iN]\). Together the three identities give the classical parent algebra for this action and chart. The reasoning uses the usual projectable generator construction and its explicit realization for these independent fields. [Diffeomorphism constraints in the canonical formalism](https://doi.org/10.1103/PhysRevD.55.658)

## Consequences for the material spatial gauge

The Legendre and normal-variation steps apply to each prescribed smooth positive target volume form \(D(Z)d^3Z\). Its pullback supplies the material action and transforms with the labels, while the chosen target profile is fixed. For \(0\le w<1\) the pointwise pressure Legendre inversion is regular for finite momenta and invertible coframe. The other-field Legendre chart is independent of that profile. The parent identity therefore supplies the hypothesis used by the material spatial Dirac reduction and the positive-density Poisson-commuting reformulation on their common regular branch. Constructing a continuum quantum representation of these local scalar constraints remains open. [Material spatial elimination](https://github.com/the-omega-institute/trureturing-experiments/pull/2003) · [Positive pressure density](https://github.com/the-omega-institute/trureturing-experiments/pull/2007)

## Replay

    python3 -B ch39-parent-hypersurface.py

The exact rational fixture computes the four-dimensional metric and covector Lie variations at a nonconstant lapse and off-diagonal spatial metric. It verifies the multiplier and spatial pullback formulas, including the nonzero shift variation at zero initial shift. The variational argument establishes the full bracket.
