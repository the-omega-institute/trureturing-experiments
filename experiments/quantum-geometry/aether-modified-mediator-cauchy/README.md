# Local Cauchy evolution for finite modified mediators

For the finite modified exterior and divergence action, use the small-background and strictly submetric bare-speed hypotheses of the physical principal calculation. The separated harmonic gauge with auxiliary speeds \(2\) and \(3\) then has a locally well-posed Cauchy problem on every smooth slice whose positively oriented normal covector lies strictly inside the outer auxiliary timelike cone. The result is local in a field chart and on the interior of the initial slice. It applies to compatible coordinate Cauchy data, with the original metric constraints imposed for solutions of the ungauged equations. [Physical principal calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/1702) · [Separated harmonic gauge](https://github.com/the-omega-institute/trureturing-experiments/pull/1705) · [Research issue #1704](https://github.com/the-omega-institute/trureturing-experiments/issues/1704)

## A first-order system for the derivatives

In coordinates with the initial slice at \(t=0\), use the chart \(U=(g_{\mu\nu},u_i,X_{j,i})\) with covariant spatial components. The future unit constraint solves for \(u_0\) and then each orthogonality constraint solves for \(X_{j,0}\). These are smooth local functions because \(u^0\ne0\). In this chart the gauge-fixed system has the form
\[
Q^{\mu\nu}(x,U)\partial_\mu\partial_\nu U+F(x,U,\partial U)=0.
\]
The first-derivative part of the action is quadratic in field derivatives with coefficients depending smoothly on the fields. The Einstein action differs from such a density by a divergence. The gauge term differentiates a first-derivative expression and its second-derivative coefficients likewise depend only on the fields. The reference connection contributes smooth coordinate dependence. We can take \(Q^{\mu\nu}\) symmetric in its spacetime indices.

Use independent coordinate one-forms \(W^A\), one for each component \(U^A\), and impose
\[
u\cdot(dU-W)=0,\qquad \iota_u dW=0,\qquad
Q^{\mu\nu}(x,U)\partial_\mu W_\nu+F(x,U,W)=0.
\]
The contraction of a two-form with \(u\) is automatically annihilated by \(u\) again. Its three spatial components give exactly the independent equations in this chart. There are \(5N\) equations for the \(5N\) unknown amplitudes when \(U\) has \(N\) components. The coordinate derivatives of the \(W_\nu\) in the last row are taken in the same chart as the original equation.

Freeze the fields and change components and covectors linearly to the æther rest frame. The transport equation for \(U\) has zero spatial speed in this frame. The curl rows read \(\partial_0 W_i=\partial_i W_0\). Substituting them into the last equation gives
\[
Q^{00}\partial_0 W_0+(Q^{0i}+Q^{i0})\partial_i W_0+
Q^{ij}\partial_i W_j=0 .
\]
The temporal coefficient \(Q^{00}\) is invertible by the separated gauge calculation. At a unit spatial covector \(k\), split \(W_i\) into its component along \(k\) and its transverse part. In the variables \(v=(W_0,W_\parallel)\) and \(z=(W_\perp,U)\) the spatial evolution matrix, normalized by the temporal coefficient, is
\[
L(k)=
\begin{pmatrix}
M(k)&D(k)\\
0&0
\end{pmatrix}.
\]
The upper-left block is the separated gauge companion in derivative variables. In the Fourier convention with \(\partial_i=ik_i\), the derivative variables agree with the usual scaled amplitude and temporal derivative up to a constant swap and complex factors of modulus one. It has a smooth positive symmetrizer. It is invertible uniformly in direction because the physical stiffness is positive, including the metric tensor block, and all auxiliary speeds are nonzero. The change \((v,z)\mapsto(v+M^{-1}Dz,z)\) converts \(L\) to \(\operatorname{diag}(M,0)\). Pulling back the companion form plus the Euclidean form on the transverse and \(U\) variables gives a smooth positive symmetrizer for the whole \(5N\)-component system. The transverse projection is the smooth bundle projector \(I-kk^\top\).

## Choice of initial normal and Sobolev solutions

Write any covector as an æther-time component \(u\cdot\xi\) and a spatial component \(\xi_\perp\) measured by the positive spatial metric. When \(u\cdot\xi\ne0\), the first-order characteristic equations force \(\delta U=0\) and \(\delta W=\xi v\) for some \(N\)-component amplitude \(v\). The last row is then \(Q(\xi,\xi)v=0\). The remaining possible roots lie at \(u\cdot\xi=0\). Thus the connected cone of noncharacteristic covectors containing the positive æther-time normal is
\[
u\cdot\xi>3|\xi_\perp|.
\]
Inside it all branches are separated from the normal covector. Its boundary is characteristic by the outer auxiliary gauge-condition branch. This is the future timelike covector cone of \(\hat g\).

Apply Métivier's smooth time-direction invariance for first-order symbols with the fields as parameters. The æther-time symmetrizer is smooth on the nonzero spatial directions locally in the fields, and the initial normal stays in a compact subcone after restricting the coordinate neighborhood. The theorem gives a smooth positive symmetrizer after normalizing by the time coefficient for the actual slice. Its strict inequalities define an open set in the fields. The first-order quasilinear Sobolev theorem gives local existence, uniqueness and continuous dependence with \(U,W\) in \(C_tH^s\cap C_t^1H^{s-1}\). For definiteness take integer \(s\ge5\), initial \(U\) in \(H^{s+1}\) and initial \(W\) in \(H^s\), locally in spatial coordinates. The compatible solution has \(W=dU\), hence \(U\in C_tH^{s+1}\cap C_t^1H^s\). The local result uses the usual localization of the energy estimate and finite propagation for the first-order system. [Métivier, Theorems 4.11 and 4.13](https://arxiv.org/abs/1310.4760) · [Taylor, Theorem 5.2.D](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2018/04/NLIN.pdf)

## Derivative and metric gauge constraints

Prescribe the tangential components of \(W\) to equal the tangential derivatives of the initial \(U\). Let \(E=W-dU\). The first equation gives \(\iota_u E=0\) and the second gives \(\iota_u dE=0\). By Cartan's formula \(\mathcal L_u E=0\). The initial tangential components of \(E\) vanish and \(u\) is transverse, so the full initial \(E\) vanishes. Lie transport gives \(W=dU\) throughout the local solution. Both the gradient and the curl compatibility follow.

For the original equations also impose \(H=0\) and \(n_\mu E_{\rm met}^{\mu\nu}=0\) on the initial slice, where \(E_{\rm met}\) is the original metric equation after eliminating the algebraic multipliers, and \(n=dt\). These are conditions on the initial data. In the chart of covariant spatial fields, the principal diffeomorphism variation at the purely normal covector \(n\) has zero retained matter components. The identity \(R(n)^\dagger P(n)=0\) therefore removes \(\partial_t^2 U\) from the four normal metric rows. Their remaining terms involve the given coordinate Cauchy data and tangential derivatives. The multipliers eliminated by the discarded temporal rows recover the original metric tensor on the reduced chart.

On the resulting gauge-fixed solution the normal constraints and the vanishing tangential derivatives of \(H\) imply its vanishing normal derivative, using \(2n_\mu\hat{\mathcal P}_\alpha{}^{\beta\mu\nu}n_\beta=\hat q(n)\delta_\alpha^\nu\) and \(\hat q(n)<0\). The homogeneous \(\hat g\)-wave equation for \(H\) then propagates \(H=0\). A smooth first jet that already obeys the original normal constraints can impose \(H=0\) by varying only the second normal jet of the coordinates. The corresponding change of \(H\) is \(\tilde q(n)b\) for a four-vector \(b\), via the temporal diffeomorphism symbol, and \(\tilde q(n)\ne0\). The diffeomorphism fixes the hypersurface and its first coordinate jet. Pull back the dynamical fields and hold the prescribed reference connection fixed. The statement assumes the original constraint equations have been satisfied by the data. A metric domain-of-dependence theorem for geometrically identified physical observables and extension to a continuum of mediators remain open.

## Replay

The rational replay checks the transverse shear with a nonzero transverse-to-longitudinal coupling and a positive companion form. It also verifies the first-order characteristic factor for an anisotropic physical wave and the two auxiliary wave speeds under a rational tilt. The replay checks the displayed matrix steps. The equations and energy argument establish the finite-action result.

```text
python3 ch39-modified-mediator-cauchy.py
```
