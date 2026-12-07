# Metric-local Peierls brackets for finite modified mediators

Consider a smooth on-shell background of the finite modified Einstein–æther mediator action on a short globally hyperbolic periodic spacetime slab \(I\times\mathbb T^3\). Assume the small-background and strict physical speed bounds of the metric-domain calculation hold uniformly, and the time slices are metric spacelike. Compact invariant linear observables then have a metric-local Peierls form, independent of which separated harmonic speeds are chosen in the physical margin. Local scalar reference labels with independent gradients supply a class of such tests. [Metric domain of dependence](https://github.com/the-omega-institute/trureturing-experiments/pull/1709) · [Khavkine, covariant phase space and Peierls brackets](https://arxiv.org/abs/1402.1282) · [Research issue #1724](https://github.com/the-omega-institute/trureturing-experiments/issues/1724)

## Green responses on invariant test currents

Let \(P\) be the full variational Hessian on the algebraically reduced field chart and \(R\) the linearized diffeomorphism map on vector fields. Identify test currents with the variational dual using a fixed background pairing and volume density. Formal adjoints use this pairing. Diffeomorphism invariance at the on-shell background gives
\[
P^\dagger=P,\qquad PR=0,\qquad R^\dagger P=0 .
\]
For each pair of distinct auxiliary speeds in the gap, write \(Q=P+AC\) for the full linear gauge-fixed equation. Take the prescribed reference connection equal to that of the background metric, as a fixed connection when the fields vary. The background gauge condition vanishes, so the gauge-fixed linearization has exactly this factorization, including the lower-order terms.

The finite first-order local evolution result for this symbol and its metric domain give retarded and advanced solutions \(G_{\rm ret} f,G_{\rm adv} f\) to \(Qh=f\) for smooth compact spacetime test currents. One solves with zero data on a slice before or after the source. Linear energy estimates on the smooth slab give these solutions throughout the interval, with support in the corresponding metric future or past of the source. The subsidiary operator \(R^\dagger A\), after its nonsingular metric identification of the gauge fibers, is normally hyperbolic for the outer auxiliary metric, with smooth lower-order coefficients. Thus for a test \(f\) satisfying \(R^\dagger f=0\) the equation
\[
(R^\dagger A) C G_{\rm ret/adv} f=0
\]
and zero end data give \(C G_{\rm ret/adv} f=0\). In particular \(P G_{\rm ret/adv} f=f\) on invariant tests.

Integration by parts then gives \(\langle f,G_{\rm ret}g\rangle=\langle G_{\rm adv}f,g\rangle\) for compact invariant \(f,g\). Indeed replace \(f\) by \(P G_{\rm adv} f\), move the formally self-adjoint Hessian and use \(P G_{\rm ret}g=g\). The support intersection lies inside a compact interior time subslab, so the integration introduces no boundary term.

The response can also be compared in two gauges. Given \(h=G_{\rm ret/adv}f\) in the first gauge, solve \(C'R\chi=-C'h\) with zero data at the corresponding time end. This is an inhomogeneous normally hyperbolic equation for the second coordinate metric. Its causal cone lies within the metric cone, so the smooth correction \(R\chi\) stays inside the same one-sided metric support. Then \(P(h+R\chi)=f\) and \(C'(h+R\chi)=0\). By uniqueness \(h+R\chi=G'_{\rm ret/adv}f\). A compact invariant test pairs to zero with \(R\chi\).

## The linear observable algebra

Let \(\Delta=G_{\rm ret}-G_{\rm adv}\) and define
\[
\varsigma([f],[g])=\langle f,\Delta g\rangle,\qquad
[f]\in\{f\in\Gamma_c:R^\dagger f=0\}/P\Gamma_c .
\]
Here \(\Gamma_c\) is the space of smooth spacetime-compact test sections in the chosen field pairing. For an invariant test \(P\Delta g=0\). Formal adjointness and reciprocity then make the form well defined in both test slots, and antisymmetry follows from reciprocity. It is gauge independent and vanishes for metric-spacelike separated test supports. It defines the algebraic canonical commutation relations for this linear space, allowing central directions if the form has a radical.

On the periodic slab one can also identify the quotient of tests with smooth solutions modulo smooth linearized diffeomorphisms. If \(Ph=0\), choose a temporal cutoff \(\rho\) that is zero early and one late. The source \(f=P(\rho h)=P((\rho-1)h)\) is compact and invariant. Gauge-correcting these two one-sided responses gives \([\Delta f]=[h]\). Conversely if \(\Delta f=R\chi\), let \(\rho\) change from zero to one within a compact time subslab that contains the source. The section \(k=G_{\rm ret}f-R(\rho\chi)\) vanishes early and late, and \(Pk=f\). Conversely again, a compact \(k\) with \(Pk=f\) can be gauge-corrected with both one-sided conditions, so \(\Delta f\) is pure gauge.

## Relational linear tests

Suppose four smooth local covariant scalar labels \(S^A\) have an invertible background Jacobian \(J^A{}_\mu=\partial_\mu S^A\) on a coordinate patch. For any local covariant scalar \(F\), its variation at fixed label is
\[
D_F h=\delta F[h]-(\partial_\mu F)(J^{-1})^\mu{}_A\,\delta S^A[h] .
\]
This follows by differentiating the local inverse of the label map. The scalar transformation laws give \(D_FR=0\). A smooth test density compactly supported inside the patch therefore produces the compact invariant source \(D_F^\dagger\eta\). For the label-space version, choose a patch on which the label map is a diffeomorphism onto its image. Fix a compact test density inside that image and pull it back using the background label Jacobian. Such relational linear observables with spacelike separated background supports commute in the corresponding linear algebra. This construction assumes an independent label patch and a smooth admissible background. Construction of states and interacting relational observables remain open. [Brunetti, Fredenhagen, Hack, Pinamonti and Rejzner, relational perturbations](https://arxiv.org/abs/1605.02573)

## Replay

The rational fixture checks the invariant-source projection and gauge change for two separated sample pencils, and the cancellation of the scalar variations for four affine background labels. The retarded and advanced support and the adjoint argument are the analytic steps above.

```text
python3 ch39-mediator-peierls.py
```
