# An acoustic Hadamard state for a relational mediator observable

The spectator of the exact relational-label background has a real normally hyperbolic equation with a positive bundle metric. Its linear algebra admits a quasifree state of acoustic Hadamard form. The relational scalar contraction inherits the acoustic wavefront directions and commutes at physical-metric spacelike separation. [Exact label background](https://github.com/the-omega-institute/trureturing-experiments/pull/1734) · [Relational Peierls pairing](https://github.com/the-omega-institute/trureturing-experiments/pull/1726) · [Research issue #1735](https://github.com/the-omega-institute/trureturing-experiments/issues/1735)

## The spectator's acoustic operator

Let \(c=c_Y\in(0,1)\). On the exact background the spectator has zero value and vanishing acceleration coupling. Its linearized equation acts on the real rank-three covector bundle \(E\) annihilating \(u\), with positive fiber pairing \(h_E=g^{-1}|_E\). Orthogonality is an algebraic restriction and the spectator Hessian has zero mixed blocks with all other variations.

Let \(P_Y\) be its Euler–Lagrange Hessian with respect to \(h_E\) and physical volume. In a frozen orthonormal æther frame its electric energy gives the common temporal coefficient and its curl and divergence squares sum to \(c^2|\mathbf k|^2\) on every polarization. Thus its differential principal quadratic form, with \(\partial\) replaced by a covector, is \(-(u\cdot\xi)^2+c^2|\xi_\perp|^2\) times the identity. This is \(c^2g_c^{-1}(\xi,\xi)\), where
\[
g_c^{\mu\nu}=g^{\mu\nu}+(1-c^{-2})u^\mu u^\nu,\qquad
(g_c)_{\mu\nu}=g_{\mu\nu}+(1-c^2)u_\mu u_\nu .
\]
The full differential operator \(\widetilde P=P_Y/c^2\) is therefore normally hyperbolic for \(g_c\). It commutes with fiberwise conjugation on the complexification of \(E\).

The physical and acoustic volume densities satisfy \(d{\rm vol}_{g_c}=c\,d{\rm vol}_g\), as seen in the same frame. Choose the fiber metric of \(\widetilde P\) to be \(c\,h_E\). Then
\[
\int\langle v,\widetilde P v'\rangle_{c\,h_E}\,d{\rm vol}_{g_c}
=\int\langle v,P_Y v'\rangle_{h_E}\,d{\rm vol}_{g}.
\]
This keeps exact formal self-adjointness. A section \(f\) representing a test with the physical pairing is represented by \(f/c^2\) in the acoustic pairing, so the Green responses and the Peierls form agree with the original action's normalization.

The acoustic tangent cone is contained in the physical cone and the same time function is temporal for both metrics. The spatial slices of the small periodic slab are compact. On every compact inner time subinterval the smooth coefficients give a uniform coordinate speed bound for acoustic causal curves parametrized by time. A curve ending at an interior finite time therefore has a spatial limit and can extend. It follows that the time slices are Cauchy for the acoustic metric as well.

## State and observable singular directions

The real positive-bundle Hadamard existence result applies to \(\widetilde P\) on this smooth acoustic spacetime. In particular Fewster and Strohmaier's Corollary 5 treats a real formally self-adjoint normally hyperbolic operator on the complexification of a real positive finite-rank bundle. They use signature \((+---)\) and the advanced-minus-retarded difference. Apply their result to \((-g_c,-\widetilde P)\) with the same time orientation. Each Green operator changes sign under \(\widetilde P\mapsto-\widetilde P\), so their difference becomes \(G_{\rm ret}(\widetilde P)-G_{\rm adv}(\widetilde P)\), the convention of the Peierls calculation. The test rescaling gives a quasifree acoustic Hadamard state with the exact spectator commutator. [Fewster and Strohmaier, Theorem 4 and Corollary 5](https://arxiv.org/abs/2510.11492)

On the independent label patch the observable of the preceding experiment is \(F_{\rm lin}=g^{-1}(Y,X_0)\), with a smooth nonzero fiber evaluator \(l\) on a sufficiently small patch. Its two-point distribution is obtained by applying \(l\) in both variables to the spectator distribution, then using the label diffeomorphism to express it in label coordinates. The Hadamard cotangent relation follows the null bicharacteristics of \(g_c\). Near the diagonal the leading vector Hadamard coefficient is a nonzero scalar factor times parallel transport and the identity at coincidence. The \(c h_E\)-dual vector of \(l=h_E(X_0,\cdot)\) is \(X_0/c\). At coincidence the contraction gives a nonzero universal factor times \(h_E(X_0,X_0)/c>0\). It remains nonzero along sufficiently short acoustic null segments through the patch. Thus the relational scalar retains the corresponding acoustic singularity. [Sahlmann and Verch, vector-valued Hadamard form](https://arxiv.org/abs/math-ph/0008029)

For an acoustic-null covector with nonzero spatial component, the physical norm is
\[
g^{-1}(\xi,\xi)=(1-c^2)|\xi_\perp|^2>0 .
\]
The same acoustic singularity is present in the local causal commutator, from the nonvanishing leading Hadamard coefficient. A two-point function obeying the physical-metric Hadamard wavefront condition would have an antisymmetrization confined to physical null covectors, which excludes this commutator singularity. Thus the physical-metric Hadamard condition cannot hold for this relational linear field on the patch. The causal support of the commutator stays within the narrower acoustic tangent cone, so physical-metric spacelike separation still entails commutation. At this background the spectator's gauge variation is zero, and its Hessian is a direct block. Thus the invariant-test quotient and its Peierls form split off the spectator summand. A tensor product with an algebraic state on the complementary summand gives an algebraic state of the direct sum. A microlocally specified state for the coupled constrained sector and a construction of interacting relational products remain open.

## Replay

The rational fixture checks the two cone forms on acoustic null rays, the exact pairing rescaling, and the nonzero projected diagonal coefficient. It also checks the normalization of the commutator derivative for a frozen harmonic mode. The wavefront and state statements use the cited analytic results.

```text
python3 ch39-acoustic-hadamard.py
```
