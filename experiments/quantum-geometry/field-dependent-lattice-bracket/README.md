# A field-dependent bracket for lattice metric lengths

Positive lengths on a one-dimensional periodic grid admit an exact field-dependent bracket with local formulas. Its derivative terms cancel the Jacobi defect of the ordinary centered bracket at the flat configuration. A canonical realization reduces to the total length and its conjugate momentum when the difference operator has rank \(N-1\). [Research issue #1399](https://github.com/the-omega-institute/trureturing-experiments/issues/1399) · [Field-independent scalar obstruction](../lattice-scalar-jacobi/README.md)

## Closure before freezing the metric

Let \(D\) be a real finite-range linear difference on an \(N\)-cycle such that \(\mathbf1^{\mathsf T}D=0\). Products and scalar division below are pointwise. Use an embedding displacement \(v\) on the open set \(a(v)=1+Dv>0\) and a fixed scalar label \(\xi\). Define the vector field \(R_\xi(v)=-a(v)\xi\). With the vector-field commutator convention \([X,Y]=dY[X]-dX[Y]\), its derivative is \(dR_\xi[w]=-\xi Dw\). The commutator is exactly \(R_{C_a(\xi,\eta)}\), with parameter
\[
 C_a(\xi,\eta)=\frac{\xi D(a\eta)-\eta D(a\xi)}a .
\]
For sections \(\xi(v),\eta(v)\) also varying with the configuration, the bracket is \(C_a(\xi,\eta)+d\eta[R_\xi]-d\xi[R_\eta]\) by the product rule in configuration space. The map from labels to velocities is pointwise invertible on the positive domain. Pulling back the ordinary vector-field bracket therefore proves Jacobi with all the configuration derivative terms. In particular, for constant labels,
\[
 \sum_{\mathrm{cyclic}}\left(
      C_a(C_a(\xi,\eta),\zeta)-d_vC_a(\xi,\eta)[R_\zeta]\right)=0 .
\]
The bracket evaluated only at \(a=1\) is \(\xi D\eta-\eta D\xi\). On the eight-cycle with centered unit-step \(D\), the Jacobi sum of this algebraic expression at site impulses \(0,1,2\) is \((-e_0+e_2)/4\). Here the cyclic sum of the corresponding derivatives is the same nonzero vector. The full sum vanishes. [Field-dependent gauge brackets](https://arxiv.org/abs/1010.0899)

## Metric action and canonical realization

The induced variation on lengths is \(S_\xi(a)=-D(a\xi)\). It is well defined directly on all positive length arrays and preserves \(L=\sum_i a_i\). Its commutator is \(S_{C_a(\xi,\eta)}\) by the same direct differentiation. For the metric array \(g=a^2\), its variation is \(\delta_\xi g=-2aD(a\xi)\). When \(D\) is the periodic forward difference, or the centered difference on an odd cycle, its image is the zero-sum subspace. Any two positive length arrays of the same total can then be joined by a feasible finite path. On their straight segment \(a(s)\), solve \(Dw=a(1)-a(0)\) once and choose the time-dependent label \(\xi(s)=-w/a(s)\). It generates the exact tangent to the segment. For any \(D\), the same proof identifies the reachable set as the positive part of the affine space \(a(0)+\operatorname{im}D\). On an even centered cycle the alternating linear total gives an additional invariant.

For canonical coordinates \((a_i,\pi_i)\) with symplectic form \(\sum_i da_i\wedge d\pi_i\), choose the momentum-linear generators \(G_\xi=\pi^{\mathsf T}S_\xi(a)\). With \(\{F,G\}=\partial_aF\cdot\partial_\pi G-\partial_\pi F\cdot\partial_aG\), the commutator calculation gives
\[
 \{G_\eta,G_\xi\}=G_{C_a(\xi,\eta)} .
\]
Thus these are first-class constraints. Their common zero set is \(D^{\mathsf T}\pi=0\), since multiplication by \(a\) is invertible. The momentum variation is \(\delta_\xi\pi=\xi(D^{\mathsf T}\pi)\), which vanishes on the constraint surface. For rank \(N-1\), the constraint surface has \(\pi=P\mathbf1\). The positive length arrays of fixed \(L\) form one orbit and its pullback symplectic form is \(dL\wedge dP\). The quotient is therefore the canonical pair \((L,P)\) with \(L>0\).

## Smooth input limit

For a fixed smooth periodic displacement \(v(x)\) with \(1+v'>0\), sample it and the labels on a uniform mesh of spacing \(h\). The centered operator can be applied to their smooth periodic extensions before sampling. For sufficiently smooth data, \(a_h=1+D_hv=1+v'+O(h^2)\) in \(C^1\) and \(D_h(a_h\eta)=((1+v')\eta)'+O(h^2)\) uniformly. Consequently \(C_a(\xi,\eta)=\xi\eta'-\eta\xi'+O(h^2)\). The variation of \(g\) similarly approaches \(-\xi g'-2g\xi'\) at order \(h^2\). For the forward difference the same estimates give first-order consistency. The exact finite closure uses the field derivatives even at configurations where the label expression at fixed \(a\) fails Jacobi.

The construction supplies the one-dimensional configuration and constraint law. Realizing an analogous algebra and an invariant action for a nonlinear relativistic tensor field remains open.

## Replay

The script checks the exact derivative cancellation, the commutator and Poisson bracket at a nonflat rational configuration, and a length-preserving forward-difference path. It also tests the convergence order on smooth periodic data.

~~~sh
python3 experiments/quantum-geometry/field-dependent-lattice-bracket/ch39-field-dependent-lattice-bracket.py
~~~
