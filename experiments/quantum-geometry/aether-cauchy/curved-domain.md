# Metric domain for smooth constrained Einstein–æther and matter evolution

Fix the parameters and sourced tetrad reduction in the accompanying experiment. Consider two smooth, constraint-satisfying solutions on a common local spacetime slab in the same prescribed coordinate and triad gauges. Suppose the first-order data agree on an open part of the initial slice. They then agree wherever the backward metric causal domain of a point stays in the slab and meets the initial slice inside that open part. The metric may be taken from either solution. The argument uses a finite differential elimination of the fast constraint branch. [Sourced reduction and its hypotheses](README.md) · [Research issue #1567](https://github.com/the-omega-institute/trureturing-experiments/issues/1567)

## Polynomial elimination of the constraint branch

Use the order-six and order-five vector polynomials below on the connection variables \(V=(K,N,a)\). Let \(\xi\) be the spatial covector in the æther frame, \(b=|\xi|^2\), and let \(m(\xi),p(\xi)\) denote the Hamiltonian and three momentum rows of the first-order constraint symbol. Define
\[
 Q(\tau,\xi)=\tau(\tau^2-b)(\tau^2-b/2)(\tau^2-3b/11).
\]
The rational replay checks the full matrix identity
\[
 Q(P(\xi),\xi)V =
     S_m(\xi)\,m(\xi)V + S_p(\xi)\,\bigl(\xi\cdot p(\xi)V\bigr).
\]
The sole nonzero block of \(S_m\) is \(K\), with entries
\[
 (S_m)_{K,ab}=\frac{12740\,b^3\delta_{ab}-16380\,b^2\xi_a\xi_b}{72171}.
\]
The nonzero blocks of \(S_p\) are \(N,a\), with entries
\[
 (S_p)_{N,ab}=-\frac{1820}{8019}b^2\epsilon_{abc}\xi_c,\qquad
 (S_p)_{a,a}=\frac{455}{8019}b^2\xi_a .
\]
Here the subscript \(a,a\) in the last expression denotes the acceleration block and its \(a\)-th coordinate. The replay checks all columns on the third spatial axis and on the two cyclically related axes. Rotation covariance and homogeneity prove the identity at every \(\xi\), including zero. In particular the division of the full characteristic equation by the fast factor uses polynomial multipliers in the original constraints. It requires no spatial inversion.

## The equation for the difference

Use the frame \(D_\alpha=e^{(1)}_\alpha\) of the first solution. Write \(W\) for the difference of the frame coefficients, connection variables and first-order matter variables in the prescribed common coordinates and frame labels. The original first-order evolution is \(D_0 W=\mathcal P(D_{\rm sp})W+B(x)W\) and the curvature constraints yield \(\mathcal L(D_{\rm sp})W=G(x)W\), for smooth coefficients \(B,G\). The matrix \(\mathcal P\) has a transport frame block, the displayed connection block, and the symmetric-hyperbolic matter block. The symbol \(\mathcal L\) acts on the connection block. To obtain these equations, a difference of directional derivatives applied to the second solution is \((e^{(1)}_\alpha-e^{(2)}_\alpha)^\mu\partial_\mu U^{(2)}\), which is zeroth order in \(W\). The remaining frame connection and matter terms are algebraic in the first-order variables. The equal prescribed gauges supply the same functions and their derivatives for both systems.

Set
\[
 F(\tau,\xi)=\tau\prod_{s^2\in\{1,\,1/2,\,3/11,\,1/4,\,3/4\}}
                          (\tau^2-s^2|\xi|^2).
\]
The connection identity extends to \(F(\mathcal P(\xi),\xi)=\mathcal S(\xi)\mathcal L(\xi)\) by multiplying by the two extra matter factors. The frame block is killed by the transport factor. In the matter block, the spatial components transverse to \(\xi\) have zero speed, and the two longitudinal field pairs have squared speeds \(1/4,3/4\). These facts give the same identity on the full block system. The mass term is lower order.

The polynomial matrix \(F(\tau,\xi)I-F(\mathcal P(\xi),\xi)\) is right divisible by \(\tau I-\mathcal P(\xi)\). Lift that quotient and \(\mathcal S\) to local differential operators in the first frame in any fixed ordering. Matching principal symbols gives a differential identity modulo operators of order at most ten. In particular, substituting the zeroth-order remainders \(BW,GW\) from the difference equations puts every term other than the common scalar principal part at order at most ten. Derivatives of the frame coefficients and commuting frame derivatives enter at these lower orders. Thus \(W\) satisfies a linear differential system of order eleven whose principal symbol is \(F\) times the identity. The coefficients depend on the supplied smooth solutions.

## Domain of dependence

In the first frame the outer quadratic factor has the metric light cone. Every other quadratic cone lies inside it in tangent space. A metric-timelike conormal is hyperbolic for all factors. Along a line in that time direction with nonzero transverse covector, each quadratic has simple real roots, and distinct factors cannot share a root, since a nonzero covector cannot satisfy two distinct wave-cone equations or a wave-cone equation and \(\tau=0\). The scalar principal polynomial is strictly hyperbolic in each such slicing. For the vector system, each separated root is semisimple with constant multiplicity in the usual first-order pseudodifferential reduction of the common scalar principal part. The local Cauchy uniqueness estimate sums the scalar strict-hyperbolic estimates over components, absorbing the matrix lower-order terms.

The original first-order equation determines all normal derivatives through order ten by local differentiation of the given first-order initial data. They vanish for \(W\) on the region of agreement. Apply the smooth differential-system domain-of-determinacy theorem with this scalar principal symbol. Its forward propagation cone is the dual of the time cone whose outer boundary is set by the unit-speed tensor factor, so it is the metric causal cone of the first solution. On a local slab use the theorem on relatively compact backward causal regions, or its spacelike deformation form. Interchanging the solutions gives the same conclusion using the second metric. [Joly, Métivier and Rauch, Theorem 0.2](https://www.numdam.org/item/SEDP_2004-2005____A5_0.pdf)

The result compares supplied smooth constrained solutions in the specified common gauges. The regularity threshold for this higher-order elimination and the interacting quantum continuum are separate problems.
