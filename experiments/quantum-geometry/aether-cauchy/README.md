# Symmetric-hyperbolic evolution of the directly coupled matter doublet

The dynamical timelike-vector model that gives a nonzero flat-vacuum tensor emission vertex admits a sourced symmetric-hyperbolic tetrad reduction at the same couplings. The constraints propagate for sufficiently regular compatible data on slices whose normal is sufficiently close to the æther covector. The characteristic cone of this particular reduction includes a constraint-violating branch with speed greater than the metric light speed. The constrained flat equations and the smooth nonlinear solutions in common gauges obey the metric causal bound. [Constrained flat evolution](flat-domain.md) · [Smooth nonlinear domain of dependence](curved-domain.md) [Direct emission](https://github.com/the-omega-institute/trureturing-experiments/tree/6ac785d32ee961f37c5763e5e99c12454469cd9a/experiments/quantum-geometry/aether-direct-emission) · [Research issue #1564](https://github.com/the-omega-institute/trureturing-experiments/issues/1564)

## Evolution symmetrizer

Use the conventions of Sarbach, Barausse and Preciado-López, with \(c_{13}=0\), \(\Delta=c_{14}=1/2\), \(\Gamma=c_2/\Delta=1/2\), and spin-one squared speed \(s_1^2=1/2\). In the principal part of their constraint-added equations (78)–(80), take the Hamiltonian addition parameter \(\sigma=2/9\). For the connection variables \(K_{ab},N_{ab},a_b\), a positive symmetrizer is
\[
 \lvert K\rvert^2+\lvert N\rvert^2+2\lvert a\rvert^2+
             \frac{17}{48}(\operatorname{tr}K)^2 .
\]
The frame coefficients themselves have pure time transport in the chosen gauge. For the matter state, introduce the frame values \(Z_0,Z_a\) of a coordinate one-form \(Z\) valued in the two matter species. The derivative equations are \(D_0Z_0=\sum_a C D_aZ_a\) and \(D_0Z_a=D_aZ_0\) at principal order. They have the positive symmetrizer \(\lvert Z_0\rvert^2+\sum_a Z_a^\mathsf{T}CZ_a\), plus any positive weight for the transported scalar values. The first-order matter coefficients enter metric and æther variations as algebraic sources. The tetrad connection enters the matter equation algebraically. The joint principal symbol is block diagonal, including at nonzero matter gradients. A common time conormal \(n\) can be chosen with \(n(e_0)>0\) and \(\sqrt{25/18}\,\|n_{\mathrm{sp}}\|<n(e_0)\) throughout the initial patch. [Sarbach, Barausse and Preciado-López, equations (75)–(84)](https://arxiv.org/abs/1902.05130)

The constraint argument gives the exact source terms, the torsion and scalar-gradient evolution, and the geometric constraints for the coupled equations. It derives a homogeneous subsidiary system using the Cartan identities and the sourced diffeomorphism identity. With the prescribed frame gauges and supplied constraint-satisfying data near the Minkowski frame, the first-order energy estimates establish local evolution on the constraint surface. [Constraint derivation](constraint-proof.md)

## Exact replay and propagation scope

The replay evaluates the rational \(21\times21\) connection symbol and its symmetrizer on each coordinate direction. Symmetry then holds for every spatial covector by linearity. It also checks the principal subsidiary identities on each coordinate axis. In the third coordinate direction, a connection perturbation with \(N_{12}=1,\ N_{21}=-1,\ a=0\), and \(K=\operatorname{diag}(89,89,-10)/99\) has a nonzero Hamiltonian residual. For this vector \(V\) the metric-null form \(V^\mathsf{T}H(I-P_3)V\) equals \(-64/99\). The replay also checks the polynomial \(P(P^2-I)(P^2-I/2)(P^2-3I/11)(P^2-25I/18)=0\) for \(P=P_3\). Spatial rotation gives the same spectrum in every unit direction. The negative null form requires an eigenvalue above one, so the largest speed of the reduction is \(\sqrt{25/18}\). The longitudinal principal Hamiltonian and momentum subsidiary block has the same squared speed. This separates the cone of the reduced evolution from the physical flat-vacuum cones, whose gravity and æther squared speeds are \(1,1/2,3/11\).

~~~sh
python3 ch39-aether-cauchy.py
~~~

The replay checks the finite principal matrices and the witness. The accompanying derivation supplies the nonlinear subsidiary argument. The local evolution result presumes compatible initial data. The global constraint problem and interacting quantum continuum remain open.
