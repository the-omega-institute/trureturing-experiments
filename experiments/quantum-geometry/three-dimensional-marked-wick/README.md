# A marked Wick density with three-dimensional spatial support

At a fixed relational epoch of the marked homogeneous curved LRS torus, a differentiated material strain and the axial vorticity component form a canonical readout on all modes with nonzero momentum in the plane of the two equal scale factors. Their balanced Gaussian gives a mixed Wick density for smooth tests on the full three-torus. Nonnegative tests have nonnegative self-adjoint realizations with strongly commuting spectral projections for disjoint spatial supports. The Fourier cutoffs converge in strong resolvent sense. [Research issue #1913](https://github.com/the-omega-institute/trureturing-experiments/issues/1913) · [Marked linear state and charges](https://github.com/the-omega-institute/trureturing-experiments/tree/7c568d0885a6857bc942c826c4b3f68965918439/experiments/quantum-geometry/marked-horizontal-state)

## A gauge-invariant strain at one epoch

Use the same expanding positive-density homogeneous marked background, with material coordinates \(Z^i=x^i\) and inverse spatial metric \(\bar\gamma^{ij}=\operatorname{diag}(a^{-2},a^{-2},b^{-2})\) on the chosen slice. Let \(B^{ij}=g^{-1}(dZ^i,dZ^j)\). Indices on \(B\) label material components, so each component is a spacetime scalar. Put \(J\partial=(-\partial_y,\partial_x,0)\), \(\Delta_\perp=\partial_x^2+\partial_y^2\), and \(\Delta_\gamma=\sum_j\bar\gamma^{jj}\partial_j^2\). Define the linear fields
\[
 A=-\sum_{i,j}(J\partial)_i\partial_j\,\delta B^{ij},\qquad
 V=\delta\Omega_{12}=-D_0^{-1}(\partial_x\delta\Pi_2-\partial_y\delta\Pi_1).
\]
Here \(D_0\) is the conserved coordinate particle density in the chosen normalization, and \(\Omega=d(\mathfrak h U^\flat)\) is the Kelvin vorticity. Test both with normalized coordinate Haar measure. The time-gauge contribution to \(\delta B^{ij}\) is \(\xi^0\partial_t\bar\gamma^{ij}\). Its contraction in \(A\) is proportional to \((\dot{\bar\gamma}^{22}-\dot{\bar\gamma}^{11})\partial_x\partial_y\xi^0=0\). This also kills the correction from changing the coordinate time of the fixed relational epoch. The homogeneous background removes the spatial Lie term. Thus the displayed strain descends to the gauge-invariant linear Cauchy algebra. [Marked strain and Kelvin vorticity](https://github.com/the-omega-institute/trureturing-experiments/tree/28a4ae8d03f9c4996f9ec965cdb4b3d04a2c314e/experiments/quantum-geometry/gravitating-vorticity)

At the fixed slice the strain uses only metric and material configurations. In the Legendre chart its ambient canonical bracket with another such strain vanishes. Its symplectic dual is tangent to the linear constraint kernel because it annihilates the infinitesimal gauge directions, so this bracket descends to the physical quotient. The linear vorticity charges commute at the zero label-momentum background. Equivalently one may use the Peierls response by multiplying the smooth Hamiltonian solution of a fixed-slice readout by a time step and applying the Hessian. This gives a compact Ward-invariant source, with retarded and advanced responses differing by the Hamiltonian solution. The Cauchy Green pairing gives its reduced bracket.

For a smooth test \(g\), the reading \(V(g)\) is the variation of the relabeling charge with generator \(\eta=(J\partial)g/D_0\). This vector field has zero material divergence. The variation of \(B^{ij}\) under the charge is \(\bar\gamma^{j\ell}\partial_\ell\eta^i+\bar\gamma^{i\ell}\partial_\ell\eta^j\). The term containing the divergence of \(\eta\) drops out after the derivatives in \(A\), and the other gives \(-D_0^{-1}\Delta_\gamma\Delta_\perp g\). Thus in units \(\hbar=1\),
\[
 [A(f),V(g)]=-i\langle f,Pg\rangle,\qquad
 P=D_0^{-1}\Delta_\gamma\Delta_\perp .
\]
Both readouts vanish when \(k_x=k_y=0\). On the remaining modes the positive bracket magnitude is
\[
 p(k)=D_0^{-1}\bigl(a^{-2}(k_x^2+k_y^2)+b^{-2}k_z^2\bigr)(k_x^2+k_y^2).
\]
This construction uses one transverse material polarization at a fixed epoch.

## The balanced density

Let \(H_{\rm act}\) be the scalar \(L^2\) space of Fourier modes with \(k_x^2+k_y^2>0\). Use both real phases of each pair of opposite nonzero wave vectors. The centered Gaussian with both variances \(p(k)/2\) and vanishing symmetric cross covariance realizes the bracket there. On every active mode the normalized strain and vorticity give a nondegenerate canonical plane. Their Cauchy linear functionals and their symplectic duals have polynomial Fourier bounds, as do the resulting modewise projections. Indeed the readouts are finite-order differential expressions of smooth Cauchy fields and dividing by \(\sqrt{p(k)}\) on the active lattice costs at most a bounded factor. The physical canonical frames have polynomial changes of scale. This splits the smooth physical phase space into the selected modes and their smooth symplectic complement. Choose the stated product Gaussian on the selected planes and the restriction of the constructed marked state on the complement. The product is regular and gives distributional covariances on the full smooth linear algebra.

The annihilation field of the pair is \(\psi=(A-iV)/\sqrt2\), with Fourier coefficient \(\sqrt{p(k)}a_k\). Equal-weight Wick squares cancel their pair creation and annihilation terms at each finite cutoff. For smooth real \(f\) their cutoff sum on the chosen Fock factor is
\[
 2\,d\Gamma(P_N P^{1/2}M_fP^{1/2}P_N),
\]
where \(P_N\) is the cubical Fourier projection on active modes. Its action converges on smooth finite-particle vectors by Fourier convergence in high Sobolev norms. At \(f=1\) the two separate square variances have sharp sum \(\sum_{|k_i|\le N}p(k)^2\) in the balanced Gaussian and lower bound by that sum in every positive regular quasifree state. This follows from the finite covariance bound with the modewise uncertainty products. The sum grows as \(N^{11}\int_{[-1,1]^3}p(\xi)^2\,d^3\xi\) by homogeneity and a Riemann sum. [Finite covariance and separate square estimate](https://github.com/the-omega-institute/trureturing-experiments/tree/1254df5374b8eccdf8fd89283e6e84257836db08/experiments/quantum-geometry/marked-wick-obstruction)

## Differential realization and spatial locality

The scalar square root \(P^{1/2}\) is a Fourier multiplier. Factor \(P=T^*T\) with the rectangular constant-coefficient differential operator
\[
 (Tu)_{ij}=D_0^{-1/2}\sqrt{\bar\gamma^{jj}}\ \partial_i\partial_j u,
 \qquad i=1,2,\quad j=1,2,3.
\]
On the active space the Fourier polar map \(U\) is an isometry from scalars onto \(\mathcal K=(\ker T^*)^\perp\) in the six-component \(L^2\) space. Its symbol is \(T(k)/\sqrt{p(k)}\). It maps smooth active scalars to smooth vectors in \(\mathcal K\), with \(T^*U=P^{1/2}\). The orthogonal projection onto \(\mathcal K\) is a bounded Fourier multiplier preserving smooth vectors.

For \(f\ge0\), the operator \(\sqrt f\,T^*\) on smooth six-component fields is closable. Its adjoint domain contains the scalar \(L^2\) functions supported on \(f=0\) and compact smooth functions in \(f>0\); their span is dense. Let \(L_f\) be the nonnegative operator associated with the square norm of its closure. This is the Friedrichs realization of \(T M_f T^*\) on the smooth vector domain. Every vector in \(\ker T^*\) has zero closed energy by Fourier smoothing and reduction into finite mode sums. Hence \(\mathcal K\) reduces \(L_f\). Projection onto \(\mathcal K\) and the map \(U\) identify its restricted form core with the smooth active scalars. Thus \(U^*L_f|_{\mathcal K}U\) is the Friedrichs realization of \(P^{1/2}M_fP^{1/2}\).

For disjoint closed supports choose disjoint open neighborhoods on the full three-torus. A smooth multiplier equal to one near the support and supported in its neighborhood preserves \(\sqrt f\,T^*\) on the smooth core and on the closed form domain. The difference between this smooth multiplier and the neighborhood indicator vanishes near the support. Its product with any \(L^2\) vector belongs to the form kernel by mollification within the gap. Consequently each full vector-space operator is zero off its neighborhood, and the two spectral measures commute. Their common reducing subspace \(\mathcal K\), followed by \(U\) and second quantization, gives strong spectral commutation for the mixed densities.

The cutoff forms converge by the weakly closed graph of the closed weighted derivative. A weak sequence with bounded cutoff energy has subsequential derivative limits in that graph. Lower semicontinuity gives the lower bound. Smooth form-core approximation and \(H^2\) Fourier convergence give a diagonal recovery sequence. The resulting Mosco convergence gives strong resolvent convergence on the active one-particle space, and taking finite symmetrized tensor powers of the unitary groups gives it on Fock space. This construction uses three-dimensional spatial support at a fixed epoch. The unequal-time and interacting spacetime algebra remains open. [Mosco and resolvent convergence](https://doi.org/10.4310/CAG.2003.v11.n4.a1)

## Replay

The standard-library replay checks the actual gauge term, canonical bracket symbol, differential factorization and spatial support product on a periodic grid.

~~~sh
python3 -B ch39-three-dimensional-marked-wick.py
~~~
