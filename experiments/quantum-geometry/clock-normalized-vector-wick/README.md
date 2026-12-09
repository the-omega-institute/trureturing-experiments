# Both transverse marked Wick polarizations at one epoch

Use the local material volume as a relational clock on the expanding homogeneous marked reference. The strain at fixed clock has two canonical transverse components when paired with the Kelvin vorticity. The exact bracket has rank two at every nonzero spatial covector. A balanced Gaussian realizes a mixed vector Wick density tested on the full three-torus. For nonnegative spatial tests its cutoffs converge in strong resolvent sense, and disjoint supports give commuting spectral measures. [Research issue #1919](https://github.com/the-omega-institute/trureturing-experiments/issues/1919) · [One-component LRS construction](https://github.com/the-omega-institute/trureturing-experiments/tree/c77a52449433cb9cce23b1b75d3b7ec8d0ea751a/experiments/quantum-geometry/three-dimensional-marked-wick)

## Material volume as a clock

Use the same smooth marked gravitating reference with positive density, \(\bar Z^i=x^i\), comoving proper time and homogeneous spatial metric \(\bar\gamma(t)\). Let \(v=\sqrt{\det\bar\gamma}\) and \(\Theta=\partial_t\log v>0\) on the chosen slab. The strain \(B^{ij}=g^{-1}(dZ^i,dZ^j)\) is positive definite near the comoving data. The scalar clock \(\chi=\tfrac12\log\det B\) has background derivative \(-\Theta\). Its variations under volume-preserving target relabeling vanish because \(\det B\) transforms by the squared Jacobian determinant. At fixed material positions and one fixed value of \(\chi\), the strain variation is
\[
 S^{ij}=\delta B^{ij}+\frac{\dot{\bar\gamma}^{ij}}{2\Theta}C,
 \qquad C=\sum_{k,l}\bar\gamma_{kl}\delta B^{kl}.
\]
Indeed \(\delta\chi=C/2\), while the background time derivative of \(B^{ij}\) is \(\dot{\bar\gamma}^{ij}\). The position shift from varying the material coordinates has no term on a spatially homogeneous background.

Under an infinitesimal spacetime diffeomorphism the temporal gauge term in \(\delta B^{ij}\) is \(\xi^0\dot{\bar\gamma}^{ij}\), and the corresponding term in \(C\) is \(-2\Theta\xi^0\). They cancel in \(S\). A volume-preserving infinitesimal material relabeling \(\eta\) gives \(C=2\partial_i\eta^i=0\) in its variation. Hence the charge action on \(S\) agrees with its action on the original strain. The correction uses scalar and tensor configurations on the Cauchy slice. Its cancellation is valid for any homogeneous positive spatial metric on the stated expanding branch.

## The rank-two canonical pairing

Use coordinate Haar measure on \(\mathbb T^3\) and the Euclidean alternating tensor of the fixed lattice coordinates to define the curl. This fixes the divergence-free test subspace and the normalization of the vector readouts. Define
\[
 A=-\operatorname{curl}(\operatorname{div}S),\qquad
 V=-D_0^{-1}\operatorname{curl}\delta\Pi,\qquad
 (\operatorname{div}S)^i=\partial_j S^{ij}.
\]
The vector \(V\) is the coordinate curl version of the transported Kelvin two-form. Since curl is self-adjoint in the coordinate pairing, its test \(V(g)\) is the linear charge for \(\eta=-\operatorname{curl}g/D_0\). This vector has zero divergence. The strain variation under its charge is
\(\delta_\eta S^{ij}=\bar\gamma^{j\ell}\partial_\ell\eta^i+\bar\gamma^{i\ell}\partial_\ell\eta^j\).
Its divergence is \(\Delta_\gamma\eta^i\), with \(\Delta_\gamma=\bar\gamma^{j\ell}\partial_j\partial_\ell\). Therefore the mixed commutator is
\[
 [A(f),V(g)]=-i\langle f,Pg\rangle,\qquad
 P=D_0^{-1}(-\Delta_\gamma)\operatorname{curl}\operatorname{curl}.
\]
The two strain readings commute because they are gauge-invariant linear configuration functionals on the same Cauchy slice. Their zero canonical brackets descend to the linear constraint quotient. Vorticity charges commute at the zero material-momentum background. The Cauchy Green pairing identifies these brackets with the Peierls response to the corresponding compact invariant sources obtained by a time step. [Canonical charge and Peierls response](https://github.com/the-omega-institute/trureturing-experiments/tree/28a4ae8d03f9c4996f9ec965cdb4b3d04a2c314e/experiments/quantum-geometry/gravitating-vorticity)

At \(k\ne0\) the symbol is
\[
 p(k)\Pi_T(k),\qquad
 p(k)=D_0^{-1}|k|_\gamma^2|k|^2,\qquad
 \Pi_T(k)=I-\frac{k k^{\mathsf T}}{|k|^2}.
\]
Both fields are divergence-free and have zero mean. Every nonzero covector carries the two transverse real canonical polarizations. The \(z\) component on the LRS reference reproduces the earlier gauge-cancelled component because the trace correction drops out of its curl–divergence contraction.

## Balanced state and vector operator

Let \(H_T\) be the complex mean-zero divergence-free subspace of \(L^2(\mathbb T^3;\mathbb C^3)\), with real structure inherited from position coordinates. On every mode take the balanced Gaussian with covariance \(p(k)I/2\) in each of the two transverse strain and vorticity marginals and zero symmetric cross covariance. The canonical planes split off from the full smooth marked linear phase space. The readouts, their symplectic duals and their projections have polynomial Fourier bounds, since they are finite-order Cauchy expressions and \(p(k)\) grows as \(|k|^4\). The bounded projection \(\Pi_T(k)\) can be used directly, and one may choose frames separately on the real mode pairs. Combining the balanced state with the restriction of the regular marked state to the complement gives a regular Gaussian with distributional covariances. [Full marked linear Cauchy state](https://github.com/the-omega-institute/trureturing-experiments/tree/7c568d0885a6857bc942c826c4b3f68965918439/experiments/quantum-geometry/marked-horizontal-state)

Form \(\psi=(A-iV)/\sqrt2\). Its annihilation law on \(H_T\) has Fourier multiplier \(P^{1/2}\). The equal-weight sum of the centered squared vector norms cancels creation and annihilation pairs, giving the cutoff mixed operator \(2d\Gamma(P_NP^{1/2}M_fP^{1/2}P_N)\) for smooth real \(f\). Here \(P_N\) is the spatial Fourier projection on \(H_T\), and \(M_f\) acts by scalar multiplication in the ambient vector space. Smooth finite-particle vectors give convergence of the cutoff action. For the spatial constant test, the minimum of the sum of the two separate Wick variances over regular positive quasifree states is \(2\sum_{k\ne0,\ |k_j|\le N}p(k)^2\). The mode uncertainty gives the lower bound and the balanced Gaussian attains it, with the factor two from the polarization rank. The sum grows at order \(N^{11}\) for cubical cutoffs.

## Spatial spectral locality

Factor \(P=T^*T\) with \(T=D_0^{-1/2}\nabla_\gamma\operatorname{curl}\), where \(\nabla_\gamma=\bar\gamma^{-1/2}\partial\) acts on each coordinate component of the curl. It maps vectors to nine-component fields by a second-order differential operator. On \(H_T\), its Fourier polar isometry \(U\) maps onto the common subspace \({\cal K}=(\ker T^*)^\perp\). For nonnegative \(f\), close the weighted derivative \(\sqrt f\,T^*\) on smooth nine-component fields. It is closable since its adjoint is defined on compact smooth vector tests in \(f>0\) and on arbitrary \(L^2\) tests in \(f=0\). The associated nonnegative operator \(L_f\) is the Friedrichs realization of \(T M_f T^*\). Every member of \(\ker T^*\) has zero energy by Fourier truncation of its zero weighted derivative. Projection onto \({\cal K}\) is a bounded Fourier multiplier preserving the smooth core. The identity \(T^*U=P^{1/2}\) therefore transfers the restricted closed form to the scalar-multiplied vector density on \(H_T\).

For disjoint spatial supports, neighborhoods of the two supports reduce the full nine-component closed forms. Smooth cutoffs equal to one near the support act identically on the weighted derivatives there. Exterior functions can be mollified away from the support to put them in the form kernel. This gives commuting spectral measures on the full space, then on their common reducing subspace \({\cal K}\). The polar isometry and second quantization give strong spectral commutation of the mixed densities. Fourier cutoff form convergence follows by the weakly closed graph and smooth \(H^2\) recovery, with strong resolvent convergence on \(H_T\) and on Fock space as in the one-component construction. These are spatial observables at one material volume epoch. Their unequal-time dynamics and the nonlinear interacting algebra remain open. [One-component spatial form and cutoff argument](https://github.com/the-omega-institute/trureturing-experiments/tree/c77a52449433cb9cce23b1b75d3b7ec8d0ea751a/experiments/quantum-geometry/three-dimensional-marked-wick)

## Replay

The standard-library replay verifies gauge cancellation with three distinct metric rates, the exact rank-two bracket matrix, and the differential factorization on representative lattice covectors.

~~~sh
python3 -B ch39-clock-normalized-vector-wick.py
~~~
