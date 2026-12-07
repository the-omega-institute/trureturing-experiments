# A regular multispeed free state on the flat periodic mediator vacuum

A flat periodic finite Einstein–æther mediator model admits a regular quasifree state on its full linear physical algebra, including homogeneous shape modes. Its ultraviolet wavefront relation follows the distinct positive bare propagation speeds. Unstable or free infrared modes affect its time dependence through smooth kernels. [Periodic state threshold](https://github.com/the-omega-institute/trureturing-experiments/pull/1740) · [Signed physical Peierls form](https://github.com/the-omega-institute/trureturing-experiments/pull/1726) · [Research issue #1746](https://github.com/the-omega-institute/trureturing-experiments/issues/1746)

## The full free algebra

Take the marked flat \(I\times\mathbb T^3\) vacuum with \(c_{13}=0\), \(0<\alpha=c_{14}<2\), \(c_2>0\), finitely many positive mediator masses, and all bare physical speeds positive. For metric causal support assume all bare non-tensor speeds are strictly submetric. Use the space of solutions of the linearized covariant action modulo infinitesimal periodic diffeomorphisms, with its linear symplectic form. The nonlinear Taub conditions concern which classical solutions of the linearized equations are tangents to exact solutions.

For nonzero wave vectors use the scalar, transverse and tensor reduction of the quadratic Hamiltonian. The tensor and transverse Hamiltonians are positive. The scalar Hamiltonian is positive at sufficiently large spatial momentum because \(\sum_j\beta_j^2/(M_j^2+c_j^2K^2)\) tends to zero as \(K\) tends to infinity. Thus any critical or unstable nonzero modes contribute a finite-dimensional real symplectic sector on a fixed torus. The scalar kinetic matrix is positive and invertible even for negative stiffness, so the time evolution is a smooth linear Hamiltonian flow for these modes.

At \(k=0\), homogeneous periodic diffeomorphisms remove linearized lapse and shift. The homogeneous spatial metric, spatial covector component of the æther, and spatial mediators are invariant at this order. In the lapse and shift gauge the Einstein and expansion terms give the five shape kinetic squares and the negative trace kinetic square. The æther acceleration supplies a positive kinetic matrix on the three spatial æther components since \(\alpha>0\), and each mediator has a positive kinetic matrix. For each spatial polarization, with the volume normalization included in the coordinates, the acceleration coupling gives the canonical energy
\[
H_{\rm pol}=\tfrac12(p_A-\beta^T X)^2+\tfrac12|p_X|^2+\tfrac12 X^T\operatorname{diag}(M_j^2)X .
\]
There are three copies of this form and six metric pairs. In particular the quadratic homogeneous kinetic form is invertible, so the homogeneous mode also has a finite-dimensional canonical phase space. [Homogeneous shape sector](https://github.com/the-omega-institute/trureturing-experiments/pull/1728) · [Volume contribution](https://github.com/the-omega-institute/trureturing-experiments/pull/1731)

In the finite-dimensional low-mode sector, a Gaussian covariance on canonical data at any chosen time gives a pure regular state. For the kernel of two different times, propagate its two arguments independently by the actual symplectic evolutions. The covariance is positive, its antisymmetrization is the exact canonical commutator, and each spatial profile and each finite-time evolution matrix is smooth. The full covariance is the sum of this low contribution and the stationary positive-frequency high-mode covariance, with both pieces paired by the original symplectic form. Smooth tests have rapidly decreasing Fourier coefficients. The polynomially bounded covariance and compatible complex structure give a regular pure quasifree state on the full linear algebra. Homogeneous shapes preclude its regular time-translation invariance even when all nonzero modes are stable.

## Clusters with the same limiting speed

Let \(K=|k|\) and \(n=k/K\). In a smooth local polarization frame over the sphere of directions, scale canonical mode data by \(q\mapsto\sqrt K q\), \(p\mapsto p/\sqrt K\). Write the Hamiltonian in these variables as \(H(K,n)=K H_*(1/K,n)\). The reduced action gives \(H_*(r,n)\) analytic in \(r\) near zero, smooth in \(n\), with limit \(\operatorname{diag}(C(n)^2,I)\), where \(C\) contains the positive bare speeds. The mass block is order \(r^2\), and the transverse velocity mixing and scalar one-spatial-derivative mixing contribute at order \(r\). Put \(B_*(r,n)=H_*^{1/2}JH_*^{1/2}\), a skew-adjoint matrix, and let \(T(r,n)=iB_*(r,n)\), which is Hermitian. Its positive eigenvalues correspond to the negative imaginary eigenvalues of the evolution generator.

Separate the finitely many distinct positive limiting eigenvalues \(c\) of \(T(0,n)\) by circles in the resolvent set. The associated Riesz projections are smooth in \(n\) and analytic in \(r\). Group all eigenvalues near one \(c\) into a single cluster, using no eigenvector choices within it. For a complete set of positive and negative clusters near \(r=0\), let \(P_j(r)\) be the projections and \(L=\sum_j P_j(r)P_j(0)\). Near zero \(L\) is invertible. Its unitary polar factor \(U=L(L^*L)^{-1/2}\) intertwines every \(P_j(0)\) with \(P_j(r)\), since \(L^*L\) commutes with the initial projections. In that basis the positive cluster of the unscaled frequency \(KT(r,n)\) has the form
\[
cK I+R_c(r,n)
\]
where \(R_c\) is smooth at \(r=0\). Indeed the conjugated analytic cluster equals \(cI\) at zero, so subtracting \(cI\) and dividing by \(r\) produces an analytic remainder. [Kato, analytic spectral projections](https://link.springer.com/book/10.1007/978-3-642-66282-9)

The high-mode configuration two-point function on this cluster is therefore the Fourier series with phase \(k\cdot(x-y)-cK(t-t')\) and matrix amplitude of classical order \(-1\). The order-zero factor from \(\exp(-i(t-t')R_c(r,n))\) is smooth in \(t,t',r,n\) on compact time intervals. At \(r=0\), extraction of the scaled configuration part maps the positive-frequency cluster isomorphically to the \(c\)-speed configuration subspace. The map \(D_c(n)\) including the leading oscillator normalization has \(D_c D_c^*=(2c)^{-1}\Pi_c^{\rm conf}(n)\), where \(\Pi_c^{\rm conf}\) is the projection onto that configuration subspace. The leading matrix at order \(-1\) is
\[
D_c(n)\exp(-i(t-t')R_c(0,n))D_c(n)^* .
\]
It is invertible on that subspace. For example, one transverse mediator with the same bare speed as the transverse æther mode has asymptotic frequencies \(cK+eta/2+O(K^{-1})\) and \(cK-eta/2+O(K^{-1})\) when \(eta>0\). These distinct order-one shifts leave a nontrivial matrix evolution in the leading coefficient of the single common cone.

## Wavefront and causal support

With a smooth ultraviolet cutoff, periodize the corresponding Euclidean oscillatory integral in \(x-y\). This periodization equals the spatial Fourier series by Poisson summation. On any compact time region only finitely many torus image vectors can be stationary for the phase. The large image displacements have nonstationary phase and give a smooth, locally rapidly convergent sum by integration by parts in the spatial frequency. For each speed, the remaining oscillatory integrals have covector relations given by
\[
x-y=c(t-t')\,n \pmod{\text{period lattice}},\qquad
(\xi_t,\xi_x)=(-cK,Kn),\qquad
(\xi_{t'},\xi_y)=-(\xi_t,\xi_x),\qquad K>0 .
\]
On this relation a configuration component has nonzero principal amplitude in each conic chart, because the leading matrix on the \(c\)-speed subspace is invertible. Other images of the same cluster can meet the same pair of spacetime points, but at fixed covectors and times the stationary image vector is fixed. Different speeds have distinct time covectors at nonzero spatial frequency. Thus there is no cancellation of the displayed wavefront directions. The full reduced configuration tuple has exactly the union of these positive-frequency relations. [Hörmander, Fourier integral operators](https://doi.org/10.1007/BF02392052)

For local invariant linear fields, reconstruct the spacetime components from the reduced solution and take the required derivatives. In the flat vacuum this applies classical spatial multipliers and finitely many time derivatives to the same high-frequency symbols and phases, so these observables have wavefront contained in the union. An individual field can lose branches. One full tuple of local linear invariants retains all the branches. Take the spatial mediator perturbations, the spatial exterior derivative of the covariant æther perturbation, and the spatially projected contraction \(\mathcal R_{ij}=\sum_a R^{(1)}_{aiaj}\) in the background æther frame. The mediator and curvature backgrounds vanish, and the covariant æther gauge variation is a spatial gradient. These three entries are invariant under infinitesimal diffeomorphisms.

In spatial Fourier gauge the spatial metric perturbation is \(2\psi\,\delta_{ij}+h^{\rm TT}_{ij}\), so the linear curvature contraction is
\[
\mathcal R_{ij}=-\partial_i\partial_j\psi-\delta_{ij}\Delta\psi-\tfrac12\Delta h^{\rm TT}_{ij}.
\]
The trace recovers \(\psi\) by division by \(-4\Delta\) and the transverse trace-free projection recovers \(h^{\rm TT}\) by division by \(-\Delta/2\). The divergence of the spatial æther curl is \(\Delta u_j^{\rm T}\), which recovers the transverse æther configuration. The mediator components supply both their longitudinal and transverse parts. These spatial inverses are classical multipliers for nonzero \(k\). On the displayed wavefront relations the spatial covector is always nonzero, so applying the inverses in conic charts recovers the reduced tuple without adding wavefront there. The two-point function of this full local invariant tuple therefore has exactly the same union of relations.

The smooth low-mode contribution changes no wavefront directions. It restores the full physical commutator, whose metric causal support follows from the invariant Peierls argument. Projecting an arbitrary local test to its mean-free part may change causal support, since that projection depends on the whole spatial slice.

The proof uses constant flat model coefficients. Constructing a corresponding state for the full coupled system on the inhomogeneous scalar-label solution and constructing interacting relational products remain open.

## Replay

The replay checks the two equal-bare-speed transverse frequency shifts, the leading configuration oscillator normalization, exact symplectic Gaussian propagation in a finite unstable pair, and spatial curvature and curl recovery of a rational configuration. The wavefront equality follows from the cluster and oscillatory integral argument.

~~~text
python3 ch39-flat-multicone.py
~~~
