# A conserved scalar source on the staggered gravity lattice

The staggered-midpoint lattice supports a local symmetric point-split stress for a free scalar. Its conservation is exact and uses the same midpoint difference as linearized gravity. At strict CFL the massless stress has zero null coefficients away from the ordinary zero mode. In open space the corresponding Cauchy constraint has one total energy charge, with a Coulomb tail when that charge is nonzero. [Research issue #1388](https://github.com/the-omega-institute/trureturing-experiments/issues/1388) · [Staggered linearized gravity complex](https://utensil.github.io/forest/fdip-01G6/) · [Centered point-split source](../scalar-spin2-source/README.md)

## Field locations and exact conservation

Use Minkowski signature \((-+++)\) and spacings \(a_0=\tau>0,a_i>0\). Field locations are indexed by which axes have a half-spacing shift. The derivative
\[
 \delta_\mu f(x)=\frac{f(x+a_\mu e_\mu/2)-f(x-a_\mu e_\mu/2)}{a_\mu}
\]
toggles that half shift along axis \(\mu\). These differences commute, have negative adjoints under summation, and \(\delta_\mu^2\) is the ordinary nearest-neighbor second difference of step \(a_\mu\). The diagonal symmetric tensor components live at vertices and an off-diagonal \(\mu\nu\) component has the two indicated half shifts. The divergence at index \(\nu\) lives on the \(\nu\)-edge grid. The scalar \(\phi\) lives at vertices and obeys \(\Box\phi=m^2\phi\) for \(\Box=\delta^\mu\delta_\mu\). It may be real or finite Hermitian matrix valued.

For the symmetric bilocal product \(F(x,y)=\phi(x)\circ\phi(y)\), use the opposite half shift difference \(B_\mu\) with denominator \(2a_\mu\) and the simultaneous half shift difference \(A_\mu\) with denominator \(a_\mu\). Both toggle the half location in the two arguments. Multiplying the shifts gives
\[
 A_\mu B_\mu F=\tfrac12\bigl((\delta_\mu^x)^2-(\delta_\mu^y)^2\bigr)F.
\]
Take \(T_{\mu\nu}=-\operatorname{diag}B_\mu B_\nu F+
(\delta_\mu\delta_\nu-\eta_{\mu\nu}\Box)\operatorname{diag}F/4\), where diagonal restriction uses the component's indicated location. The improvement has zero divergence by commutation. The divergence of the bilocal term is \(-\operatorname{diag}B_\nu(\Box_x-\Box_y)F/2=0\) because both scalar factors have the same mass equation. Thus \(T\) is symmetric and conserved. Summation by parts gives an invariant pairing with the ordinary staggered displacement gauge shift of the metric. This is an explicit source for the staggered operator, using the existing flat linearized stencil.

## Null response and the total energy

Use angular Fourier momenta \(p,q\) at vertices and carry the corresponding half-grid phase for each component. With \(r=p+q\) before reducing angles modulo \(2\pi\), the stress kernel is
\[
 B_\mu(p,q)B_\nu(p,q)-\tfrac14(R_\mu R_\nu-\eta_{\mu\nu}R^2),
 \quad B_\mu(p,q)=\frac{\sin((p_\mu-q_\mu)/2)}{a_\mu},\quad
 R_\mu=\frac{2\sin(r_\mu/2)}{a_\mu}.
\]
Changes of representatives only give the corresponding signs on the staggered components. The massless shell is the centered shell in the half-angles. For strict \(\sum_i(\tau/a_i)^2<1\), the strict three-wave compatibility identity gives a zero centered covector whenever both inputs and their sum obey this shell. Here zero covector means angle zero modulo \(2\pi\) in every coordinate. Thus if the output is nonzero and null, one input is zero modulo \(2\pi\), and \(B=\pm R/2\), so the entire null stress coefficient vanishes. On a periodic spacetime grid the staggered spin-two symbol is the usual flat algebraic operator on \(R\). Consequently every nonzero mode of this strict massless conserved source has a periodic metric preimage. Its only possible obstruction is the total zero mode. [Massless triad identity](../scalar-spin2-cfl/README.md) · [Periodic spin-two image calculation](../periodic-spin2-source/README.md)

On an open spatial lattice the exact expression at vertices is
\[
 T_{00}(n,x)=
 \frac{\phi(n,x)^2-\phi(n+1,x)\circ\phi(n-1,x)}{2\tau^2}
 +\frac14\sum_i\delta_i^2\bigl(\phi(n,\cdot)^2\bigr)(x).
\]
Summation across space cancels the last term. On a fixed state and square-summable slices, the same two-slice quadratic form as in the centered energy calculation is conserved, with the staggered dispersion
\(\cos\theta=1-2[\tau^2m^2/4+\sum_i(\tau/a_i)^2\sin^2(k_i/2)]\) and overall coefficient \(1/(2\tau^2)\). Conservation now holds between adjacent integer slices. The spatial first-difference summation crosses the whole connected vertex grid, giving one energy charge. A real scalar with a unit impulse on slice zero and zero on slice one, with \(\tau=1,a_i=2,m=0\), has exact total \(1/2\) in counting units on every slice.

## Open Cauchy data with one charge

For a supplied symmetric conserved stress of finite spatial support at each of its time locations, let \(L=-\sum_i\delta_i^2\) be the nearest-neighbor positive Laplacian. The trace-reversed variables satisfy \(C_\nu=\delta^\mu H_{\mu\nu}\) and \(E(H)=-\Box H+\delta C+(\delta C)^{\rm T}-\eta\,\delta^\rho C_\rho\). Use the decaying Poisson inverse on the relevant spatial shift of the connected grid. Set \(P=L^{-1}T_{00}(0)\), and start \(H_{00}(0)=H_{00}(1)=P\). Start \(H_{0i}(-1/2)=H_{0i}(1/2)=0\). For the spatial tensor set \(H_{ij}(0)=0\) and \(H_{ij}(1)=\mathcal S(\tau T_{0\cdot}(1/2))_{ij}\), with
\[
 \mathcal S(q)_{ij}=-\delta_i L^{-1}q_j-\delta_j L^{-1}q_i
                   +\delta_{ij}^{\rm Kr}\sum_\ell\delta_\ell L^{-1}q_\ell .
\]
Each term has the proper half-shift location, and its spatial divergence is \(q\).

Solve \(-\Box H=T\) forward and backward by the step-one recurrence on each component's own time grid. It gives \(H_{00}(-1)=P\) and \(H_{0i}(3/2)=\tau^2T_{0i}(1/2)\). Thus \(C_0\) vanishes at times \(-1/2,1/2\), and \(C_i\) at times \(0,1\). By conservation \(C\) obeys the homogeneous wave recurrence, so all divergences vanish and \(E(H)=T\) on every slice. The decaying potential has one spatial charge. As in the centered Cauchy construction, \(H_{00}\) equals \(P\) plus a compact correction at each fixed time, \(H_{0i}\) is compact, and \(H_{ij}=O(|x|^{-2})\). A solution square-summable in space exists at every time when the total \(T_{00}\) vanishes. A nonzero total rules it out in every gauge, by testing the reduced \(00\) equation \(T_{00}=LH_{00}+\sum_{i,j}\delta_i\delta_jH_{ij}\) against a cutoff annulus as in the centered case, here with the constant charge character. This includes the \(1/r\) tail scale. [Open centered Cauchy construction and annulus estimate](../open-cauchy-constraint/README.md)

The staggered placements remove the additional conserved spatial charges of the collocated centered stencil. The model still supplies the free scalar and gravity coupling. Joint nonlinear evolution remains open.

## Exact replay

The replay evolves a compact free scalar trajectory on the open vertex grid. It evaluates the bilocal products at their actual staggered locations, checks every divergence component on the finite support of the selected time slices, and verifies the single conserved total energy. For the same charged source the replay also propagates the compact variable K = L H and checks the gauge divergence and 47 component wave equations on both time grids.

~~~sh
python3 experiments/quantum-geometry/staggered-point-split-source/ch39-staggered-point-split-source.py
~~~
