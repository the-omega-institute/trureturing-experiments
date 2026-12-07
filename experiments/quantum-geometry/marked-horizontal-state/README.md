# A quasifree state with marked gravitating vorticity

The homogeneous gravitating positive-pressure reference admits a regular pure quasifree state with its material markings retained. The state's propagating part has the four positive-frequency relations of the zero-charge theory. The transverse Noether momenta give a time-independent distribution whose vorticity covariance contains both spatial orientations at zero temporal frequency. Compact invariant Peierls readouts have metric-causal commutators. [Research issue #1861](https://github.com/the-omega-institute/trureturing-experiments/issues/1861)

## The marked Fourier phase space

Work on a compact interior slab of the aligned, expanding, homogeneous Einstein–æther–mediator torus, with small positive fluid density, comoving \(U=u=\partial_t\), and marked material map \(Z^i=x^i\). Take \(p_{\rm f}=w\rho_{\rm f}\) with \(w=1/3\) and the same geometric couplings as the four-band state on the fixed-number scalar quotient. Write \(m=M_P^2\), \(v=\sqrt{\det\bar\gamma}\), \(H=\rho_{\rm f}'(n)\), \(\eta=nH\), and \(D_0=vn>0\). The material form is \(D_0\,dZ^1\wedge dZ^2\wedge dZ^3\) and its total is fixed. [Four-band state on the scalar quotient](https://github.com/the-omega-institute/trureturing-experiments/tree/741ed346dcb4b08779be9af32dbf53d39ca593ac/experiments/quantum-geometry/reduced-gravitating-state) · [Material action](https://github.com/the-omega-institute/trureturing-experiments/tree/019029860e400d18ae8fbcc5d50592b11d6d9632/experiments/quantum-geometry/material-action)

Let \(\pi=\delta Z\), let \(\ell=\delta N\) and \(B\) be the lapse and shift perturbations, and write \(v_{\rm pert}/v=1+t_h+v_2+\cdots\), with \(t_h=\frac12\operatorname{tr}_{\bar\gamma}h\). The first two corrections of the label Jacobian determinant are \(d=\partial_i\pi^i\) and \(d_2=((\operatorname{div}\pi)^2-\partial_i\pi^j\partial_j\pi^i)/2\). In ADM variables the coordinate drift is \(-(d_\Sigma Z)^{-1}\dot Z\), and the relative velocity is the drift plus shift divided by lapse. Expand the exact relation \(n_{\rm pert}=D_0\det(d_\Sigma Z)(1-|\beta|_\gamma^2)^{1/2}/v_{\rm pert}\) through quadratic order in the material density \(-N v_{\rm pert}\rho_{\rm f}(n_{\rm pert})\). Its second-degree term divided by \(v\) is
\[
 \tfrac{\eta}{2}|\dot\pi-B|_{\bar\gamma}^2
 -\tfrac{w\eta}{2}(d-t_h)^2-\eta\ell d
 +p_{\rm f}\ell t_h-\eta d_2+p_{\rm f}v_2 .
\]
The spatial integral of \(d_2\) vanishes by two periodic integrations by parts. Thus the material potential depends only on the divergence of the labels. The difference \(\dot\pi-B\) also identifies the exact shift contribution to the marked velocity form at quadratic order.

For each nonzero Fourier mode fix the longitudinal æther tilt and the metric slots with one index along the physical wave covector, using the vacuum triangular gauge. This gauge uses only geometric fields and is still complete. The linear spatial and temporal diffeomorphism maps in its eliminated directions have the same invertible triangular symbol, with the current background curvature. The full Noether identity recovers their omitted Euler rows once the retained and auxiliary rows hold. The normalized shift Hessian gains \(+\eta/m\) in every orthonormal direction. The nonzero-mode vacuum shift entries \(\rho_k^2/2,\rho_k^2/2,-c_2\rho_k^2\) are thus separated from zero at small density, where \(\rho_k=|k|_{\bar\gamma}\) is bounded below on the nonzero lattice throughout the slab. The lapse–shift inverse and reduced velocity Hessian remain uniformly regular. To see the uniform perturbation, scale lapse and shift by \(\rho_k\) and the label perturbation by \(\sqrt{\eta(t_0)}\) for a fixed initial time \(t_0\). The full normalized auxiliary block differs from the positive-lapse, invertible-shift vacuum block by a uniformly small matrix, including the small smooth background change. In the scaled label velocities the new diagonal coefficient is \(\eta(t)/\eta(t_0)\), positive and bounded away from zero. Mixed velocity and auxiliary coefficients introduced by matter are uniformly of order \(\sqrt{\eta(t_0)}\) or smaller. The prior reduced geometric velocity form has a uniform positive lower bound, so the reduced full velocity form is positive for small enough initial density. This gives an invertible Legendre map and eleven canonical pairs at every nonzero mode, eight geometric and mediator pairs and three material pairs. The Fourier matrices and their inverses have smooth symbol expansions. [Vacuum Fourier gauge, auxiliary Schur complement and kinetic estimate](https://github.com/the-omega-institute/trureturing-experiments/tree/69e0f032487f33b4971d27bfce01b52899f77b37/experiments/quantum-geometry/curved-full-state)

In the homogeneous sector the independent spatial translations shift all three constant label positions and their shift constraints set the three canonical label momenta to zero. The geometric contribution to the homogeneous shift constraint vanishes because its spatial derivatives vanish. The geometric volume time gauge is still admissible since the mean expansion is positive. The fixed-number homogeneous sector therefore has eleven pairs, five homogeneous shape, three æther and three mediator. The quotient fixes the material winding and treats coordinate translations connected to the identity as spacetime gauge.

For \(k\ne0\) split the label positions by the fixed coordinate covector \(k\), with transverse space \(\ker k\). Use dual coordinates on its momentum so the transverse momenta are the charges against divergence-free relabelings of that mode. This projection is constant in time. By material relabeling invariance the quadratic Hamiltonian is independent of the transverse positions, and hence their momenta are conserved. These momenta are spacetime gauge invariant, since the background time-gauge variation of label momentum is longitudinal and the spatial-gauge variation vanishes. On the zero transverse momentum surface, quotient by the transverse shifts. The longitudinal pairs then identify with the scalar potential and its momentum variations through
\[
 \delta\Pi_i=-D_0\partial_i\delta\phi,\qquad
 \delta P_\phi=-D_0\operatorname{div}\pi.
\]
The equality of the canonical symplectic pairings follows by periodic integration by parts. These maps use one derivative and its inverse on the nonzero longitudinal modes, so their normalized wave-coordinate symbols have order zero. The resulting nine pairs evolve by the zero-charge scalar Hamiltonian, with squared speeds \(1,7/25,1/4,1/3\) and positive ranks \(2,1,5,1\). The physical wave bands are separated from the zero frequency of the conserved momenta. [Nonlinear fixed-number velocity-potential equivalence](https://github.com/the-omega-institute/trureturing-experiments/tree/038f70d23b3fecb802e598dbcd40e5028853c691/experiments/quantum-geometry/zero-material-charge)

## Exact symplectic separation of the conserved charges

For a nonzero coordinate Fourier covector \(k\), use the real canonical sine and cosine data, or equivalently the complex data with the usual relation between \(k\) and \(-k\). The two transverse real material polarizations relative to the fixed material-coordinate covector are defined by its kernel. Write \(q,p\) for their canonical positions and momenta, and \(W\) for the remaining nine wave pairs. The linear relabeling action translates \(q\), so its generator \(p\) is conserved. In the scale \(W=(|k|^{1/2}Q,|k|^{-1/2}P)\) on the wave pairs, the relevant rows have the form
\[
 \partial_t W=A(t,k)W+B(t,k)p,\qquad \partial_t p=0.
\]
The homogeneous \(W\)-equation is that of the zero-charge quotient. Choose the wave symplectic matrix \(K\) so that its pairing is \(W^\mathsf T K W'\), and use the pairing \(q^\mathsf T p'-p^\mathsf T q'\) on the transverse pairs. In local frames \(A\) is a classical symbol of order one with pointwise invertible principal symbol. The leading normalized wave energy is positive, giving a uniform bound for its propagator and inverse on the compact physical slab. The forcing \(B\) is a classical symbol of finite order. Its finite order follows from the polynomial Fourier Hessian and inversion of the uniformly elliptic auxiliary symbol.

There is an exact matrix solution \(R(t,k)\) to \(\partial_t R=A R+B\) with a classical expansion for large \(|k|\). To construct it, first set \(R_0=-A^{-1}B\) above a fixed Fourier radius. This is one order below \(B\), and its residual \(\partial_t R_0-A R_0-B\) has that same order. Add \(A^{-1}\) times the current residual at each step. This cancels it and gains one order. Summing the asymptotic series with spatial-frequency cutoffs gives a smooth \(R_{\rm as}\) with a rapidly decaying residual. Solve for an exact correction by the homogeneous wave propagator and the negative residual with zero data at a reference time. On a compact time interval that correction remains rapidly decreasing by the wave energy bound. Time and symbol derivatives preserve rapid decay by differentiating the equation and its finite bounds. In finitely many small modes solve the original equation directly. The construction preserves conjugate Fourier pairing. Projector coordinates or local frames over the direction sphere describe the same matrix map.

At each time make the change of canonical data
\[
 W=\widetilde W+Rp,\qquad
 q=\widetilde q+R^\mathsf T K\widetilde W
                 +\tfrac12R^\mathsf T K R\,p.
\]
Expansion of the symplectic pairing cancels the wave and transverse cross terms. The skew matrix in the last term cancels the added \(p,p'\) contribution. The inverse is triangular and also has finite symbol order. By the defining equation for \(R\), the time-dependent transformation gives \(\partial_t\widetilde W=A\widetilde W\) and \(\partial_t p=0\). The transformed evolution is symplectic. These two rows force the remaining one to be \(\partial_t\widetilde q=D(t,k)p\) with \(D=D^\mathsf T\). To compute the shear, write the original transverse position row as \(\partial_t q=B^\mathsf T K W+E_0p\), where \(E_0=E_0^\mathsf T\) by symplecticity. Then the new shear is \(D=E_0+B^\mathsf T K R-\frac12\partial_t(R^\mathsf T K R)\). The relation \(\partial_t R=AR+B\) and \(A^\mathsf T K+KA=0\) make this expression symmetric. The coefficient \(D\) has finite symbol order. For complex coordinates use the same formula on the underlying real canonical modes. Thus the exact system is the former four-band propagation and a pair of conserved transverse momenta with time-dependent canonical shear.

## Distributional state and local zero-frequency wavefront

Take the pure Gaussian state of the four propagating bands from the zero-charge construction on the \(\widetilde W\) variables. In the \((\widetilde q,p)\) variables choose the canonical Gaussian at a fixed reference time, with both diagonal covariances \(I/2\) on the transverse material planes. In an orthonormal frame the mixed forms have the canonical commutator. Their coordinate expression uses the fixed real spatial transverse Fourier projector of the marked torus. Transport this Gaussian by the exact shear
\[
 \widetilde q(t)=\widetilde q(t_0)+\left(\int_{t_0}^tD(u,k)\,du\right)p,\qquad
 p(t)=p(t_0).
\]
All time derivatives of these matrix amplitudes obey fixed polynomial Fourier bounds on compact subslabs. The shear covariance therefore defines an ordinary distribution for the smooth spacetime tests. Under the inverse time-dependent symplectic transformation it gives a pure regular quasifree state of the original marked linear physical algebra, with exact CCR. In mode variables, purity is the direct product of complex structures, each compatible with the real canonical form. The initial Gaussian norm and polarization maps have polynomial bounds and act continuously on smooth Fourier data with dense range in their one-particle completion. This gives the usual pure Weyl representation on that real algebra. The finitely many low and homogeneous modes give smooth kernels.

In the time-dependent canonical coordinates the wave covariance has the four future characteristic relations from the zero-charge state. The transverse covariance has no time oscillatory phase. Its torus kernel uses the spatial phase \(k\cdot(x-y)\) and amplitudes that are classical spatial symbols with smooth time dependence. Its wavefront is confined to
\[
 \{(t,x;0,\xi;\ t',x;0,-\xi):\xi\ne0\}.
\]
This relation includes both spatial orientations. The inverse Fourier-multiplier changes have smooth symbol expansions of finite order, so the covariances of the original full canonical tuple have only these characteristic and zero-time-frequency relations. Conversely the forward transformation recovers the wave tuple with all four wavefront ranks and the transverse tuple with the full horizontal relation. On these kernels the transformations act on spatial Fourier amplitudes while leaving the time phases fixed.

For a compact local check, the vorticity two-form has background zero and is a gauge-invariant linearization. Its spatial part is
\[
 \delta\Omega_{ij}=-D_0^{-1}
       (\partial_i\delta\Pi_j-\partial_j\delta\Pi_i).
\]
Only the conserved transverse part of \(\delta\Pi\) contributes. At any nonzero spatial covector the vector-to-two-form symbol \(\eta\mapsto k\wedge\eta\) is injective on the transverse plane. The positive transverse covariance \(I/2\) then gives an order-two matrix amplitude elliptic on the two-dimensional curl image for the vorticity two-point kernel. Its wavefront is exactly the whole horizontal relation above. This realizes the zero-time-frequency singularity required by the marked strain–vorticity obstruction. Compact invariant Peierls tests have metric-causal commutators by the marked linear response construction. Interacting products and nonlinear quantum constraints remain open. [Marked vorticity obstruction](https://github.com/the-omega-institute/trureturing-experiments/tree/28a4ae8d03f9c4996f9ec965cdb4b3d04a2c314e/experiments/quantum-geometry/gravitating-vorticity) · [Causal Peierls response](https://github.com/the-omega-institute/trureturing-experiments/tree/50aac1a5e85fa110131b30709f4c900ce8591e2d/experiments/quantum-geometry/pressure-peierls)

## Replay

The rational fixture tests the finite-mode symplectic map for two transverse canonical directions, including its skew momentum term. It solves the decoupling equation exactly for an affine forcing matrix, verifies the remaining symmetric shear, and checks the conserved vorticity multiplier.

~~~sh
python3 -B ch39-marked-horizontal-state.py
~~~
