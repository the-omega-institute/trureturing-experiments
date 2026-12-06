# A strict-CFL action through second order on the periodic staggered lattice

For real massless scalar and coframe fields on any finite periodic rectangular lattice with \(\sum_{i=1}^3(a_0/a_i)^2<1\), the prescribed staggered Ward coupling extends to an invariant action through order \(\kappa^2\). The gauge transformations commute through the same order. The extension allows nonlocal polynomial corrections, including a coframe variation at order two. [Research issue #1417](https://github.com/the-omega-institute/trureturing-experiments/issues/1417) · [Stable-boundary resonance #1416](https://github.com/the-omega-institute/trureturing-experiments/issues/1416)

## Free action and prescribed first-order coupling

Use the vertex scalar \(\phi\), the ordered staggered coframe components \(e_\mu{}^\nu\), and the edge vector labels \(\xi^\nu\). The coframe shift has slots \((L\xi)_\mu{}^\nu=\delta_\mu\xi^\nu\), using the midpoint differences. The symmetric projection is
\[
 h=\pi e,\qquad h_{\mu\nu}=\eta_{\nu\nu}e_\mu{}^\nu+\eta_{\mu\mu}e_\nu{}^\mu.
\]
This projection is onto the space of symmetric tensors on their respective component grids. Its composite with \(L\) is the linear displacement shift. Each edge component has a connected full-step translation grid, so \(\ker L\) consists of componentwise constant labels. [Staggered source](../staggered-point-split-source/README.md)

Write \(z=(e,\phi)\). Use \(S_0=S_{\rm PF}(\pi e)+\langle\phi,\Box\phi\rangle/2\), with the quadratic Pauli–Fierz action formed by the commuting staggered differences and the signed tensor contraction. Set \(S_1=\langle h,T'[\phi]\rangle/2\), where \(T'\) is the massless trace-corrected point-split stress. Each component pairing counts its own grid, with the same cell volume. Define the vector fields on configuration space
\[
 X_\xi=(L\xi,0),\qquad Y_\xi=(0,R_\xi\phi),\qquad
 Z_\xi=(0,M(e,\xi)\phi).
\]
The first-order Ward identity is \(dS_1X_\xi+dS_0Y_\xi=0\). The coframe commutator repair \(M\) is linear in \(e\) and satisfies
\[
 M(L\xi,\zeta)-M(L\zeta,\xi)=[R_\xi,R_\zeta].
\]
[Ward coupling #1405](https://github.com/the-omega-institute/trureturing-experiments/pull/1405) · [Coframe repair #1412](https://github.com/the-omega-institute/trureturing-experiments/issues/1412)

Put \(A_\xi=dS_0Z_\xi+dS_1Y_\xi\). It is linear in \(e\) and quadratic in \(\phi\). Differentiating the first-order Ward identity along \(Y_\zeta\) gives
\[
 \partial_{X_\xi} A_\zeta =
 dS_0(0,(M(L\xi,\zeta)-R_\xi R_\zeta)\phi)-d^2S_0(Y_\zeta,Y_\xi).
\]
The cross Hessian of \(S_0\) between coframe and scalar slots vanishes. The Hessian term above is symmetric, and the commutator repair cancels the antisymmetric part of the first term. Hence \(\partial_{X_\xi}A_\zeta=\partial_{X_\zeta}A_\xi\). For a constant label \(c\), \(X_c=0\) and \(A_c\) is invariant under every translation \(e\mapsto e+L\xi\).

## The constant-label variation vanishes on the joint free shell

Let \(H\) be the Hessian of \(S_0\) using a positive counting inner product on the real configuration space. The signed contraction is already in \(S_0\). Since \(\pi\) is onto, the coframe Hessian \(\pi^*H_{\rm PF}\pi\) has kernel \(\pi^{-1}(\ker H_{\rm PF})\). Thus \(Hz=0\) gives both the free spin-two equation for \(\pi e\) and \(\Box\phi=0\). On that shell \(A_c=dS_1Y_c\).

At a discrete momentum \(r\), use the same half-grid phases for the metric and stress. In this basis the staggered spin-two symbol is Pauli–Fierz with real covector \(k_\mu=2\sin(r_\mu/2)/a_\mu\) and differentiation multiplier \(ik_\mu\). At a nonnull \(k\), the free metric mode is pure gauge. In trace-reversed variables, the contraction \(k^\mu\bar h_{\mu\nu}\) changes by \(ik^2\xi_\nu\), so one can make it zero and then the free equation reduces to \(k^2\bar h=0\). On the scalar shell \(T'\) is conserved. The constant-label \(R_c\) commutes with \(\Box\), so polarized \(dT'_\phi[R_c\phi]\) is conserved as well. It therefore pairs to zero with the nonnull pure-gauge metric modes. [Periodic spin-two symbol](../periodic-spin2-source/README.md)

For \(k\ne0\) null, use unwrapped input angles \(p,q\) and \(r=p+q\) in the staggered Fourier kernel before reducing modulo \(2\pi\). The strict massless triad theorem in the half angles forces one of the input covectors to be zero. The corresponding stress factor cancels because the bilocal factor is then \(\pm k/2\). Changing representatives only changes the component phases. Thus every nonzero null component of \(T'[\phi]\) vanishes on the free scalar shell. The same holds for \(dT'_\phi[R_c\phi]\), since the line \(\phi+tR_c\phi\) consists of free scalars. [Staggered stress kernel](../staggered-point-split-source/README.md) · [Frozen strict massless triad theorem](https://github.com/the-omega-institute/trureturing/blob/4ec3d7b002601d048d0b4251d1ffa455a4f53651/Golden/Frozen/state/D5/S3/Geometry/Lorentz/CenteredMasslessCFL.lean.json)

At zero output momentum each contributing pair has \(q=-p\) modulo \(2\pi\). Differentiating the quadratic stress multiplies its pair contribution by \(r_c(p)+r_c(q)\), where \(r_c(p)=i\sum_\nu c^\nu\sin(p_\nu)/a_\nu\) is odd and periodic. This sum is zero, including self-inverse momenta. These three cases exhaust the metric–stress pairing and prove \(A_c|_{\ker H}=0\).

## Polynomial extension and commutator

Let \(P\) be the orthogonal projection onto \(\ker H\), \(Q=I-P\), and \(H^+\) the inverse of \(H\) on \((\ker H)^\perp\) extended by zero. For each constant \(c\) define
\[
 B_c(z)=-H^+\int_0^1\nabla A_c(Pz+tQz)\,dt.
\]
This is a quadratic polynomial in the fields and linear in \(c\). By self-adjointness of \(H^+\),
\[
 dS_0(z)[B_c(z)]
 =-\int_0^1\langle Qz,\nabla A_c(Pz+tQz)\rangle\,dt
 =-A_c(z)+A_c(Pz)=-A_c(z).
\]
The displacement \(\ell=(L\xi,0)\) lies in \(\ker H\). Since \(A_c\) is invariant under \(\ell\), its gradient is invariant and \(P(z+\ell)+tQ(z+\ell)=Pz+tQz+\ell\). Therefore \(B_c(z+\ell)=B_c(z)\).

Let \(C\) average each label component over its edge grid, and replace \(Z_\xi\) by \(Z'_\xi=Z_\xi+B_{C\xi}\). The residual becomes \(A'_\xi=A_{\xi-C\xi}\), and \(\partial_{X_\xi}A'_\zeta=\partial_{X_\zeta}A'_\xi\). Split the coframe linearly as \(e=q+Lv\) with \(q\perp\operatorname{im}L\) and \(Cv=0\). Define the quartic
\[
 S_2(e,\phi)=-A'_v(q,\phi)-\tfrac12 A'_v(Lv,\phi).
\]
Along \(X_\xi\), \(q\) is fixed and \(v\) changes by \(\xi-C\xi\). Since \(A'\) is linear in its coframe slot, horizontal compatibility is \(A'_v(L\xi,\phi)=A'_\xi(Lv,\phi)\). Differentiating \(S_2\) gives \(dS_2X_\xi=-A'_\xi\).

It follows that \(S_0+\kappa S_1+\kappa^2S_2\) has zero variation through degree two under \(X_\xi+\kappa Y_\xi+\kappa^2 Z'_\xi\). For the full vector commutator, the degree-zero term vanishes because \(X\) is constant and the degree-one term vanishes because \(Y\) depends on the scalar alone. At degree two the uncorrected coframe component is zero and the scalar component is \(M(L\xi,\zeta)\phi-M(L\zeta,\xi)\phi-[R_\xi,R_\zeta]\phi=0\), using the convention \(D\delta_\zeta[\delta_\xi]-D\delta_\xi[\delta_\zeta]\). The added terms are \(DB_{C\zeta}[X_\xi]-DB_{C\xi}[X_\zeta]=0\) as full vectors.

This construction uses finite periodic inverse operators and a global mean. Its scope is the coupled scalar–coframe system with the given matter cubic. Uniform locality, a pure-gravity cubic, separate local frame rotations, and higher orders are open here.

## Exact replay

The rational grid fixture uses periods \((6,2,1,1)\) and spacings \((1,2,4,4)\). It checks two free scalar directions and a polarized stress coefficient with zero mean and nonzero nonnull output. The strictly stable case still has nonzero variation against an arbitrary off-shell metric. A separate five-coordinate polynomial fixture checks division by the full free Hessian, orbit invariance of both correction components, quartic integration, and the full corrected commutator.

~~~sh
python3 experiments/quantum-geometry/strict-order2/ch39-strict-order2.py
~~~
