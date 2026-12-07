# Free Peierls locality in the flat Einstein–æther and matter model

The flat-vacuum linearization of the directly coupled model admits a causal advanced and retarded response on compact gauge-invariant sources. The sources may observe linear curvature, the derivative of the æther, or the two matter components. The induced free commutator vanishes at metric-spacelike separation. [Direct emission model](../aether-direct-emission/README.md) · [Classical constrained metric domain](../aether-cauchy/curved-domain.md) · [Research issue #1570](https://github.com/the-omega-institute/trureturing-experiments/issues/1570)

## Sources that preserve the constraints

Write \(U=(h_{\mu\nu},v^\mu,\ell,\Phi)\) for the perturbations of the metric, unit timelike vector, its multiplier and the real matter doublet at \(g=\eta,\ u_0=\partial_t,\ \Phi=0\) with signature \((-+++)\). A compact linear source is
\[
 B(U)=\int (J^{\mu\nu}h_{\mu\nu}+b_\nu v^\nu+f^\mathsf{T}\Phi)\,d^4x ,
 \qquad J^{\mu\nu}=J^{\nu\mu}.
\]
The multiplier equation is unchanged. The infinitesimal diffeomorphism variation is \(\delta h_{\mu\nu}=2\partial_{(\mu}\xi_{\nu)}\) and \(\delta v^\mu=-\partial_t\xi^\mu\). Gauge invariance of \(B\) is equivalent to
\[
 \partial_\mu(2J^\mu{}_\nu-u_0^\mu b_\nu)=0 .
\]
The two matter components are gauge invariant at this vacuum. Choose the response as the derivative of a stationary point after adding the linear functional \(B\) to the action. With the normalization in the tetrad derivation, replace the full linearized stress and vector residual by \(T+J\) and \(\mathcal A+b/2\). The mixed Ward identity makes the extra divergence in the linearized Noether current zero. Thus the inhomogeneous equations prescribe the usual torsion constraint and have a homogeneous subsidiary system for the residuals of the *sourced* curvature constraints. The multiplier still enforces \(u^2=-1\). The time component of the shifted vector equation changes the multiplier by \(b_0/2\). In frame components the external shifts of the reduced stress are \(J_{00}+b_0/2\), \(J_{0a}+b_a/2\), and \(J_{ab}\). Thus the homogeneous Hamiltonian and momentum rows applied to the retarded connection equal \(J_{00}+b_0/2\) and \(J_{0a}+b_a/2\), respectively. The rotation and connection constraints have no added source. [Sourced tetrad equations](../aether-cauchy/constraint-proof.md)

For a curvature observable \(\int E^{ij}R^{(1)}_{0i0j}\), where \(E^{ij}=E^{ji}\) is smooth and compactly supported, the covectors after integration by parts are
\[
 J^{00}=-\tfrac12\partial_i\partial_j E^{ij},\quad
 J^{0i}=\tfrac12\partial_t\partial_j E^{ij},\quad
 J^{ij}=-\tfrac12\partial_t^2 E^{ij},\qquad b=0 .
\]
For the linearized æther acceleration
\(a_i^{(1)}=\partial_t v_i+\partial_t h_{0i}-\tfrac12\partial_i h_{00}\),
the source of \(\int A^i a_i^{(1)}\) has
\[
 J^{00}=\tfrac12\partial_i A^i,\quad
 J^{0i}=-\tfrac12\partial_t A^i,\quad J^{ij}=0,\quad
 b_i=-\partial_t A^i,\quad b_0=0 .
\]
The second source obeys the Ward identity even though its stress and vector terms are individually active. The replay checks both identities in exact rational derivative symbols.

The forced subsidiary identity can also be checked directly in the linear equations. With \(j_{00}=J_{00}+b_0/2\), \(j_{0a}=J_{0a}+b_a/2\) and \(j_{ab}=J_{ab}\), the constraint right-hand side is \(\ell=(j_{00},j_{0a},0,0)\). The sources in the \(K,N,a\) equations are
\[
 \begin{aligned}
 f_K&=L_{\mathrm{tr}}^{-1}\left[j_{\mathrm{sp}}
       -\tfrac12 I(\operatorname{tr}j_{\mathrm{sp}}+(1+\Delta\sigma)j_{00})\right],
    &L_{\mathrm{tr}} X&=X+\tfrac12 c_2 I\operatorname{tr}X,\\
 (f_N)_{ab}&=\epsilon_{abc}j_{0c},
    &(f_a)_b&=(b_b/2-c_1 j_{0b})/\Delta .
 \end{aligned}
\]
For the spatial connection constraint operator \(L\) and the subsidiary evolution symbol \(P_{\mathrm{sub}}\), the inhomogeneous identity reduces to \(L f+P_{\mathrm{sub}}\ell=\partial_t\ell\) by the mixed Ward law. The replay independently checks this equality for both observables.

## Causal forced response and the bracket

In the æther-aligned proper-time coordinates and fixed triad gauge, solve the symmetric-hyperbolic equations with zero data on a slice strictly before the source for the retarded response, or strictly after it for the advanced response. The source terms in the reduced evolution are local in \(J,b,f\). The physical constraints with these sources hold by zero initial residuals and the homogeneous subsidiary system. The wave equations also propagate the matter-gradient compatibility. The frame equations reconstruct \(h,v,\ell\) locally from the reduced fields and their derivatives, with the unit-norm condition and multiplier formula. Choosing the aligned gauge for any representative uses a time transport of the infinitesimal diffeomorphism parameter and a frame rotation, with zero parameter at the corresponding end slice.

For the forced flat connection equations write \(A(D)V=K(J,b)\) and \(L(D)V=N(J,b)\). The operators on the right are differential and preserve support. The exact polynomial elimination gives
\[
 Q(D)V=S_1(D)K(J,b)+S_2(D)N(J,b),
 \qquad
 Q(D)=\partial_t(\partial_t^2-\Delta)
        (\partial_t^2-\tfrac12\Delta)(\partial_t^2-\tfrac3{11}\Delta).
\]
All factors commute at this vacuum. Their retarded or advanced support bound applies to the compact local right sides, with zero nested-wave data at the end slice before or after the source. The linear frame equations integrate local sources in time. The independent matter doublet has its own inhomogeneous second-order equation with the positive mass term, whose positive energy flux gives the same metric causal estimate. These arguments put the full responses in the metric causal future or past of the source. [Exact differential elimination](../aether-cauchy/curved-domain.md)

Let \(G_{\rm ret}B,G_{\rm adv}B\) be the retarded and advanced perturbations for the formal Hessian with the chosen overall source sign. Pairing either with another gauge-invariant source \(A\) is independent of pure gauge changes. The Hessian is formally symmetric. Integration by parts on the overlap of a metric retarded and a metric advanced support gives the advanced–retarded reciprocity identity. This overlap is compact for compact sources on Minkowski space. Therefore \(\langle A,(G_{\rm ret}-G_{\rm adv})B\rangle\) is a skew form. The same reciprocity makes the form vanish on equation-of-motion sources from compact perturbations. It defines the Peierls bracket on the resulting linear observable quotient. For metric-spacelike-separated source supports both pairings are zero. Taking this form in the canonical commutation relations gives the free locality statement. [Peierls construction and gauge constraints](https://arxiv.org/abs/1402.1282)

The local observables here are linearized around the supplied flat vacuum. Higher-order relational observables, renormalization, and the interacting quantum theory remain open.

~~~sh
python3 ch39-aether-peierls.py
~~~
