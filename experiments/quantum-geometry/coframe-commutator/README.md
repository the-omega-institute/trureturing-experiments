# A coframe correction for the staggered scalar commutator

The unsymmetrized coframe shift retains local derivatives of the edge labels that the metric shift cancels. It gives an explicit finite-range correction to the first scalar commutator at the flat configuration. A separate constant-label test detects an action obstruction if the coframe variation is kept affine. [Research issue #1412](https://github.com/the-omega-institute/trureturing-experiments/issues/1412) · [Staggered scalar Ward coupling](../offshell-staggered-ward/README.md) · [Metric-local Killing obstruction](../local-killing-closure/README.md)

## Local recovery of edge labels

Let \(R_\xi\) be the improved flat scalar generator from the Ward coupling. At vertex \(p\), the row \(F_p(\xi,\zeta)=[R_\xi,R_\zeta]_p\) uses only the edge labels touching \(p\) and its axis neighbors. It is bilinear and alternating, and sends scalar fields to a scalar at \(p\).

Store \(e_\mu{}^\nu\) on the component grid with the \(\mu,\nu\) half-offsets added modulo a full step. Its linear shift is
\[
 (L\xi)_\mu{}^\nu=\delta_\mu\xi^\nu.
\]
With the flat diagonal signature \(\eta\), the projection
\(h_{\mu\nu}=\eta_{\nu\nu}e_\mu{}^\nu+\eta_{\mu\mu}e_\nu{}^\mu\) has the original symmetric gauge shift. An adjacent pair of \(\nu\)-edges along direction \(\mu\) is a full step apart. Its midpoint lies on the \(\mu,\nu\) component grid, including vertices for \(\mu=\nu\).

Choose the outgoing \(\nu\)-edge at \(p\) as the reference for component \(\nu\). Write \(C_p\xi\) for the constant component values taken from those references and \(Q_p\xi=\xi-C_p\xi\). For an edge in the row patch, fix a coordinate path from its reference edge. Define \(P_p e\) at that edge by summing \(a_\mu e_\mu{}^\nu\) along the path with each segment's orientation sign. On \(e=L\xi\) this sum telescopes, so \(P_pL\xi=Q_p\xi\) everywhere the row reads. Fixed paths also define \(P_p e\) for arbitrary coframes. Each path and the resulting correction have bounded range independently of the lattice period.

## Scalar commutator at second order

For constant component labels, \(R_\xi\) is a constant linear combination of commuting centered derivatives. Thus \(F_p(C_p\xi,C_p\zeta)=0\). Set
\[
 M_p(e,\zeta)=F_p(P_pe,C_p\zeta)+\tfrac12F_p(P_pe,Q_p\zeta).
\]
Substituting \(P_pL\xi=Q_p\xi\) and using alternation gives
\[
 M_p(L\xi,\zeta)-M_p(L\zeta,\xi)
 = F_p(Q_p\xi,C_p\zeta)+F_p(C_p\xi,Q_p\zeta)+F_p(Q_p\xi,Q_p\zeta)
 = F_p(\xi,\zeta).
\]
For \(\delta_\xi e=L\xi\) and \(\delta_\xi\phi=\kappa R_\xi\phi+\kappa^2M(e,\xi)\phi\), the scalar coefficient at order \(\kappa^2\) in \(D\delta_\zeta[\delta_\xi]-D\delta_\xi[\delta_\zeta]\) is this correction difference plus \(R_\zeta R_\xi-R_\xi R_\zeta\). It vanishes, so the zero bracket suffices through this order. For the local translation and rotation of the metric obstruction, \((L\zeta)_x{}^y=1\) and \((L\zeta)_y{}^x=-1\) on the patch. These entries give the correction even though the symmetric metric shift is zero. If independent frame rotations are allowed to cancel the coframe shift and act trivially on the flat scalar, the combined generators again have the diagonal-support obstruction, provided that all flat generators still have the original axis-only scalar support.

## Action obstruction for affine coframe shifts

Write the proposed action as \(S_0+\kappa S_1+\kappa^2S_2+\cdots\) with \(S_0\) the free scalar action and \(S_1=\langle h,T'\rangle/2\) the given cubic coupling. Keep \(\delta_\xi e=L\xi\) through second order. If \(\xi=c\) is constant, \(Lc=0\) makes its variation of \(S_2\) vanish at order \(\kappa^2\). On the free scalar shell the variation of \(S_0\) from any second-order scalar correction also vanishes. The remaining order-\(\kappa^2\) matter variation is \(d_\phi S_1(e,\phi)[R_c\phi]\).

For unit time and \(x\) spacings, take the real massless solution \(f(n)=\cos(\pi n/3)\) with \(n=n_t+n_x\) modulo six and constant dependence on the other axes. The centered translation \(r=R_c f\) has \(r(n)=[f(n+1)-f(n-1)]/2\), and both inputs solve the free equation because the time and \(x\) second differences coincide. The stress evaluated on these solutions has
\[
 T'_{00}[f](n)
  =\tfrac12\bigl(f(n)^2-f(n+1)f(n-1)\bigr)+\tfrac14\Delta_x f(n)^2 ,
\]
where \(\Delta_x\) in this formula is the nearest-neighbor second difference. At \(n=1\), the derivative along \(r\) is \(9/16\). A single vertex with \(h_{00}=2\) at that phase and every other component zero gives a nonzero cubic action variation. The fixed affine coframe shift therefore gives a second-order obstruction for arbitrary coframes. Higher-order transformations of the coframe or an additional gauge sector remain available as open model choices.

## Exact replay

The script checks five rational commutators on a four-dimensional periodic grid with unequal spacings. It reconstructs the label deviations at every edge in each row patch and tests the translation–rotation correction there. It also gives the period-six action variation by a direct rational difference of quadratic stresses.

~~~sh
python3 experiments/quantum-geometry/coframe-commutator/ch39-coframe-commutator.py
~~~
