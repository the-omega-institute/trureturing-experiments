# An exact finite-period action from the strict-CFL Ward cubic

On each fixed finite periodic rectangular lattice with positive spacings and \(\sum_{i=1}^3(a_0/a_i)^2<1\), the prescribed scalar–coframe Ward cubic has an analytic extension near the vacuum with an exact Abelian gauge action. The extension uses inverse operators on the finite grid and matches the first-order action and gauge generators. The choice of higher-order coefficients defines a particular action. At nonzero coupling its critical scalar coordinates in the normal form are constant. [Research issue #1427](https://github.com/the-omega-institute/trureturing-experiments/issues/1427) · [Ward coupling #1405](https://github.com/the-omega-institute/trureturing-experiments/pull/1405) · [Order-two construction #1417](https://github.com/the-omega-institute/trureturing-experiments/issues/1417)

## Reduced free shell and field redefinition

Use the same staggered real scalar \(\phi\), coframe \(e\), midpoint shift \(L\xi\), and symmetric metric projection \(h=\pi e\) as in the Ward construction. All pairings use the positive counting inner product to identify covectors, with the metric signs in the action. Put
\[
 S_0(e,\phi)=S_{\rm PF}(\pi e)+\tfrac12\langle\phi,\Box\phi\rangle,\qquad
 S_1(e,\phi)=\tfrac12\langle\pi e,T'[\phi]\rangle.
\]
The Ward identity is \(d_e S_1[L\xi]+d_\phi S_0[R_\xi\phi]=0\). Let \(C\) average each label component on its edge grid. The full coframe shift has \(\ker L=\operatorname{im}C\), since each edge component is on a connected full-step translation grid. Split \(e=q+Lv\) with \(q\perp\operatorname{im}L\) and \(Cv=0\).

Write \(u=(q,\psi)\) for reduced fields. Let \(H\) be the reduced free Hessian, \(P\) the orthogonal projection onto \(\ker H\), \(Q=I-P\), and \(H^+\) the inverse on \((\ker H)^\perp\) extended by zero. Restrictions of \(S_j\) to the reduced coframe subspace use the same names. The kernel is the joint free kernel. In the full coframe space the gravitational Hessian is \(\pi^*H_{\rm PF}\pi\), so its kernel consists of the coframes whose metric projections obey the free Pauli–Fierz equation, by surjectivity of \(\pi\). Restriction to \((\operatorname{im}L)^\perp\) intersects this kernel with that subspace, because \(\operatorname{im}L\) already lies in the full kernel.

For a constant label \(c\), \(R_c\) is a constant combination of commuting skew scalar differences and commutes with the free scalar Hessian. Thus \(P\) commutes with the flow
\[
 U_{\theta,c}(q,\psi)=(q,\exp(\theta R_c)\psi).
\]
On the joint free kernel, \(S_1\) depends only on the zero Fourier mode of the metric paired with the scalar stress mean. The nonnull free metric modes are pure gauge and pair to zero by conservation. The nonzero null stress modes vanish by the strict massless triad identity with the staggered half-angle phases. In the mean, paired input momenta \(p,-p\) acquire opposite scalar translation multipliers \(i\sum_\nu c^\nu\sin(p_\nu)/a_\nu\). Consequently \(I(u)=S_1(Pu)\) is invariant under \(U_{\theta,c}\). The free quadratic is invariant as well. [Joint-shell calculation in #1417](https://github.com/the-omega-institute/trureturing-experiments/issues/1417) · [Frozen strict massless triad theorem](https://github.com/the-omega-institute/trureturing/blob/4ec3d7b002601d048d0b4251d1ffa455a4f53651/Golden/Frozen/state/D5/S3/Geometry/Lorentz/CenteredMasslessCFL.lean.json)

Set
\[
 V(u)=H^+\int_0^1\nabla S_1(Pu+tQu)\,dt,\qquad F_\kappa(u)=u+\kappa V(u).
\]
The gradient is taken in the reduced space. Self-adjointness gives \(dS_0(u)[V(u)]=\int_0^1\langle Qu,\nabla S_1(Pu+tQu)\rangle\,dt=S_1(u)-I(u)\). As \(V\) is quadratic, the map \((\kappa,u)\mapsto(\kappa,F_\kappa u)\) has an analytic inverse near \((0,0)\). Choose an interval about \(\kappa=0\) and a reduced-coordinate ball about zero in this inverse domain. The ball is invariant under all \(U_{\theta,c}\) because the coframe is fixed and the scalar flow is orthogonal.

## Exact action and gauge

Use the chart
\[
 \psi=\exp(-\kappa R_v)\phi,\qquad y=F_\kappa(q,\psi).
\]
It has an analytic inverse on the product of the full mean-zero label space for \(v\) and the invariant ball for \(y\). Indeed, after solving for \((q,\psi)\) by \(F_\kappa^{-1}\), use \(e=q+Lv\) and \(\phi=\exp(\kappa R_v)\psi\). This domain contains a neighborhood of the original vacuum. The dressing by \(v\) uses an invertible matrix exponential for every finite \(v\). [Fournel–François–Lazzarini–Masson on the general dressing method](https://arxiv.org/abs/1212.6702)

In these coordinates define the action and the finite transformation by
\[
 \mathcal S_\kappa=S_0(y)+\kappa I(y),\qquad
 (v,y)\longmapsto(v+\xi-C\xi,\ U_{\kappa,C\xi}y).
\]
For each \(\kappa\) in the interval this is an action of the full additive label group on the chart domain. Composition adds the translations and the constant rotation generators commute. Both terms of \(\mathcal S_\kappa\) are invariant. Pullback through the chart therefore gives exact symmetry in the original fields, including all powers of \(\kappa\).

At fixed \(e,\phi\), \(\psi=\phi-\kappa R_v\phi+O(\kappa^2)\), and
\[
 \mathcal S_\kappa
 = S_0(e,\phi)+\kappa\bigl(S_1(q,\phi)-d_\phi S_0(q,\phi)[R_v\phi]\bigr)+O(\kappa^2)
 = S_0(e,\phi)+\kappa S_1(e,\phi)+O(\kappa^2).
\]
The last equality uses the first-order Ward identity and linearity in the coframe. In the infinitesimal action, \(v\) varies by \(\xi-C\xi\). Pullback through \(F_\kappa^{-1}\) gives \(\delta q=O(\kappa^2)\) and \(\delta\psi=\kappa R_{C\xi}\psi+O(\kappa^2)\). Differentiating the inverse dressing at this order adds \(\kappa R_{\xi-C\xi}\phi\). Thus \(\delta e=L\xi+O(\kappa^2)\) and \(\delta\phi=\kappa R_\xi\phi+O(\kappa^2)\).

The construction fixes the first-order data and selects new higher-order coefficients. Its action at \(\phi=0\) is exactly the quadratic Pauli–Fierz action, since \(S_1\) is quadratic in the scalar and \(V(q,0)=0\). The chart and its symmetry use inverses and means on the fixed finite grid.

## Critical points of this action

At \(\kappa\ne0\) the critical equations in \(y\) split into \(Qy=0\) and \(dI(y)=0\), because \(\nabla I(y)\) lies in \(\ker H\). An independent constant \(h_{00}\) is an admissible reduced free direction. It comes from a constant coframe component \(e_0{}^0\), which is orthogonal to all \(L\xi\) by periodic summation and lies in the gravitational kernel. Varying it forces the mean scalar \(T'_{00}\) to vanish.

On the real free scalar shell the Euler correction vanishes. In the mean stress the double-difference improvement vanishes and the opposite-momentum bilocal coefficient gives
\[
 \overline{T'_{\mu\nu}}=\sum_p b_\mu(p)b_\nu(p)|\alpha_p|^2,\qquad
 b_\mu(p)=\frac{\sin p_\mu}{a_\mu},
\]
where \(\alpha_p\) are the scalar Fourier amplitudes for normalized counting measure. In particular the mean energy can also be computed directly at vertices.
\[
 \overline{T'_{00}}
 =\frac{\overline{\psi^2}-\overline{\psi(t+1)\psi(t-1)}}{2a_0^2}
 =\frac1{a_0^2}\sum_p \sin^2(p_0)|\alpha_p|^2 .
\]
Strict CFL rules out \(p_0=\pi\) modulo \(2\pi\) on the massless shell. At \(p_0=0\), the shell equation forces every spatial momentum to be zero. Thus the charge is positive for every real nonconstant free scalar. Conversely, \(T'\) at a constant scalar is zero. Its derivative along any free scalar is also zero, since the corresponding bilocal factor is \(\pm k/2\) and the output is that free scalar's covector \(k\). Thus the critical locus of the specified action consists of constant scalar normal-form coordinates, arbitrary reduced free coframes in the chart ball, and arbitrary \(v\). [Staggered stress and energy](../staggered-point-split-source/README.md)

## Exact rational replay

The five-coordinate model uses a nilpotent nonconstant generator sending a scalar coordinate \(x\) to the complementary coordinate \(b\), and a constant generator rotating the kernel plane \((x,y)\). With gauge coordinate \(v\), free action \(b^2/2\) and reduced cubic \(q(x^2+y^2)+qbx\), the normal coordinate is \(b_{\rm normal}=b+\kappa(q-v)x\). The replay checks the original cubic, the gauge derivatives, exact invariance and composition with rational rotations, and the critical equations \(b_{\rm normal}=x=y=0\) at nonzero coupling. It also checks the mean charge of a nonconstant real free scalar at strict CFL \(3/8\) on the period-\((6,2,1,1)\) lattice.

~~~sh
python3 experiments/quantum-geometry/strict-exact-action/ch39-strict-exact-action.py
~~~
