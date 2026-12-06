# Local closure obstruction for the staggered scalar Ward generator

A local translation and a local rotation give an obstruction to closing the stipulated edge generators on the four-dimensional staggered lattice. Their metric variations vanish in a patch of any prescribed finite radius, while their scalar commutator reads a diagonal vertex. [Research issue #1406](https://github.com/the-omega-institute/trureturing-experiments/issues/1406) · [Staggered scalar Ward coupling](../offshell-staggered-ward/README.md)

## Hypotheses and proof

Take positive spacings \(a_\mu\) and \(\eta=\operatorname{diag}(-1,1,1,1)\). The scalar \(\phi\) lives at vertices, the label \(\xi^\mu\) at \(\mu\)-edge midpoints, and \(h_{\mu\nu}\) at the half-grid location with offsets in directions \(\mu\) and \(\nu\) added modulo one full step. Diagonal metric components are therefore at vertices. The midpoint difference \(\Delta_\mu\) uses the two shifts by \(\pm a_\mu e_\mu/2\), divided by \(a_\mu\). It toggles the half-offset in direction \(\mu\).

Let \(X_\xi\) be a \(C^1\) configuration-space generator on \((h,\phi)\) for each fixed edge label. At \(h=0\), require
\[
 X_\xi^h(0,\phi)_{\mu\nu}
 = (K\xi)_{\mu\nu}=\Delta_\mu\xi_\nu+\Delta_\nu\xi_\mu,\qquad
 X_\xi^\phi(0,\phi)=R_\xi\phi ,
\]
for all scalar configurations \(\phi\), with the index lowered by \(\eta\). The improved Ward generator at a vertex \(p\) is
\[
 (R_\xi\phi)(p)=
 \sum_\mu\frac{\xi^\mu_+(\phi(p+a_\mu e_\mu)-\phi(p))+
                    \xi^\mu_-(\phi(p)-\phi(p-a_\mu e_\mu))}{2a_\mu},
 \qquad
 \xi^\mu_\pm=\xi^\mu(p\pm a_\mu e_\mu/2).
\]
Assume an integer radius \(R\ge0\) bounds the metric dependence of the scalar generator at \(p\). Thus \(X_\xi^\phi(h,\phi)(p)\) depends on \(h_{\mu\nu}(q)\) only at the actual component locations \(q\) with \(\max_\mu |q_\mu-p_\mu|/a_\mu\le R\). To test a uniform finite-range extension on periodic lattices, the radius is fixed independently of the periods.

Choose two spatial axes \(x,y\), and set the witness vertex to \(p=0\). Use labels on the box of radius \(R+2\) with
\[
 \xi^x=1,\qquad \eta^x=-y,\qquad \eta^y=x,
\]
and with all other components zero. In this display \(\eta^\mu\) is the rotation label and \(x,y\) are the physical edge-midpoint coordinates. Extend both labels by zero outside the box. On a periodic lattice take each period \(N_\mu>2(R+2)\) in full steps so the box lies in one chart. Every metric sample in the radius-\(R\) neighborhood uses only label samples in the box. The diagonal derivatives of both labels vanish there. On a mixed \(xy\) location, \(\Delta_x\eta_y=1\) and \(\Delta_y\eta_x=-1\). The other mixed components vanish. Hence \(K\xi\) and \(K\eta\) both vanish throughout the metric-dependence box of the generator at the witness vertex.

In the scalar stencil around that vertex the operators reduce to
\[
 R_\xi=D_x^c,\qquad R_\eta=-yD_x^c+xD_y^c,\qquad
 D_\mu^c=\frac{S_\mu-S_\mu^{-1}}{2a_\mu},
\]
where \(S_\mu\) shifts a vertex field by a full step. The operator commutator in the order \(R_\xi R_\eta-R_\eta R_\xi\) is \(A_xD_y^c\), with \(A_x=(S_x+S_x^{-1})/2\), since \([D_x^c,x]=A_x\). Its coefficient at \(a_x e_x+a_y e_y\) is \(1/(4a_y)\).

At \((h,\phi)=(0,\delta_{a_xe_x+a_ye_y})\) the terms in the configuration-space commutator that differentiate \(X^\phi\) in \(h\) vanish by locality and \(K\xi=K\eta=0\) in the dependence box. The terms that differentiate in \(\phi\) give the flat scalar commutator, with a minus sign for the convention \(DX_\eta[X_\xi]-DX_\xi[X_\eta]\). Its value is nonzero at the witness vertex. For any proposed bracket label \(\zeta\), even one depending on the configuration or on distant label values, \(X_\zeta^\phi(0,\phi)(0)\) uses only the vertex and its axis neighbors. The diagonal delta vanishes at all of them, so the commutator cannot equal \(X_\zeta\) at this configuration. The proof applies for every finite dependence radius and every positive choice of spacings.

The same stencil test can use values of the static polynomial
\[
 \phi(x,y)=x^2 y-y^3/3+a_y^2 y/3 .
\]
The staggered wave operator gives \(2y-2y=0\) on the uncut polynomial. Its values at the witness vertex and all its axis neighbors are zero. Since \(D_y^c\phi=x^2-y^2\), the commutator at the vertex is \(A_xD_y^c\phi(0)=a_x^2\). This tests the flat free massless scalar equation. The closure claim concerns the configuration-space generators with their prescribed flat values, and the coupled solution manifold lies outside its scope.

## Exact replay

The standard-library replay uses doubled integer coordinates to visit each metric component on its actual half-grid. It checks radii \(0,1,3\) on periodic patches with anisotropic spacings \((a_t,a_x,a_y,a_z)=(5/4,2,3/2,7/3)\). Both supported labels have vanishing metric variation at every component location inside each tested radius and have nonzero metric variation at appropriate patch boundaries. The scalar commutator gives \(1/6\) on the diagonal delta and \(4\) on the harmonic polynomial, whose stencil equation is checked in the interior of the patch. The argument above supplies the quantifier over arbitrary radii and spacings.

~~~sh
python3 experiments/quantum-geometry/local-killing-closure/ch39-local-killing-closure.py
~~~
