# Static gravitational flux on the open centered lattice

On the infinite spatial lattice, the centered linearized equation admits a decaying static response to a compactly supported prescribed energy density. It carries eight independent parity fluxes. Equal total masses can give distinct leading pointwise tidal fields. An average over one \(2\times2\times2\) block restores the continuum monopole of the total mass. [Research issue #1335](https://github.com/the-omega-institute/trureturing-experiments/issues/1335) · [The compact spatial constraint](../scalar-zero-mode-energy/README.md)

## Static source and exact flux

Take spatial sites \(x\in a\mathbb Z^3\), \(a>0\), and use \(\eta=\operatorname{diag}(-1,1,1,1)\). The full static source has \(T_{00}=f(x)\) and all other components zero. The real function \(f\) has finite support. This source is conserved for any centered time step because it is constant in time. With the normalization \(E(H)=T\) for the trace-reversed perturbation \(H\), set \(H_{00}=u(x)\) and the other components to zero. Then \(D^\mu H_{\mu\nu}=0\), and the equation is
\[
 L u=f,\qquad
 L=-\sum_{i=1}^3D_i^2,\qquad
 D_i u(x)=\frac{u(x+a e_i)-u(x-a e_i)}{2a}.
\]
Here \(D_i^2\) is the composition of two centered differences. It connects \(x\) to \(x\pm2a e_i\). The equation restricts to the ordinary positive nearest-neighbor Laplacian of step \(b=2a\) on each coset \(\Lambda_\sigma=a(\sigma+2\mathbb Z^3)\) for \(\sigma\in\{0,1\}^3\).

Define the fine-grid mass in that coset by \(M_\sigma=a^3\sum_{y\in\Lambda_\sigma} f(y)\). For a finite \(V\subset\Lambda_\sigma\), write \(\partial V\) for the coarse oriented nearest-neighbor edges \((x,y)\) with \(x\in V\) and \(y\notin V\). Summing its difference equation yields
\[
 \sum_{(x,y)\in\partial V} b\,[u(x)-u(y)]=b^3\sum_{x\in V} f(x).
\]
Interior contributions cancel in opposite pairs. When \(V\) contains the source in its coset, the right side is \(8M_\sigma\) independently of the shape of \(V\). With even fine-grid periods in every direction, each parity coset closes periodically and its boundary sum vanishes. This gives the static compatibility condition in each coset.

## Decay and the electric curvature

Let \(\Gamma\) be the Green function of the positive unit-step simple cubic Laplacian, with a unit source at the origin. Set \(G_b(z)=b^{-1}\Gamma(z/b)\) for \(z\in b\mathbb Z^3\), so \(LG_b=b^{-3}\delta_0\) on a coarse grid. The decaying solution on each coset is
\[
 u(x)=b^3\sum_{y\in\Lambda_\sigma} f(y)G_b(x-y),\qquad x\in\Lambda_\sigma.
\]
Uniqueness in the class of decaying scalar solutions follows by applying the finite-box maximum principle to the difference and letting the box radius grow. The Green expansion is \(G_b(z)=g(z)+b^2 q(z)+O(b^4|z|^{-5})\) as \(|z|/b\to\infty\), where \(g(z)=1/(4\pi|z|)\) and \(q\) is smooth off zero and homogeneous of degree \(-3\). This is the rescaling of the two-term expansion for the cubic lattice. [Martinsson and Rodin, Example 1.1 and Theorem 2.3](https://doi.org/10.1098/rspa.2002.0985)

Trace reversal gives \(h_{00}=u/2\). With the sign convention \(R_{0i0j}=-D_iD_j h_{00}/2\) for a static perturbation, the electric curvature here is \(-D_iD_j u/4\). The full linearized curvature formula is invariant under \(h_{\mu\nu}\mapsto h_{\mu\nu}+D_\mu \xi_\nu+D_\nu \xi_\mu\), since the centered differences commute. At a point of parity \(\sigma\), all entries in the stencil for \(D_iD_j u\) sample \(\Lambda_{\sigma\oplus e_i\oplus e_j}\). The two flips cancel when \(i=j\).

For \(|x-y|\gg a\), Taylor expansion of the smooth leading term across the stencil gives \(\partial_i\partial_j g(x-y)\) with error \(O(a^2|x-y|^{-5})\). The stencil of \(b^2q\) is \(O(b^2|x-y|^{-5})\) by the bound on its second derivatives. The four translated lattice remainders, divided by \(4a^2\), are \(O(b^4a^{-2}|x-y|^{-5})\). These expansions only evaluate \(G_b\) at offsets in \(b\mathbb Z^3\). Summing the leading term against the finite source, then replacing \(x-y\) by \(x\), gives
\[
 R_{0i0j}(x)=
 -2 M_{\sigma\oplus e_i\oplus e_j}\,\partial_i\partial_j g(x)+O(|x|^{-4})
 \quad (x\in\Lambda_\sigma).
\]
The error allows a nonzero source dipole. With \(M_{\rm tot}=\sum_\sigma M_\sigma\), the average over the eight offsets \(a\delta\), \(\delta\in\{0,1\}^3\), is
\[
 \frac18\sum_{\delta\in\{0,1\}^3}R_{0i0j}(x+a\delta)
 =-\frac{M_{\rm tot}}4\,\partial_i\partial_j g(x)+O(|x|^{-4}).
\]
Changing the evaluation point within this block changes the leading Hessian by \(O(a|x|^{-4})\). In particular, for positive total mass, a source concentrated in one coset and a source placing equal mass in each coset have the same averaged monopole and different raw monopole responses. Along any direction where the specified Hessian component is nonzero, the two leading amplitudes differ on every coset.

## Exact replay

The replay gives every coarse coset a radius-one cube with zero exterior values and \(a=1\). A central mass \(M_\sigma\) has the four potential levels \((44,10,4,2)M_\sigma/51\), indexed by the number of nonzero cube coordinates. The discrete equation is checked at all \(8\cdot27\) interior sites. One fixture places unit mass at the fine origin and a second distributes the same mass equally across all eight fine parities. Their flux vectors are \((8,0,\ldots,0)\) and \((1,\ldots,1)\). The replay also checks that mixed tidal components read the flipped parity, while diagonal components keep the original parity. The finite cube is a test of the exact local identities. The infinite-grid asymptotic estimate uses the Green expansion above.

The input here is a prescribed static density. Generating it from the chapter's coupled quantum matter dynamics and deriving nonlinear backreaction remain open.

~~~sh
python3 experiments/quantum-geometry/open-static-parity/ch39-open-static-parity.py
~~~
