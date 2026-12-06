# First-order staggered scalar–metric gauge invariance

On a periodic staggered spacetime grid the scalar stress admits an exact off-shell Ward identity. An on-shell-zero trace term makes the compensating lattice scalar transformation annihilate constants and approach the continuum scalar Lie derivative. Two adjacent edge transformations already produce a commutator outside the nearest-neighbor family at fixed metric. [Research issue #1402](https://github.com/the-omega-institute/trureturing-experiments/issues/1402) · [Staggered on-shell source](../staggered-point-split-source/README.md)

## The off-shell source

Use the component locations and the commuting staggered derivatives \(\delta_\mu\) of the staggered source. The real scalar and its Euler residual \(E=(\Box-m^2)\phi\) live at vertices. For a positively oriented \(\nu\)-edge with endpoints \(L,R\) and length \(a_\nu\), the bilocal identity gives
\[
 (\delta^\mu T_{\mu\nu})_{L R}
   =\frac{E_L\phi_R-E_R\phi_L}{2a_\nu}.
\]
Indeed, the opposite-shift and simultaneous-shift differences satisfy
\(A_\mu B_\mu=((\delta_\mu^x)^2-(\delta_\mu^y)^2)/2\). The mass terms in the difference of the two factors cancel algebraically, and the double-difference improvement in \(T\) has zero divergence. No equation for \(\phi\) is imposed.

Modify the stress at the vertex diagonal by
\[
 T'_{\mu\nu}=T_{\mu\nu}+\tfrac12\eta_{\mu\nu}\phi E .
\]
The modified divergence is the arithmetic mean of the vertex residuals times the edge difference of the field,
\[
 (\delta^\mu T'_{\mu\nu})_{L R}
   =\frac{E_L+E_R}{2}\frac{\phi_R-\phi_L}{a_\nu}.
\]
This leaves the original source on solutions, including its open-space charge and null coefficients.

## First-order action identity

Use \(S_0=\tfrac12\langle\phi,(\Box-m^2)\phi\rangle\) and \(S_1=\tfrac12\sum_{\mu,\nu}\langle h_{\mu\nu},(T')^{\mu\nu}\rangle\). The sums are on the correct grid for each tensor component. All use the same cell volume. Vary \(h_{\mu\nu}\) by \(\delta_\mu\xi_\nu+\delta_\nu\xi_\mu\). Summation by parts and symmetry give \(\delta_hS_1=-\sum_\nu\langle\xi^\nu,\delta^\mu T'_{\mu\nu}\rangle\). At vertex \(x\) the edge formula groups the coefficient of \(E_x\) into
\[
 (R_\xi\phi)(x)
  =\sum_\nu\frac{
     \xi^\nu(x+a_\nu e_\nu/2)\,[\phi(x+a_\nu e_\nu)-\phi(x)]
    -\xi^\nu(x-a_\nu e_\nu/2)\,[\phi(x-a_\nu e_\nu)-\phi(x)]
   }{2a_\nu}.
\]
Self-adjointness of the Klein–Gordon stencil gives \(\delta_\phi S_0=\langle E,R_\xi\phi\rangle\) for the variation \(R_\xi\phi\). Thus the coefficient of \(\kappa\) in the variation of \(S_0+\kappa S_1\) vanishes when the scalar varies by \(\kappa R_\xi\phi\). The flat quadratic spin-two action may be added because it already has the staggered displacement symmetry.

For smooth periodic inputs, Taylor expansion at the vertex yields \(R_\xi\phi=\xi^\nu\partial_\nu\phi+O(\sum_\nu a_\nu^2)\) with bounded derivatives on the refined meshes. The terms with the two edge labels cancel the first-order error. The unmodified \(T\) would give the same formula with the two central \(\phi(x)\) terms omitted. Its continuum transformation includes \((\partial_\nu\xi^\nu)\phi/2\). Equivalently, the trace improvement arises to first order from the field redefinition \(\phi_{\mathrm{old}}=(1+\kappa\,\operatorname{tr}_\eta h/4)\phi\) in \(S_0\). [Continuum Pauli–Fierz theory with scalar matter, Boulanger et al., section 9](https://arxiv.org/abs/hep-th/0007220)

## Fixed-metric commutator

A unit label on \(i\to i+1\) acts as
\(R_i=(e_i+e_{i+1})(e_{i+1}-e_i)^{\mathsf T}/(2a)\) on a coordinate line of spacing \(a\). On a line of period at least four, take \(\xi\) supported on \(0\to1\), \(\zeta\) on \(1\to2\), and \(\phi=e_2\). The \(0\) component of \((R_\xi R_\zeta-R_\zeta R_\xi)\phi\) is \(1/(4a^2)\). Every \(R_\lambda\phi\) has zero \(0\) component, since \(\phi\) vanishes at that vertex and its nearest neighbors. The fixed-metric family therefore fails closure even when \(\lambda\) may use arbitrary edge labels. Higher-order transformations depending on the metric and coupled nonlinear evolution remain open. [A field-dependent one-dimensional metric model](https://github.com/the-omega-institute/trureturing-experiments/issues/1399)

## Exact replay

The replay uses a \((5,3,3,3)\) periodic grid, unequal positive spacings, mass \(2/3\) and nonzero Euler residuals. It tests both divergence identities on all 540 oriented edges, the direct tensor-pairing Ward identity before and after the trace improvement, constant scalar inputs, and the two-edge commutator.

~~~sh
python3 experiments/quantum-geometry/offshell-staggered-ward/ch39-offshell-staggered-ward.py
~~~
