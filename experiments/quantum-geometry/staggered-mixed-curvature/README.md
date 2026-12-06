# A staggered curvature coupling at the unequal-mass resonance

A local cubic built from a spatial component of linearized curvature gives a conserved mixed source on the staggered lattice. It has an exact nonzero transverse-traceless (TT) coefficient on the period-four unequal-mass resonance. The construction uses fixed lattice axes and the linear gauge rule with inert scalars. [Research issue #1509](https://github.com/the-omega-institute/trureturing-experiments/issues/1509) · [Unequal-mass resonance](https://github.com/the-omega-institute/trureturing-experiments/pull/1508)

## The curvature and its adjoint source

Let \(D_i\) be the centered half-grid difference with spacing \(a_i\), mapping one parity to the opposite parity along axis \(i\). The two translations in each difference commute with the translations in every other direction. Diagonal metric components live at vertices and \(h_{xy}\) lives at the offset with both \(x\) and \(y\) half shifts. Thus the three terms in
\[
 \mathcal R_{xyxy}(h)=D_xD_yh_{xy}-\tfrac12 D_y^2h_{xx}-\tfrac12 D_x^2h_{yy}
\]
all live at vertices. Under \( \delta h_{ij}=D_i\xi_j+D_j\xi_i\), the four contributions to \(\delta\mathcal R\) cancel because the differences commute. The same cancellation gives gauge invariance of the continuum linearized Riemann tensor. [Carroll, Lecture Notes on General Relativity, §6](https://arxiv.org/abs/gr-qc/9712019)

For vertex data \(F=\phi_h\phi_l\), use the cubic \(\sum F\mathcal R_{xyxy}(h)\), with the vertex sum over the periodic grid. The counting pairing makes each \(D_i\) skew-adjoint between its two parities. With the full symmetric-tensor pairing the adjoint source has entries
\[
 J_{xx}=-\tfrac12D_y^2F,\qquad J_{yy}=-\tfrac12 D_x^2F,\qquad
 J_{xy}=J_{yx}=\tfrac12D_xD_yF .
\]
Every component of \(\sum_i D_iJ_{ij}\) is identically zero for arbitrary \(F\). The divergence identity is off shell, so it applies to both species independently of their masses. Its spatial stencil contains only the shifts of the displayed second differences.

## The resonant matrix element

Use the momenta and spacings of #1508. The scalar spatial phases sum to \(k=(\pi,0,0)\), \(a_x=4\), and \(F\) is its vertex Fourier character. Hence \(D_y F=0\), \(D_x^2 F=-4F/a_x^2\), and \(J_{yy}=F/8\). The unit plus polarization \(\operatorname{diag}(0,1,-1)/\sqrt{2}\) reads \(1/(8\sqrt{2})\) before the overall coupling and oscillator normalizations. The cross polarization reads zero. For the heavy annihilation, light creation and TT creation placement, the time-step multiplier is one by the phase identity from #1508. The construction matches the tested plus coefficient at this momentum. The two tensors are defined by different symbols, with different responses at other momenta. [Exact phase match and half-grid conventions](https://github.com/the-omega-institute/trureturing-experiments/pull/1508)

## Continuum restriction

Consider a symmetric continuum tensor built from only the heavy incoming momentum \(p\), the outgoing null momentum \(k\), and the Minkowski metric \(\eta\), with scalar coefficient functions. Write
\[
 T^{\mu\nu}=A p^\mu p^\nu+B(p^\mu k^\nu+k^\mu p^\nu)
             +C k^\mu k^\nu+D\eta^{\mu\nu}.
\]
With signature \((-+++)\) and \(p-k\) on the light scalar shell, \(2p\cdot k=-(m_h^2-m_l^2)\ne0\). In \(k_\mu T^{\mu\nu}\), the coefficient of \(p^\nu\) is \(A(p\cdot k)\). Conservation forces \(A=0\) by independence of \(p,k\). All remaining terms contract to zero against a traceless polarization transverse to \(k\). The lattice vertex uses two fixed spatial directions in addition to the momenta. Establishing a nonlinear transformation and a Lorentz-invariant continuum limit remains open. [Kim and Shim, unequal-mass three-point amplitudes, Appendix B.2](https://doi.org/10.1007/JHEP02(2021)217)
