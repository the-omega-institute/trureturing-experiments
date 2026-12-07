# Short-wave mixing in the clock-slice Ricci model

The flat clock vacuum can have stable scalar, tensor and matter frequencies. At initial data with a nonzero matter gradient, the mixed spatial Ricci coupling adds a third-order spatial term to the frozen trace–matter symbol. For the specified action with only second-order diagonal spatial stiffness, one frozen growth rate increases as the wave number to the power \(3/2\). [Clock vacuum spectrum](https://github.com/the-omega-institute/trureturing-experiments/pull/1525) · [Exact compact constraint data](https://github.com/the-omega-institute/trureturing-experiments/pull/1531) · [Research issue #1532](https://github.com/the-omega-institute/trureturing-experiments/issues/1532)

## Frozen scalar–matter block

Use the two-derivative clock with coefficients \(a,b,c,f\) as in the compact initial-data construction and the vertex
\(\lambda\mathcal R^{ij}\partial_i\phi_h\partial_j\phi_l\). Assume \(a,c>0,\ 0<f<2c,\ D=a+b\ne0,\ S/D>0\), where \(S=a+3b\). Freeze the coefficients at a smooth initial point with positive lapse and zero background matter normal velocities. Set the shift to zero at the point, use an orthonormal spatial frame and measure time in local lapse units. Write \(\eta=k/|k|\), \(r=|k|\) and \(G_A=\partial\bar\phi_A\) in this frame. Choose the scalar spatial gauge in which \(\delta\gamma_{ij}=2\zeta\delta_{ij}+h_{ij}^{\rm TT}\) for this nonzero Fourier mode.

The principal Ricci tensor of the scalar trace is \(r^2(\eta_i\eta_j+\delta_{ij})\zeta\). Insert one background gradient and the derivative \(ik_j\delta\phi\) of one scalar perturbation. The third-order part of the Lagrangian symbol couples the trace to matter through
\[
 2i\lambda r^3\zeta^*
   \left[(G_h\cdot\eta)\delta\phi_l+(G_l\cdot\eta)\delta\phi_h\right],
\]
with the real pairing of the Fourier modes understood. The same contraction on \(h^{\rm TT}\) vanishes because \(k_jh^{ij}_{\rm TT}=0\). The coefficient can also be obtained by integrating the mixed variation by parts and using \(\partial_j\delta\mathcal R^{ij}=\tfrac12\partial^i\delta\mathcal R\). In the example of #1531, the two profiles vary along \(x\) and their gradients are both nonzero at \(x=\pi/3\). Taking \(\eta\) in that direction makes the stated coefficient nonzero for \(\lambda\ne0\).

The linear shift constraint derives from the kinetic terms. Its principal quadratic operator has order two in \(r\). It gives the leading reduced trace kinetic coefficient \(A=2aS/D>0\), with TT and matter kinetic coefficients also positive. With zero background matter normal momenta, the shift's coupling to a matter velocity uses \(G_A\) and carries one spatial order less than its coupling to the metric velocity. The intrinsic-curvature vertex contains no shift or time derivatives. The lapse Hessian has leading coefficient \(f r^2\). Its linear spatial force has at most order \(r^2\) in metric perturbations and order \(r\) in the scalar perturbations. Eliminating the lapse therefore corrects the pure metric stiffness at order at most \(r^2\) and the mixed spatial stiffness at order at most \(r\). The couplings to a background extrinsic curvature enter the lapse force at order zero in \(r\) times a velocity. These corrections leave both the leading kinetic matrix and the order-three spatial term in place.

With respect to real orthonormal sine and cosine quadratures, let \(v=(2\lambda G_l\cdot\eta,2\lambda G_h\cdot\eta)\). The leading Hermitian stiffness, after normalizing the scalar and matter kinetic coefficients, has one positive and one negative eigenvalue of magnitude \(r^3\|v\|/\sqrt{2A}\), with all other eigenvalues zero at order three. The second-order diagonal terms and kinetic corrections are lower order in the principal pencil with \(\omega\) of order \(r^{3/2}\). For \(v\ne0\), the negative frequency-square branch gives frozen exponential growth of rate \((\|v\|/\sqrt{2A})^{1/2}r^{3/2}\) to leading order. The result is a frozen-coefficient instability of the specified action extended to arbitrarily large \(r\).

## A scalar-curvature square test

Adding \(-g\mathcal R^2\) to the Lagrangian with \(g>0\) adds \(16g r^4|\zeta|^2\) to the potential energy, since \(\delta\mathcal R=4r^2\zeta\). In the convention \(E=\tfrac12 X^*MX\), this adds \(32g r^4\) to the trace diagonal of \(M\). It leaves the flat TT quadratic symbol and the mixed cubic vertex intact. For the frozen leading potential block, let \(M_2\) be the positive second-order stiffness matrix of the fields other than the trace, and let \(v\) denote the order-three mixing vector in that same basis, with zero tensor components. Eliminating that block in the potential alone gives the leading trace coefficient \(32g-v^*M_2^{-1}v\), multiplying \(r^4\). A strictly positive coefficient restores positivity at high frequency in this symbol test. The replay verifies this Schur complement in an exact rational example. The equality case depends on lower orders.

The modification concerns the principal symbol. The variable-coefficient initial-value problem, a gauge-closed lattice discretization, and an interacting quantum continuum limit remain open. [Higher spatial curvature terms in the ADM formulation](https://arxiv.org/pdf/1106.2131)

## Replay

The rational replay checks the third-order trace and TT contractions, the change of sign at high frequency, and the scalar-curvature square threshold in a fixed local symbol. Its illustrative stiffness entries are supplied coefficients.

~~~sh
python3 ch39-mixed-ricci-clock-symbol.py
~~~
