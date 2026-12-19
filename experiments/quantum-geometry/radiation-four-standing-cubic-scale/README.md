# Compact precritical exclusion at the four-standing cubic scale

The weak endpoint kernel of the actual four-standing radiation Hamiltonian has vanishing norm on compact cubic-scale regions whose leading rays stay finite through the critical reading. This covers every compact region of either negative-cubic half-line, with an operator norm bound of order \(h^{1/6}\) for \(h\) the distance to the critical reading.

Let \(c\) be the first critical reading in the analytic drift clock and \(A(t)\) the full Weyl generator. Write \(U(t,s)\) for its strictly precritical unitary evolution, \(T_h=\operatorname{s\!-\!lim}_{t\uparrow c}U(c-h,t)\), and \(K_h=1-T_hT_h^*\). The limit \(T_h\) is an isometry by the fixed finite Hermite source derivative bound. The forward limit is \(T_h^*\) in the weak operator topology.

Choose one of the four oriented half-lines over the two certified quartic null rays. In a fixed canonical chart put that half-line at \(x>0,\eta=U=0\), where \(\eta\) is the longitudinal momentum and \(U\) contains three transverse canonical pairs. The fixed critical shear removes the \(x^2\eta U\) coefficient, so the exact critical quartic is
\[
 A_4(c)=-x^2(a\eta^2+B(U))+x C_3(\eta,U)+C_4(\eta,U),
 \qquad a>0,\quad B>0 .
\]
Here \(B\) is a definite quadratic and \(C_j\) are homogeneous normal polynomials of the indicated degrees. The signed \(x^3\) coefficient \(C\) of \(A_3(c)\) is nonzero and changes sign on reversal of the ray. Half-period translation gives the corresponding charts and equal signs on the other critical line. [Exact four-standing critical quartic and nonzero cubics](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md) · [Weak incoming endpoint](https://github.com/the-omega-institute/trureturing-experiments/blob/11c0ddfffa55402204e9b38343c3971eabdf2c14/experiments/quantum-geometry/radiation-four-standing-incoming-loss/README.md)

## Cubic scale and the transverse bracket

For a fixed source \(c-h\), use the rescaling
\[
 X=h^{2/3}x,\qquad P=h^{1/3}\eta,\qquad Q=h^{1/3}U,\qquad
 \tau=(t-c+h)/h,\qquad 0\le\tau<1 .
\]
The longitudinal Weyl parameter is \(h\) and the transverse Weyl parameter is \(h^{2/3}\). Write \(\mathcal D_h\) for the unitary dilation from physical to scaled Hilbert coordinates. In \(ih\partial_\tau\), the exact generator is \(H_h=h^2 A(c-h+h\tau)\) in these scaled variables. On fixed compact phase-space sets,
\[
 H_h=CX^3-aX^2P^2-X^2B(Q)+O(h^{1/3}).                         \tag{1}
\]
The bound includes every fixed spatial derivative and the first explicit \(\tau\) derivative of the remainder. For a physical monomial \(x^i\eta^j U^k\) the scaling factor is \(h^{2-(2i+j+k)/3}\). The degree-four rows with \(i=4,3\) vanish at the critical reading, so they gain an additional \(h\) and have exponents \(1/3,2/3\). The \(i=2\) row has the shown critical quadratic and lower-order coefficient variations. The remaining quartic rows have exponents \(1/3,2/3\). The cubic \(i=3\) row gives \(C X^3\). Every other cubic row gains at least \(h^{1/3}\), and rows of degree at most two gain at least \(h^{2/3}\). This includes the free and Weyl ordering terms. Explicit time differentiation gains one \(h\) in each physical coefficient.

In a compact chart with \(X>0\), put
\[
 H_{h,0}=H_h(\tau,X,P,0),\qquad j_h=-\frac{H_h-H_{h,0}}{X^2}.
\]
Then \(j_h=B(Q)+O(h^{1/3})\) with the same differentiated bounds. The transverse Poisson bracket \(\{j_h,H_h\}_Q\) vanishes exactly, since \(H_h=H_{h,0}-X^2j_h\). For the material derivative \(D_h=\partial_\tau+\{\cdot,H_h\}_{X,P}+h^{-1/3}\{\cdot,H_h\}_Q\), the slow rows are therefore
\[
 \begin{split}
 D_hX&=-2a X^2P+O(h^{1/3}),\\
 D_hP&=-3CX^2+2a XP^2+2Xj_h+O(h^{1/3}),\\
 D_hj_h&=O(h^{1/3}).
 \end{split}                                                    \tag{2}
\]
The last line uses the exact fast bracket cancellation before differentiating the remainder. The leading slow flow is the scalar Hamiltonian
\[
                 p_j(X,P)=CX^3-aX^2P^2-jX^2,\qquad \dot j=0 .   \tag{3}
\]

## Compact transport to the weak endpoint

Let \(S\) be a compact initial set with \(X>0\). Project it to \((X,P,j)\) using \(j=B(Q)\). Suppose that the leading trajectories of (3) from a slightly larger neighborhood of that projection remain in a single compact chart with \(X>0\) throughout \([0,1]\). Choose a smooth cutoff \(\gamma_0(X,P,j)\) equal to one near the projection of \(S\) and supported in the larger neighborhood. Transport it by (3), keeping \(j\) constant. Thus \(0\le\gamma_\tau\le1\), it has uniformly bounded derivatives and compact support, and its leading material derivative is zero.

Use \(b_h(\tau,X,P,Q)=\gamma_\tau(X,P,j_h)\) with an additional compact \(Q\) cutoff. Choose its outer transition at a sufficiently large fixed radius in \(Q\). There the minimum eigenvalue of \(B\) and the estimate for \(j_h\) put \(j_h\) beyond the support of \(\gamma_\tau\), with a fixed margin. All derivatives of \(\gamma_\tau(X,P,j_h)\) vanish there. This guards against additional level components of the full polynomial \(j_h\) at unbounded \(Q\). If needed, a larger longitudinal guard extends the observable smoothly beyond the compact tube, also with its transition disjoint from the retained support. The resulting symbol is compact and has uniform differentiated bounds. It is equal to one on a neighborhood of \(S\) at \(\tau=0\), for small \(h\). Equation (2) gives \(D_h b_h=O(h^{1/3})\) in every bounded-derivative symbol seminorm, since all added guards have inactive transitions.

The exact Heisenberg derivative of \(b_h^w\) under \(H_h^w\) differs from \((D_h b_h)^w\) by the third-order Moyal terms. Higher terms vanish since the generator is polynomial of degree at most four. The largest contraction factor after division by \(h\) is \((h^{2/3})^3/h=h\). The differentiated symbols are bounded on the compact derivative support of \(b_h\), so the error is \(O(h)\) in operator norm by the bounded Weyl calculus after the separate semiclassical dilations. Thus the full derivative has norm \(O(h^{1/3})\). Centered coherent-state Gaussian comparison in the two semiclassical parameters also gives \(\|b_h^w\|\le1+Ch^{2/3}\), since \(0\le b_h\le1\). At every fixed strict \(h,\tau\), these physical Weyl observables are smoothing. The Heisenberg product rule along the original common graph-domain unitary flow is valid there. Integration of the bounded derivative and Hilbert density extend the estimate to any input.

For any fixed smooth test \(\rho\) supported in \(S\), let \(u=\mathcal D_h^{-1}\rho^w f\). At \(\tau=0\), \(b_h^w\) is identity on \(\rho^w f\) up to \(O(h^m)\|f\|\) for every \(m\), by separated Weyl products with the fixed plateau margin. At \(\tau=1\) the physical operator of \(b_h^w\) is compact for each fixed \(h\). Indeed the smooth compact symbol gives a Hilbert–Schmidt Weyl operator. Its norm continuity up to \(\tau=1\) follows from the same compact symbol bounds. Thus weak convergence of the actual trajectory to \(T_h^*u\) passes its quadratic expectation to this endpoint. Integration gives
\[
 \|u\|^2\le (1+Ch^{2/3})\|T_h^*u\|^2+Ch^{1/3}\|f\|^2 ,
\]
where \(\|u\|\le C_\rho\|f\|\). Since \(T_h\) is an isometry, \(\|K_hu\|^2=\|u\|^2-\|T_h^*u\|^2\). Therefore
\[
          \big\|K_h\mathcal D_h^{-1}\rho^w\big\|
                                 \le C_\rho h^{1/6}.             \tag{4}
\]
This estimate applies on the full input Hilbert space. In particular the transported state of a fixed kernel vector at an earlier source lies in \(\operatorname{ran}K_h\), by strict composition and its weak endpoint identity. Taking adjoints in (4) excludes its localized norm. The same conclusion holds for coherent-state mass inside such a compact tube, using a larger smooth cutoff equal to one near that compact set and Gaussian comparison in the scaled parameters.

## The negative-cubic orientations

If \(C<0\) and \(j\ge0\), the conserved energy in (3) gives
\[
                     -p_j=|C|X^3+a(XP)^2+jX^2 .
\]
It bounds both \(X\) and \(XP\). The equation \(d\log X/d\tau=-2a XP\) gives a positive lower bound on \(X\) whenever \(X(0)>0\), on any finite time interval. This also bounds \(P\), so the trajectory extends through \(\tau=1\). All these bounds are uniform for the given compact initial data. A small enlargement across \(j=0\) preserves the compact tube by finite-time continuous dependence. Equivalently a bounded negative \(jX^2\) is absorbed by a small fraction of \(|C|X^3\) and a constant. Hence (4) holds for every compact test away from \(X=0\) on the negative-cubic orientations.

For \(C>0\), a ray with \(XP<0\) on the unbounded component of its energy curve is on the outward branch. If \(e=p_j\), its time to infinity is
\[
             \int_{X(0)}^\infty
                \frac{d\xi}{2\sqrt a\,\xi\sqrt{C\xi^3-j\xi^2-e}} .
\]
This follows from \((XP)^2=(CX^3-jX^2-e)/a\) and the equation for \(\log X\). The integral is finite on a strict outward branch. The regularity hypothesis of (4) covers the compact positive-cubic regions whose trajectories stay finite through the selected time interval. Escape along outward branches, the zero-position line, and unbounded cubic-scale variables remain open in the residual endpoint analysis.

## Replay

The replay checks the scaling exponents in (1) with rational arithmetic. It reconstructs the physical cubic and quartic rows using the pinned moving-well and threshold sources, including the lower Weyl terms. It evaluates the slow rows (2) on three mixed quadrature inputs, in both orientations and at two values of the scaled time, for each of four successive \(h\) values. These high-precision fixtures check the exact fast-bracket cancellation and illustrate the \(h^{1/3}\) slow-row remainder. The recorded maximum decreases from about \(4.95\cdot10^{-3}\) at \(h=10^{-9}\) to \(4.22\cdot10^{-6}\) at \(h=10^{-18}\). The operator bound (4) uses the written transport proof.

Run with Python and mpmath. The default paths use the published sibling experiment layout.

```sh
python ch39-radiation-four-standing-cubic-scale.py \
  --incoming ../radiation-four-standing-incoming-loss/ch39-radiation-four-standing-incoming-loss.py \
  --frozen ../radiation-four-standing-frozen-channels/ch39-radiation-four-standing-frozen-channels.py \
  --threshold ../radiation-four-standing-threshold/ch39-radiation-four-standing-threshold.py \
  --root-seed ../radiation-four-standing-threshold/root-seed.json \
  --two ../radiation-two-standing-drift/ch39-radiation-two-standing-drift.py
```
