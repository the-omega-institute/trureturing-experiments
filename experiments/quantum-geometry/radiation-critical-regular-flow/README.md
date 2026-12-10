# Microlocal exclusion of the critical radiation record defect

The actual upper-shift critical defect operator \(Q_c\) is positive and its norm tends to one near the critical reading if the complementary physical record space is nonzero. We prove a quantitative constraint at the longitudinal critical scale \(x\sim h^{-3/4}\), \(\eta\sim h^{-1/4}\), where \(h\) is the time from criticality. In every compact phase-space region whose leading backward characteristics reach criticality within finite scaled coordinates, the corresponding actual states have small reverse atom. The estimate is uniform over transverse oscillator levels up to \(N=o(h^{-1/4})\). It rules out a putative critical entrance trajectory concentrated on these regions, despite the much larger occupation of this scale than the finite-band low-occupation exclusion.

[Actual two-standing coefficients and analytic drift](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Critical-source escaping packets](https://github.com/the-omega-institute/trureturing-experiments/blob/4f9e213020c59d34301d5b2dfe41389a808a84f5/experiments/quantum-geometry/radiation-coupled-critical-packets/README.md) · [Critical record complement](https://github.com/the-omega-institute/trureturing-experiments/issues/2553)

## Uniform finite-occupation constraint on an entrance path

A nonzero vector in the critical complementary record space determines a bounded weak-zero entrance path \(u(c+h)\) with a positive limiting norm, by the strict record transport construction. The actual real quartic and all its lower terms have fixed total-occupation bandwidth at most four and satisfy
\[
 \|A(t)P_K\|\le C(K+1)^2,\qquad A(t)P_K=P_{K+4}A(t)P_K,
\]
uniformly on the compact drift interval, where \(P_K\) is the projection onto total occupation at most \(K\). This follows directly from the ladder-letter matrix bounds for degree at most four. Write \(M_0=\sup_h\|u(c+h)\|\). The finite-test homogeneous equation with zero weak entrance value gives
\[
 P_j u(c+h)=-i\int_c^{c+h} P_j A(t)P_{j+4}u(t)\,dt.
\]
Each finite-test derivative is bounded, so its absolutely continuous representative extends to \(c\) with zero initial value. Iterating this identity \(n\) times and using the volume \(h^n/n!\) of the ordered integration simplex yields
\[
 \|P_Ku(c+h)\|\le M_0\,\frac{(Ch)^n}{n!}
                 \prod_{j=0}^{n-1}(K+4j+1)^2 .
\]
Choose \(b=(200e(C+1))^{-1}\), \(0<h\le b/2\), and \(K=n=\lfloor b/h\rfloor\). Then \(n\ge b/(2h)\), \(K+4j+1\le6b/h\) for \(j<n\), and \(n!\ge(n/e)^n\). Consequently
\[
 \boxed{\|P_{\lfloor b/h\rfloor}u(c+h)\|\le
       M_0(72eCb)^n\le M_0 e^{-b\log 2/(2h)}.}
\]
This strengthens the earlier inverse-occupation lower constraint to an exponential bound on the low-occupation component. A bounded entrance path with a positive limiting norm therefore cannot have any fixed positive fraction of that norm at total occupation below \(b/h\) as \(h\downarrow0\). The longitudinal critical scale addressed below has larger occupation of order \(h^{-3/2}\).

## Actual scaled polynomial on finitely many transverse levels

Use the increasing analytic time of the two-standing drift theorem, including its scalar addition. Put the first critical reading at \(c\). The fixed longitudinal canonical shear from the critical-packet construction places the repeated second-mode characteristic at slope zero. In its canonical coordinates \((x,\eta)\) and the transverse pair \(U\), the pure longitudinal quartic is \(x^4 f(t,\eta/x)\), where
\[
 f(c,0)=f_y(c,0)=0,\quad f_t(c,0)=\kappa>0,\quad
 f_{yy}(c,0)=-2a<0.
\]
The mixed transverse quadratic at the repeated root is negative definite. Write it as \(x^2 B_0(U)\). Its ordinary Weyl quantization is unitarily equivalent by a fixed linear symplectic transformation to a negative one-dimensional oscillator. Fix its normalized Hermite eigenstates \(\phi_n\) and real eigenvalues \(b_n\), with \(b_m-b_n=-\omega_\perp(m-n)\), \(\omega_\perp>0\). The fixed linear transformation follows from diagonalization of the definite real quadratic form and its implementation by a chirp and dilation. Any polynomial in the old transverse pair remains of the same degree in the transformed oscillator letters.

For \(h>0\) put \(t=c+h\tau\) with \(0\le\tau\le1\), and apply the unitary longitudinal position dilation
\[
 (\mathcal D_h u)(X)=h^{-3/8}u(h^{-3/4}X),\qquad
 x=h^{-3/4}X,\quad \eta=h^{-1/4}P,\qquad P=hD_X.
\]
Keep the transverse Hilbert coordinates unscaled. The actual scaled equation is \(ih\partial_\tau v=P_h^w v\), where \(P_h\) is the full physical symbol multiplied by \(h^2\) and expressed in these coordinates. Its Weyl quantization parameter in \((X,P)\) is \(h\), and in the transverse pair it remains one.

For bounded \((X,P)\) and \(\tau\), the resulting expansion, as a matrix of longitudinal symbols in the fixed transverse oscillator basis, is
\[
 P_h=p_0\,1+h^{1/2}D_1+hD_2+h^{5/4}D_{5/4}+\mathcal E_h,
 \qquad p_0(\tau,X,P)=\kappa\tau X^4-aX^2P^2. \tag{1}
\]
Here \(D_1\) is diagonal in \(n\), namely a scalar longitudinal symbol plus \(X^2 B_0^w\). Both \(D_2,D_{5/4}\) are Hermitian matrices formed by scalar or quadratic transverse operators with smooth real-time coefficients. To verify (1), a monomial \(x^j\eta^k\) with coefficient vanishing to order \(l\) at criticality has the factor \(h^{2-3j/4-k/4+l}\) after the dilation. The following table retains the terms relevant to the first correction.

| Actual terms | First possible scaled order |
|---|---:|
| \(x^4\), \(x^2\eta^2\) | \(1\) (order \(h^0\)) |
| \(x^3\eta\), \(x\eta^3\), \(x^2B_0(U)\), scalar quadratic \(x^2\) | \(h^{1/2}\) |
| next coefficient of \(x^4\), \(x^2\eta^2\), and \(\eta^4,x\eta C(U)\), scalar quadratic \(x\eta\) | \(h\) |
| cubic \(x T(U)\), scalar linear \(x\) | \(h^{5/4}\) |
| \(\eta^2D(U)\), scalar quadratic \(\eta^2\), next coefficient of \(x^2B(U)\) | \(h^{3/2}\) |
| cubic \(\eta S(U)\), scalar linear \(\eta\) | \(h^{7/4}\) |
| transverse quartic, transverse quadratic, scalar constant | \(h^2\) |

The actual cubic has transverse degree two and longitudinal degree one. The quartic has transverse degrees zero, two and four. Conversion from pure Wick ordering to Weyl preserves these parity restrictions and supplies the indicated lower terms. The two critical vanishings are precisely the first coefficient of \(x^4\) and of \(x^3\eta\). These justify their orders in the table. Taylor expansion of the remaining analytic coefficients at \(c\) gives parameter-uniform bounds with all fixed longitudinal derivatives on compact regions.

For an integer \(N\), let \(\Pi_N\) project onto \(\phi_0,\ldots,\phi_N\), and set \(M=N+1\). On such levels or a fixed number of additional levels, scalar or quadratic transverse operators have matrix norms \(O(M)\), and quartic operators have norm \(O(M^2)\), from the exact oscillator ladder matrix elements. All such matrices have a bounded number of nonzero diagonals. In particular the restriction of \(\mathcal E_h\) to each such input range has symbol bounds
\[
 \|\partial^\beta_{X,P,\tau}\mathcal E_h\|_{\rm op}
 \le C_\beta(h^{3/2}M+h^2M^2).
 \tag{2}
\]
The range includes the few additional transverse levels reached by the polynomial. We use the actual unrestricted polynomial on the constructed approximate states.

## Uniform approximate reachability on a compact flow tube

Let \(\chi\in C_c^\infty(\mathbb R^2)\) be supported in \(X\ne0\). Suppose that every trajectory of \(p_0\), started at the support of \(\chi\) at time \(\tau=1\), exists back to \(\tau=0\), and the union of those trajectories remains in a compact subset of \(X\ne0\). A neighborhood of the terminal support has the same property by smooth finite-dimensional ODE dependence on this compact tube. Choose a larger compact flow tube with the same separation.

Assume \(h^{1/2}M^2\to0\). In this tube introduce the diagonal real scalar symbols
\[
 e_{n,h}=p_0+h^{1/2}D_{1,nn}+hD_{2,nn}+h^{5/4}D_{5/4,nn},
 \qquad 0\le n\le N.
\]
Their fixed-order derivatives differ from those of \(p_0\) by at most \(C_\beta h^{1/2}M=o(1)\). Their actual characteristic tubes lie in the larger chosen compact set for all small \(h\) by ordinary uniform ODE stability. Extend these symbols smoothly with a common compact phase-space cutoff, equal to one on that larger tube. Let \(S_{n,h}(\tau,1)\) denote the unitary scalar semiclassical evolution of the extended real symbol. It exists by bounded self-adjoint ordinary differential evolution in the Hilbert space, and preserves Schwartz functions at each fixed \(h\). Put \(S_h=\bigoplus_{n=0}^N S_{n,h}\).

We use finite-time semiclassical localization on this tube in the following operator form. For any cutoff \(\theta(\tau)\) equal to one on a neighborhood of all the characteristic tubes, the operator
\[
 (1-\theta(\tau)^w)S_{n,h}(\tau,1)\chi^w
\]
is \(O(h^L)\) in each fixed semiclassical weighted Sobolev norm, uniformly in \(n\le N\), for any integer \(L\). One construction chooses a compact terminal cutoff equal to one near \(\operatorname{supp}\chi\) and transports it by the scalar characteristic map. The successive symbols in the finite Heisenberg transport expansion solve linear transport equations along the same flow. Their sources from the finite Moyal expansion are supported in the transported terminal support. Truncate after arbitrarily many such terms. The Heisenberg remainder has arbitrarily high powers of \(h\) in each fixed weighted operator norm, by the smooth compact symbol bounds and the finite Weyl composition expansion. Integrating its conjugated equation over this bounded time proves the cutoff identity. Composition with \(\chi^w\) and \((1-\theta)^w\) then gives the stated localization. For the weighted bound, conjugating by fixed powers of the semiclassical oscillator scale \(1+X^2+(hD_X)^2\) gives a commutator divided by \(h\) uniformly bounded relative to that scale, since the extended symbols have uniformly compact support and bounded derivatives. The weighted energy inequality gives uniform finite-time propagation constants. This construction uses only uniform finite symbol derivatives, hence its bounds are independent of the growing finite set of channel indices. These weighted estimates also control the unbounded polynomial factors of the actual generator in the region outside the chosen compact tube.

Within the tube the off-diagonal parts of \(D_j\) for \(j=2,5/4\) can be removed by a small matrix correction. For \(m\ne n\) put
\[
 C_{j,mn}=-\frac{D_{j,mn}}{X^2(b_m-b_n)},\qquad C_{j,nn}=0.
\]
Use a smooth compact cutoff equal to one on the tube to define them globally, away from \(X=0\). They have finite band and symbol derivatives bounded by \(C_\beta M\) on the retained and nearby levels. The denominator is separated from zero because \(\omega_\perp>0\) and the tube is separated from \(X=0\). The matrices are anti-Hermitian. Write
\[
 J_h(\tau)=1+h^{1/2} C_2(\tau)^w+
                        h^{3/4} C_{5/4}(\tau)^w.
 \tag{3}
\]
It maps the input levels to at most two additional levels and has \(\|(J_h-1)\Pi_N\|\le C h^{1/2}M\). On the tube, with \(E_h\) the diagonal symbol whose entries are \(e_{n,h}\), the combination
\[
 P_h^w J_h - J_h E_h^w -ih\,\partial_\tau J_h
 \tag{4}
\]
has remainder \(O(h^{3/2}M^2)\) in norm on localized input states. Indeed the scalar leading symbol \(p_0\) has Weyl commutator \(O(h)\) with each smooth matrix correction. The \(h\) term in (4) is
\(D_2-\operatorname{diag}D_2+[D_1,C_2]\), pointwise zero. The \(h^{5/4}\) term is the analogous expression for \(D_{5/4}\). Replacing the pointwise products in these two expressions by Weyl products leaves one additional factor \(h\) in the symbol estimates. Products of \(hD_2\) with the \(h^{1/2}\) correction are \(O(h^{3/2}M^2)\). Terms involving \(\partial_\tau J_h\) have at least the factor \(h^{3/2}\). The remainder (2) has the required bound, including its product with (3), since \(h^{1/2}M\le1\) at small \(h\). All these multiplication and remainder estimates are operator norm bounds: the fixed-band transverse matrices give uniform bounds by row and column sums, and the longitudinal smooth compact symbol estimates are uniform Calderón–Vaillancourt bounds. Applying the weighted cutoff identity handles the difference from the true unrestricted polynomial outside the tube. Its coefficients and transverse norms have only polynomial growth in \(h^{-1},M\), absorbed by taking sufficiently many terms of the localization expansion.

Given an arbitrary scaled Hilbert vector \(F\), set \(F_0=(\chi^w\otimes\Pi_N)F\) and
\[
 v_h(\tau)=J_h(\tau)S_h(\tau,1)F_0.
\]
The terminal cutoff gives Schwartz longitudinal data for every fixed \(h\); the transverse span is finite. Thus \(v_h\) is a smooth Schwartz path at fixed \(h\). Formula (4), applied to the uniformly localized scalar evolution, proves
\[
 \|(P_h^w-ih\partial_\tau)v_h(\tau)\|
                  \le C h^{3/2}M^2\|F\|.
\]
The path satisfies \(\|v_h(0)\|\le\|F_0\|+C h^{1/2}M\|F\|\) and \(\|v_h(1)-F_0\|\le C h^{1/2}M\|F\|\). Returning to the physical coordinates and real time and using positive-shift Duhamel gives
\[
 \begin{split}
 \|\psi_h\|&\le\|f_h\|+\varepsilon_h\|F\|,\\
 \|V(c+h,c)\psi_h-f_h\|&\le\varepsilon_h\|F\|,\qquad
 f_h=\mathcal D_h^{-1}F_0,\qquad
 \psi_h=\mathcal D_h^{-1}v_h(0),\\
 \varepsilon_h&=C h^{1/2}M^2 .
 \end{split} \tag{5}
\]
The operator \(\mathcal D_h\) here includes the fixed canonical shear and the fixed transverse chart. At fixed \(h\) the Schwartz-path residual for the analytic lower shift converges in Hilbert norm to its real residual uniformly on the time interval. Duhamel uses the shifted contractivity and the weak real boundary limit at the critical pair. The division of the scaled residual by \(h\), followed by integration over the unit scaled time, gives the power in (5). The bounds are uniform in all \(F\).

## Exclusion estimate for the actual defect

The physical record theorem gives
\(0\le Q_c(r)\le1-V(r,c)V(r,c)^*\).
For \(\|F\|\le1\), put \(q=\|f_h\|\); it is uniformly bounded by a constant depending on the cutoff. From (5),
\[
 q^2\le \|V(c+h,c)^*f_h\|(q+\varepsilon_h)+q\varepsilon_h .
\]
If \(q>\varepsilon_h\), the right side implies
\(\|V(c+h,c)^*f_h\|\ge q-2\varepsilon_h\); when \(q\le\varepsilon_h\) its deficit is at most \(q^2\). Hence \(\langle f_h,Q_c(c+h)f_h\rangle\le C\varepsilon_h\). In operator form,
\[
 \boxed{\displaystyle
 \left\|Q_c(c+h)^{1/2}\mathcal D_h^{-1}
                (\chi^w\otimes\Pi_N)\right\|
 \le C h^{1/4}(N+1). }\tag{6}
\]
In particular it tends to zero for any \(N=o(h^{-1/4})\), including each fixed channel and each \(N=\lfloor h^{-\alpha}\rfloor\) with \(\alpha<1/4\).

For an actual entrance trajectory \(u(r)\) arising by transport of a unit vector in the complementary physical record space, \(u(r)\) is the bulk component of a unit vector in that space at time \(r\). The bulk compression of its orthogonal projection is \(Q_c(r)\). If \(T=\mathcal D_h^{-1}(\chi^w\otimes\Pi_N)\), this implies \(\|T^*u(c+h)\|\le\|Q_c(c+h)^{1/2}T\|\). Thus (6) is a vanishing norm estimate for every such entrance trajectory in every compact backward-regular region on this critical scale.

These regions are nonempty. For example choose \(L>0\) with \(4(a+\kappa)L^2<1/8\). For the terminal box \(L/2\le X\le3L/4\), \(|P|\le L/4\), the leading equations are
\[
 \dot X=-2aX^2P,\qquad
 \dot P=-4\kappa\tau X^3+2aXP^2 .
\]
On the larger box \(L/4\le X\le L,\ |P|\le L/2\) each velocity is bounded in absolute value by \(4(a+\kappa)L^3<L/8\). A first-exit argument over an interval of length one puts all backward trajectories strictly in that larger box. The same statement holds on the reflected position box. Cutoffs supported in these boxes concern physical position of order \(h^{-3/4}\), well above the earlier necessary lower bound on total occupation. They are covered unconditionally by (6).

This gives actual constraints beyond the ordinary occupation and inverse-occupation estimates. Global absence of a critical atom still requires control of phase-space mass at the ends of this scaling, of transverse occupation beyond the displayed range, and of backward characteristics that approach spatial infinity within \(0\le\tau\le1\). In particular the leading critical-arrival saddle lies outside the compact backward-regular regions. No inference of its full quantum exclusion follows from (6) alone.

## Replay

The companion Python replay first checks the finite-band simplex-product estimate for several rational small elapsed times. It then checks the exact monomial powers from the pinned actual standing-wave coefficient producer, including the required order-\(h^{5/4}\) cubic correction. It verifies the finite transverse off-diagonal cancellation in a rational oscillator model and the effect of the growing channel window on the remainder exponents. Using the pinned physical-symbol producer, it also computes the critical slope, \(a,\kappa\), and the negative mixed Hessian. For the reference conformal-clock normalization it gives a finite diagnostic of the backward-regular box and integrates sample trajectories within it. The general flow-tube and operator estimate is the preceding analytical proof.
