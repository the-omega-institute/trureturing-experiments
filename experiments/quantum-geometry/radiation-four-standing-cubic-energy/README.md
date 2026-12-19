# Cubic-scale upper energy tightness in four-standing radiation

For each fixed Hilbert input \(f\) orthogonal to the two four-standing outer well families, the negative-energy tail of the physical precritical Hamiltonian is tight at the cubic scale. Write \(h=c-t\) in the positive drift clock and \(\psi(t)=U(t,t_0)f\). Then
\[
 \limsup_{t\uparrow c}
 \left\|\mathbf 1_{(-\infty,-Lh^{-2}]}\bigl(A(t)\bigr)\psi(t)\right\|
 \le \frac{C}{L}\|f\| \qquad(L\ge L_0).                              \tag{1}
\]
Equivalently this controls the upper tail of \(C_0-h^3 A(t)\) in a window of width \(Lh\) above \(C_0\). The initial vectors can have arbitrary oscillator moments. The estimate improves the \(h^\rho\) upper windows for \(0<\rho<5/6\) by canceling the normal-linear part of the physical drift near the critical rays.

Use the actual four-standing Weyl Hamiltonian \(A(t)\), the first threshold \(c\), the normalized analytic positive drift clock, and \(\sigma=-\log h\). Write \(A_j(t,z)\) for its degree-\(j\) homogeneous Weyl rows, \(p_c=-A_4(c)\), and \(W=1+\sum_{j=1}^4 N_j\). The two critical projective null lines have positive normal Hessians for \(p_c\), and \(p_c\) is a sum of squares of real quadratics. Write \(P_{\rm out}\) for the fixed-source projection onto the two outer well families. The earlier form
\(B_1=C_0-h^3A(t)+h^2m^w\)
uses the order-two physical dilation \(m\), with \(|m|\lesssim\sqrt{p_c}\). Its inverse transported by \(U(t,t_0)\) converges strongly to \(C_0^{-1}\) on \(\ker P_{\rm out}\). The sources are pinned to SHA-256 a90405174ee40b7082ac8eeccd2c9c84d538c69e3b0c167888bda9687f1ddd4b for the preceding upper-window estimate and 6b32e4a5cfd65ee9426f8ff8eda83d7329b1f48f16e0edbeb7176b96cf317211 for its weighted inverse and Fourier commutator argument. [Upper spectral windows](https://github.com/the-omega-institute/trureturing-experiments/pull/2762) · [Spectral capture](https://github.com/the-omega-institute/trureturing-experiments/pull/2742) · [Outer well completeness](https://github.com/the-omega-institute/trureturing-experiments/pull/2735)

## Canceling the normal-linear terms in the drift

In each fixed critical ray chart write \(x,\eta\) for the longitudinal canonical pair, \(U\) for its symplectic complement, and \(\zeta=(\eta,U)\). Orient each chart to put its ray on \(x>0\), and use the fixed shear removing the mixed \(x^2\eta U\) term. With \(\{x,\eta\}=1\),
\[
 A_4(c,z)=-x^2(a\eta^2+B(U))+x C_3(\zeta)+C_4(\zeta),
 \qquad a>0,\quad B>0 .
\]
For a longitudinal constant \(u\) and a real transverse linear form \(\ell(U)\), let \(q=x\ell(U)+u x^2\). The complete \(x^3\zeta\) coefficient of \(\{q,A_4(c)\}\) is
\[
                      -x^3\bigl(\{\ell,B\}_{U}+4a u\eta\bigr).          \tag{2}
\]
All brackets with \(xC_3,C_4\) contain at least two normal letters, and the longitudinal bracket of \(x\ell(U)\) with the displayed quadratic row has the same property. The map in (2) onto the seven real normal coefficients is invertible, because the transverse symplectic form and \(B\) are nondegenerate. By smoothness it stays invertible for \(A_4(t)\) at nearby strict times. In each of the four charts solve this finite linear system at \(t\), choosing \(q_t\) so that \(A_{4,t}(t)-\{q_t,A_4(t)\}\) has no \(x^3\zeta\) row. The coefficients are smooth and uniformly bounded together with fixed derivatives. The construction uses the full time-dependent quartic at the coefficient-matching step.

To extend the correction, use the conical variable \(e=p_c/x^4\) and a smooth scalar factor \(\chi(e)\) equal to one on a narrower cone, vanishing before the boundary of a small fixed outer cone, with uniformly bounded \(e\chi'(e)\). Choose all four outer cones disjoint. Multiply the resulting sum of ray symbols by a smooth radial factor \(r(\sqrt h\,z)\), zero on \(|\sqrt h\,z|\le1\) and one on \(|\sqrt h\,z|\ge2\). Denote the full physical correction symbol by \(q_{t,h}\), and put
\[
             B_*=C_0-h^3 A(t)+h^3 q_{t,h}^w .
\]
The order-two bounds for \(q_{t,h}\) imply
\(\| B_0^{-1/2}(B_*-B_0) B_0^{-1/2}\|\le C h\), where \(B_0=C_0-h^3 A(t)\). Indeed the form difference is bounded by \(C h^3 W\le Ch(1+h^4 W^2)\). The same estimate holds with one or both half-inverses replaced by full inverses. For sufficiently large fixed \(C_0\) and small \(h\), these forms have domain \(D(W)\), operator domain \(D(W^2)\), and
\[
             B_*,B_0\ge 1+d\bigl(h^3\operatorname{AW}(p_c)+h^4W^2\bigr).
                                                                         \tag{3}
\]
The fixed-\(h\) strict graph domain follows from ellipticity of the actual quartic and the relative bound of its order-two perturbation. The form domain follows from (3) and the fixed-\(h\) degree-four upper form bound. Consequently \(\|B_*^{-1}-B_0^{-1}\|\le Ch\). The older correction \(B_1-B_0=h^2m^w\) is bounded in relative form by \(C\sqrt h\,(1+h^3\operatorname{AW}(p_c))\), including its bounded Weyl to anti-Wick error. The same form inverse identity shows \(\|B_1^{-1}-B_0^{-1}\|\le C\sqrt h\). Thus the transported inverse of \(B_*\) also converges strongly to \(a_0=C_0^{-1}\) on \(\ker P_{\rm out}\).

Use a dot for the physical material derivative \(\partial_\sigma+ih[A(t),\,\cdot\,]\). Its exact expression is
\[
 \dot B_*=-3(B_*-C_0)-G^w,\qquad
 G=h^4(A_t-\{q_{t,h},A\})-h^3\partial_\sigma q_{t,h}
                                        -h^4 r_{\rm M},                 \tag{4}
\]
where \(r_{\rm M}\) is the third-order Moyal correction in \(i[A(t),q_{t,h}^w]\) after subtracting \(\{q_{t,h},A\}^w\). There are only first and third terms because \(A\) is polynomial of degree four. On the conical cutoff transition at the critical reading,
\[
              \{e,-p_c\}=4 e\,\partial_\eta p_c/x.
\]
Since \(\partial_\eta p_c=O(x^2|\zeta|)\), the differentiated angular cutoff in \(\{\chi(e)q_c,A_4(c)\}\) is \(O(x^3|\zeta|)\), using \(|q_c|\lesssim x^2\) there. The same order bound holds for the part with \(\chi\) undifferentiated, by (2) and the other quartic bracket rows. Shrinking the outer cones therefore makes the correction to the principal drift arbitrarily small relative to \(|z|^4\) at \(c\). At nearby readings the change is \(O(h|z|^4)\) with constants depending on the chosen fixed angular cutoffs. In the region where the radial cutoff varies its quartic correction in (4) has size \(O(h^2)\), since the physical phase radius is \(O(h^{-1/2})\). The same bound includes the differentiated radial cutoff from the explicit \(\partial_\sigma\) term. All unscaled lower polynomial rows in \(A_t-\{q_{t,h},A\}\) are \(O(\langle z\rangle^3)\). The explicit derivative of the time-dependent coefficients of \(q_t\) has size \(O(h\langle z\rangle^2)\). The symbol \(r_{\rm M}\) has order zero, since third derivatives of \(q_{t,h}\) cost \(\langle z\rangle^{-1}\), whereas those of \(A\) grow at most linearly. These estimates give
\[
                      G^w\ge d_1 h^4W^2-C h^2 I.                     \tag{5}
\]
For detail, positivity of the actual homogeneous drift first gives the symbol bound \(G\ge d' h^4|z|^4-C h^2\). The derivative bounds in \(Y=\sqrt h\,z\) are \(O(h^2\langle Y\rangle^{4-|\nu|})\). The coherent-state Gaussian in these variables has variance of order \(h\). The second derivative Weyl to anti-Wick error has form bound \(C h^3\operatorname{AW}(\langle Y\rangle^2)\), using the same weighted Weyl estimate as for the earlier normal integral. This is absorbed into a fraction of the positive quartic anti-Wick term and \(Ch^2 I\), by scalar Young's inequality. The radial anti-Wick fourth moment is \(4(N+4)(N+5)\) in the physical oscillator variables. Thus (5) supplies the opening-scale coercivity \(h^4W^2\).

## The full inverse double commutator

Set \(Y=\sqrt h\,z\) only for the fixed-reading symbol estimates. The Weyl parameter in \(Y\) is \(h\). Write \(b(Y)\) for the full symbol of \(B_*\) including \(h^3 q_{t,h}\) in physical coordinates, and view \(G\) in the same coordinates. Use the weight
\[
              M=1+h p_c(Y)+h^2|Y|^4 .
\]
The critical sum of quadratic squares and the uniform quartic drift give \(b\asymp M\), \(b,G\in S(M)\), with all seminorms uniform in the constant Euclidean metric. In detail, the pointwise ellipticity follows by integrating \(A_{4,t}\), treating the \(h^3 A_3\) row by \(C|hz|^3\le\varepsilon |hz|^4+C_\varepsilon\), and treating the correction by \(C h^3\langle z\rangle^2\). For weight moderation, each \(\sqrt h\) times a quadratic in the critical sum of squares is bounded by \(M^{1/2}\). Its first derivatives are bounded by \(C(1+\sqrt h|Y|)\le C M^{1/2}\), and its second derivatives are bounded. Taylor expansion at \(Y\) and interchange of \(Y,Y+V\) give two-sided polynomial moderation in the offset \(V\). Derivative bounds follow by the same quadratic estimates. The polynomial lower rows and the radially regularized order-two correction satisfy the stated bounds. In particular all terms of \(G\) have derivatives bounded by \(C_\nu h^2\langle Y\rangle^{4-|\nu|}\).

We prove the scaled Poisson estimate
\[
                    \{b,\{b,G\}_Y\}_Y\in h S(M^3).                   \tag{6}
\]
On bounded \(Y\) all fixed derivatives of \(G\) are \(O(h^2)\), and \(b\in S(M)\). At large \(Y\) away from the smaller cones on which the angular factor is one, the critical gap gives \(M\asymp1+h\langle Y\rangle^4\). There \(b\) has derivatives of order \(k\) bounded by \(C_k M\langle Y\rangle^{-k}\). In the double bracket the four total derivatives on the three factors thus give \(O(h^2 M^2)\), also after taking fixed additional derivatives. This includes the fixed angular transitions.

Within an inner cone at large \(Y\), denote the chart variables in \(Y\) by \(x,\eta,U\), and put \(L=\langle x\rangle\), \(N=\langle(\eta,U)\rangle\). Then \(N\lesssim L\) and \(M\asymp 1+h L^2N^2+h^2 L^4\). Here and in these estimates \(x,\eta,U\) refer to \(Y\), rather than the physical variables used to define the correction. The comparability uses \(p_c\asymp x^2|\zeta|^2\) and \(hL^2\lesssim1+h^2 L^4\). Every derivative of \(b\) with \(i\) axial and \(j\) normal derivatives is bounded by \(C_{ij}M L^{-i}N^{-j}\). For the critical quartic this follows from the two normal letters in each monomial and \(N\lesssim L\). The \(O(h)\) physical variation of the quartic has coefficient \(O(h^2)\) in \(Y\) and the critical cubic has coefficient \(O(h^{3/2})\). These bounds and the polynomial degree give the same derivative estimates for the other rows and for the order-two correction. The absence of the mixed \(x^2\eta U\) critical term also gives
\[
          \partial_\eta\partial_U b
             =O\bigl(h LN+h^2L^2+h^{3/2}L\bigr) .                    \tag{7}
\]
The respective sources are the critical rows with at least three normal letters, the changed quartic, and the cubic and lower rows. The differentiated correction \(h^3 q_{t,h}\) has no \(\eta U\) coefficient in the inner cone. The bound (7) has the same \(L^{-i}N^{-j}\) decay after extra \(i,j\) derivatives, term by term.

Decompose \(G=g_0(x)+g_1(x,\zeta)\) there by removing its pure axial rows. In the inner cone at large \(Y\) both cutoffs are one and \(q_t\) is quadratic. The third-order term vanishes there. The exact linear matching at \(t\) removed the whole quartic \(x^3\zeta\) row of \(G\). Hence \(g_0\) has size \(h^2 L^4\) with an axial factor \(L^{-1}\) per derivative. The derivatives of \(g_1\) are bounded by \(C_{ij}h^2 L^2 N^2 L^{-i}N^{-j}\). For this last bound the quartic has at least two normal letters, and the cubic contributes at most \(C h^{5/2} L^2 N\) in its degree-one normal row. Lower polynomials and the explicit coefficient derivative of \(q_t\) satisfy the same bound.

For \(g_1\), the two brackets lose at most \(N^{-4}\), since longitudinal derivatives cost \(L^{-1}N^{-1}\) per contraction and transverse ones \(N^{-2}\). This gives \(C h^2 L^2 M^2/N^2\lesssim h M^3\). For \(g_0\) the first bracket is \(-b_\eta g_0'\). The longitudinal part of the second bracket has the same bound \(C h^2 L^2 M^2/N^2\). Its transverse part is exactly \(-g_0'\{b,b_\eta\}_U\). By (7) it is at most
\[
                 C M\bigl(h^3 L^4+h^4 L^5/N+h^{7/2}L^4/N\bigr)
                    \ \lesssim\ h M^3 .
\]
For the last inequality use \(M\gtrsim 1+(\sqrt h L)^4\) and \(N\ge1\). Every fixed additional derivative of these row estimates preserves the bounds by the corresponding axial and normal derivative weights and the Leibniz rule. This proves (6) on the full phase space.

At a fixed \(\sigma\) write \(D_*=B_*^{-1}\) in the physical representation. In the \(Y\)-calculus it is approximated in norm by a right inverse parametrix \(P\) with symbol \(b^{-1}+h^2 S(M^{-1})\) and inverse error \(O(h^3)\). Indeed the first correction vanishes since \(\{b,b^{-1}\}=0\). The weighted Weyl expansion at parameter \(h\) gives these error orders because \(M\) is uniformly moderate and \(b\) is pointwise elliptic. If \(B_*P=1+E\) with \(\|E\|=O(h^3)\), use \(D_*=P(1+E)^{-1}\), and its adjoint, to obtain
\[
                 D_* G^w D_*=P^*G^wP+O(h^3).
\]
The sandwiched product is bounded by weighted composition. Its symbol is \(b^{-2}G+h^2 S(M^{-1})\), since the first-order Weyl terms on the two sides cancel by Leibniz. The identities hold first on the strict polynomial graph and then for bounded operators using (3). [Weyl composition and boundedness, Theorems 2.3.7 and 2.5.1](https://webusers.imj-prg.fr/~nicolas.lerner/booklerner.pdf#page=99)

Let \(D=U(t,t_0)^*D_*U(t,t_0)\) and write \(D'\) for the \(\sigma\)-derivative. The inverse derivative is the transported \(-D_*\dot B_*D_*\). The \(3(B_*-C_0)\) part of this expression from (4) is an exact polynomial in \(D_*\), so its double commutator with \(D_*\) vanishes. The remaining term is the transported \(D_*G^wD_*\). The leading double Weyl bracket in this sandwich is governed by the exact identity
\[
 \{b^{-1},\{b^{-1},b^{-2}G\}\}= b^{-6}\{b,\{b,G\}\}.
\]
Indeed the factors of \(b\) have zero mutual bracket. Thus the leading term is bounded by \(C h^3\) in operator norm, by (6) and the two Weyl contractions. The \(h^2\) corrections to the scalar symbols each require at least one additional Weyl contraction in a commutator and give \(O(h^3)\) or smaller norm errors. The fixed-time parametrix approximation errors of order \(h^3\) are harmless between uniformly bounded inverse factors. Therefore
\[
                 \|[D,[D,D']]\|\le C h^3 .                          \tag{8}
\]
This argument uses the full positive form \(B_*\) up to the bounded inverse approximation. In particular the correction \(q_{t,h}\) appears in both \(b\) and the exact drift defect \(G\).

## Integrating a window that shrinks to \(h\)

As in spectral capture, the strict form graph product rule and inverse identity give the bounded strong derivative of the inverse on every strict compact interval. By (4) and (5),
\[
                   D'\ge 3D(1-C_0D)-C h^2 I .
\]
Fix \(1<\beta<3\) and a small \(\delta_*>0\) such that \(3(1-2C_0\delta_*)>\beta\). Given \(S<T\), set \(\delta(\sigma)=\delta_*e^{-\beta(\sigma-S)}\) and \(X=(a_0-D)/\delta\). Let \(f_*\) be the smooth cutoff from spectral capture rising from zero to one on \([1,2]\), with \(f_*'=g^2\). For \(X\in\operatorname{supp}g\), the part of \(D'/\delta\) furnished by the logistic inequality is \(3(1-C_0\delta X)X-Ch^2/\delta\). Thus \(g(X)X'g(X)\le0\) over an interval with \(h^2/\delta\) uniformly small. The centered Fourier cutoff bound and (8) give
\[
                 \frac{d}{d\sigma}f_*(X)\le C h^3\delta^{-3} I .
\]
For \(A\ge1\) fixed and \(T\) large choose
\[
       S=(1-1/\beta)T+\beta^{-1}\log(A/\delta_*).
\]
Then \(S<T\), \(\delta(T)=A h(T)\), and \(h/\delta\) increases to \(1/A\) over the interval. The logistic sign holds uniformly for sufficiently large \(T\). The integrated error is bounded by \(C/[3(\beta-1)A^3]\), using \(h^3\delta^{-3}=A^{-3} e^{-3(\beta-1)(T-\sigma)}\). At \(S\to\infty\) the fixed-width cutoff expectation tends to zero on each fixed \(f\in\ker P_{\rm out}\) by the inverse limit. In particular the squared upper-tail norm for \(B_*\ge C_0+C_1 A h\) is bounded in the limit superior by \(C A^{-3}\|f\|^2\).

Finally \(\|B_0^{-1}-B_*^{-1}\|\le Ch\). Enlarge the energy threshold from \(C_1 Ah\) to \(C_2 Ah\), with \(C_2>C_1\) fixed. The upper spectral tail of \(B_0\) and the lower spectral window of \(B_*\) then have separated inverse spectra by at least \(d_2 A h\) for small \(h\) at fixed \(A\). The Sylvester projection estimate used in spectral capture gives \(O(A^{-1})\) for the norm of their product. Thus the upper tail of \(B_0\) has limiting norm bounded by \(C A^{-1}\|f\|\). Renaming \(A\) gives (1). The proof gives spectral tightness at scale \(h\) by increasing the multiplier \(L\), with a fixed Hilbert input and without requiring a graph vector in \(\ker P_{\rm out}\).

## Replay

The standard-library companion checks the source digests, the exact coefficient cancellation in a coupled quadratic fixture, the double-bracket scaling and the shrinking spectral window. The proof applies the symbol estimates to the full actual four-standing quartic.

~~~sh
python ch39-radiation-four-standing-cubic-energy.py \
  --residual ../radiation-four-standing-residual-energy/README.md \
  --spectral ../radiation-four-standing-spectral-capture/README.md
~~~
