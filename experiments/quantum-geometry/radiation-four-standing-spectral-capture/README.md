# A quantum capture estimate for the four-standing radiation wells

A quantum state whose adapted energy is below the outer-origin level can enter the two known four-standing well families. The estimate below controls the part outside those families for vanishing energy gaps, including gaps smaller than \(\sqrt h\). More precisely, let \(h=c-t\) be the distance of a strictly precritical reference reading to the critical reading. Let \(P_{\rm out}(t)\) be the two-well projection transported to that reference reading, and \(B_h\) the adapted positive energy defined below. For each fixed \(\gamma>0\) and sufficiently small \(h\),
\[
 \big\|(1-P_{\rm out}(t))\,{\bf1}_{(-\infty,C_0-\gamma\sqrt h]}(B_h)\big\|
 \le C_\gamma h^{1/2} .                                                   \tag{1}
\]
The outer-completeness theorem identifies the range of \(P_{\rm out}(t)\) with the closed span of the two oscillator families at the same reading. Estimate (1) also applies to an approximate spectral packet, with the norm of its component above that threshold added to the right side. The general bound for a threshold gap \(\Delta>0\) at the reference reading is
\[
               C\left(h/\Delta+h^{5/4}/\Delta^{3/2}\right).
\]
It tends to zero for \(\Delta=h^\rho\) with \(0<\rho<5/6\).

Work with the exact four-standing Weyl generator \(A(t)\) in the positive analytic drift clock, at its first quartic threshold \(c\). Let \(U(t,t_0)\) denote the strict precritical unitary, \(\sigma=-\log h\) and \(W=1+\sum_{j=1}^4N_j\). Let \(p_c=-A_4(c)\) denote the nonnegative critical quartic. It has an exact quadratic sum of squares and two projective null lines with positive normal Hessians. The physical dilation symbol \(m(z)\) agrees with \(x\eta\) inside the ray cones at large radius, is homogeneous of degree two outside a fixed ball, and obeys \(|m|\le C\sqrt{p_c}\). The earlier inverse-energy argument applies to
\[
 B_h=C_0-h^3 A(c-h)+h^2m^w,\qquad
 B_h\ge 1+d h^3\operatorname{AW}(p_c)+d h^4W^2 .
 \tag{2}
\]
At a fixed strictly precritical source \(t_0\), its inverse pulled back by \(U(t,t_0)\) converges strongly to
\[
 a(1-P_{\rm out})+bP_{\rm out},\qquad
 a=C_0^{-1},\quad b=(C_0-F(K))^{-1}>a .
 \tag{3}
\]
Here \(F(v)=Cv^3-\kappa v^4\) on a positive-cubic ray and \(K=3C/(4\kappa)\). The half-period symmetry gives the same \(F(K)\) at both wells. The choice of the source only conjugates the limiting projection by the intervening unitary. The normal-integral, outer-projection and outer-completeness manuscripts used here are pinned to SHA-256 \(\mathtt{db0b1415c826be6752863d606d7e6353e3f67d5baea0f77104c328c0d80877fd}\), \(\mathtt{0f8ed9d8d0f261dc1df210359e9a50121063776514fb9a6bf6378df6172be46f}\) and \(\mathtt{e9fcaff127b7efabe41cc79badbb903437abb1f55f316843d0c1ac3030e09ecd}\). [Critical geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md) · [Outer well completeness](https://github.com/the-omega-institute/trureturing-experiments/blob/e945ca970297e2123e1bcdbe16526f50ab44fa23/experiments/quantum-geometry/radiation-four-standing-outer-completeness/README.md) · [Normal integral](https://github.com/the-omega-institute/trureturing-experiments/blob/f58250559504f82d588fe93f81396de401b6e174/experiments/quantum-geometry/radiation-four-standing-normal-integral/README.md) · [Outer projection](https://github.com/the-omega-institute/trureturing-experiments/pull/2707) · [Outer completeness](https://github.com/the-omega-institute/trureturing-experiments/pull/2735)

## A differentiated inverse in uniform Weyl coordinates

At each fixed \(h\), use \(Y=\sqrt h\,z\). The Weyl parameter in these isotropically rescaled phase coordinates is \(h\). Equivalently the position dilation taking physical position to \(Y_{\rm pos}\) is unitary with momentum parameter \(h\) in \(Y_{\rm mom}\). The energy and its material derivative are computed in the physical coordinates first. This dilation is used only to estimate their fixed-time symbols. Set
\[
 M_h(Y)=1+h^2|Y|^4+h p_c(Y),\qquad
 m_h^\#(z)=\chi(\sqrt h\,z)m(z),\qquad
 B_h^\#=C_0-h^3A(c-h)+h^2(m_h^\#)^w ,
\]
with a smooth radial cutoff \(\chi=0\) near \(|Y|\le1\) and \(\chi=1\) on \(|Y|\ge2\). If \(C_0\) must be increased in (2), use the same value in (3) and (1).

The weights \(M_h\) are uniformly polynomially moderate in the constant Euclidean metric and have \(|\partial_Y^\alpha M_h|\le C_\alpha M_h\). Indeed write \(p_c=\sum_\ell q_\ell^2\) with quadratic forms \(q_\ell\). The rows \(h|Y|^2\) and \(\sqrt h\,q_\ell(Y)\) are bounded by \(M_h^{1/2}\). Their first derivatives are bounded by \(C(1+\sqrt h|Y|)\le C M_h^{1/4}\) and their second derivatives are bounded. Taylor expansion at \(Y\) gives
\(M_h(Y+V)\le C M_h(Y)\langle V\rangle^4\), and exchanging \(Y,Y+V\) gives the reverse comparability. In the following \(S(M_h)\) means the symbol class with all fixed \(Y\)-derivatives bounded by uniform multiples of \(M_h\).

The symbol \(\mathfrak b_h\) of \(B_h^\#\) is uniformly in \(S(M_h)\) and \(\mathfrak b_h\ge d_0 M_h\). For the latter, integrate the positive homogeneous derivative to bound \(-h^3 A_4(c-h,z)\) below by \(h^3p_c(z)+d|hz|^4\). The cubic term is bounded by \(C|hz|^3\) and the lower polynomials by \(C h(1+|hz|^2)\). The fixed-radius term \(h^2 |m_h^\#|\le C\sqrt h\,(h p_c(Y))^{1/2}\) is absorbed by Young's inequality. All these polynomials have the corresponding derivative estimates after rescaling. Also
\[
 B_h^\#-B_h=O(h),\quad
 \dot B_h^\#-\dot B_h=O(h),\quad
                         \dot B_h^\#\le C h B_h^\# .                     \tag{4}
\]
Here a dot on a physical operator is its material derivative, \(\partial_\sigma+i h[A(t),\,\cdot\,]\), before conjugation by the physical unitary. The last inequality follows from the normal-integral form estimate and (2); increasing the harmless uniform positive constant in (2) or decreasing the time interval makes \(B_h^\#\ge1/2+d' h^3\operatorname{AW}(p_c)+d'h^4 W^2\).

To check the first two bounds in (4), the changed symbol is \(h^2(\chi-1)m\), supported on \(|Y|\le2\). Each physical derivative of order \(\ell\) of the changed symbol is bounded by \(C_\ell h^2\langle z\rangle^{2-\ell}\) on \(|z|\le2h^{-1/2}\). Derivatives of the cutoff occur at \(|z|\asymp h^{-1/2}\) and cost \(O(\langle z\rangle^{-1})\), including after the explicit \(\sigma\)-derivative \(-Y\cdot\nabla\chi/2\). In the derivative of the changed observable the first and third material Weyl terms have physical derivatives of order \(\ell\) bounded by \(C_\ell h^3\langle z\rangle^{4-\ell}\) and \(C_\ell h^3\langle z\rangle^{-\ell}\), respectively. They have the same physical support because the commutator with the degree-four polynomial terminates. Each fixed derivative of the changed symbol and its exact derivative is thus \(O(h)\) in the original physical unit Weyl coordinates. Calderón–Vaillancourt proves their bounded operator estimates, including on the transition where no sign of the cutoff bracket is presumed.

The symbol \(\mathfrak d_h\) of \(\dot B_h^\#\) also lies uniformly in \(S(M_h)\). Its quartic part at the critical reading is \(h[-3p_c+\{m_\infty,-p_c\}]\) in \(Y\) outside \(|Y|\le2\), with \(m_\infty\) the homogeneous order-two function. The sign convention for the bracket is \(\{x,\eta\}=1\). The bracket in this row vanishes to second order at each null line, since \(m_\infty=x\eta\) near that line and the normal Taylor expansion of \(p_c\) starts in degree two. In particular its absolute value is bounded by \(C p_c(Y)\) by compactness on the sphere. Its first derivative is bounded by \(C|Y|\sqrt{p_c(Y)}\): near each line this follows by differentiating its quadratic vanishing and using \(p_c\asymp |Y|^2 \operatorname{dist}(Y,\mathrm{line})^2\), and outside the cones use the strict angular gap. Its derivatives of order at least two have bounds \(C_\alpha |Y|^{4-|\alpha|}\). Consequently the whole row is in \(S(M_h)\), using \(\sqrt h|Y|\le M_h^{1/4}\). The cutoff changes occur at bounded \(|Y|\) and maintain the same estimates. The quartic time variations all carry \(h^2\) in \(Y\). The critical cubic has coefficient \(h^{3/2}\), and degree-two and lower rows are bounded by \(M_h\) with all derivatives. For example \((\sqrt h|Y|)^3\le 1+h^2|Y|^4\). Brackets with the cutoff order-two symbol retain the corresponding degrees and smooth bounds. The explicit derivatives of \(m_h^\#\) and the finite third-order Moyal term have the same or smaller bounds. This proves the symbol estimates for the exact material derivative.

The two scalar symbols satisfy the sharper commutator estimate
\[
            \{\mathfrak b_h,\mathfrak d_h\}_Y
                    \in \sqrt h\,S(M_h^2) .                         \tag{4a}
\]
For this let the critical parts be \(h p_c(Y)\) and
\(h(-3p_c+\{\chi m_\infty,-p_c\})(Y)\), where any extension at \(|Y|\le2\) agrees with the regularized rows up to smooth compact \(O(h)\) terms. Every fixed positive-order derivative of the other rows is bounded by \(C_\alpha\sqrt h\, M_h\). For the first derivatives this follows from the factors \(h^2,h^{3/2},h\) on quartic, cubic and quadratic rows and the inequality \(\sqrt h\langle Y\rangle\le C M_h^{1/4}\). Higher derivatives obey the same bounds by their degree and the differentiated angular estimates. In \(|Y|\le2\), all the derivatives of the regularized critical bracket have \(O(h)\) coefficients. Away from fixed smaller cones the strict critical angular gap gives \(h|Y|^4\le C M_h\). The two gradient factors in their bracket are then bounded by \(C h^{1/4} M_h^{3/4}\). The same bound for each factor holds after any additional derivatives on \(|Y|\ge2\).

In each smaller cone where the regularized \(m_\infty\) is \(x\eta\), use the fixed canonical chart for \(Y\), with \(\zeta=(\eta,U)\). The critical quadratic-in-normal rows of \(\mathfrak b_h,\mathfrak d_h\) are
\[
 h x^2(a\eta^2+B(U)),\qquad h x^2(-3a\eta^2-B(U)).
\]
Their leading transverse bracket vanishes since both depend on the same \(B(U)\). Their longitudinal bracket has at least three normal letters. Both other critical rows have normal degree at least three. Each transverse bracket of a quadratic-in-normal row with one of these rows has at least three normal letters as well, and the longitudinal brackets have at least four. After summing they are monomials of total degree six with \(j\ge3\) normal letters. On the cone, \(|\zeta|\lesssim|x|\) and \(|x|\gtrsim1\). Differentiation to any fixed order is thus bounded by \(C_\alpha h^2|x|^3(1+|\zeta|)^3\), using the same estimate for undifferentiated terms. Since \(h x^2(1+|\zeta|)^2\lesssim M_h\) by the normal quadratic bound and \(h|Y|^2\lesssim M_h^{1/2}\), this is at most \(C_\alpha\sqrt h\, M_h^{3/2}\). The angular transition is covered by the strict-gap estimate. These bounds and the Leibniz rule prove (4a) globally.

Let \(D_h^\#=(B_h^\#)^{-1}\). The weighted Weyl calculus at parameter \(h\), with the constant Euclidean metric and polynomially moderate weights just checked, gives a left and a right parametrix \(P_h\) with symbol in \(S(M_h^{-1})\). More explicitly start with \((\mathfrak b_h)^{-1}\) and cancel at least the first two Weyl product coefficients successively by division by \(\mathfrak b_h\). The first nonzero defect can thus be taken at order \(h^3\), with bounded symbol derivatives. The symbol of \(P_h\) has no order-\(h\) correction, since \(\{\mathfrak b_h,\mathfrak b_h^{-1}\}=0\). The product estimates apply because the weights \(M_h,M_h^{-1}\) are uniformly admissible, and the Weyl expansion gains \(h\) per contraction. The constant-metric version follows directly from the weighted composition theorem and the \(L^2\) bound, using the fixed metric after moving the parameter from quantization to the symplectic form. [Lerner, Weyl composition Theorem 2.3.7 and \(L^2\) bound Theorem 2.5.1](https://webusers.imj-prg.fr/~nicolas.lerner/booklerner.pdf#page=99)

For fixed \(h\), the domain of \(B_h^\#\) is the common strict graph \(D(W^2)\) by strict ellipticity of its order-four polynomial and the order-two relative bound. For this assertion the usual fixed-parameter elliptic argument suffices; alternatively use the strict graph domain of \(A(t)\) and its order-two perturbation. The left and right parametrix identities therefore hold on the graph and extend as bounded identities after multiplication by \(D_h^\#\). A right parametrix with \(B_h^\# P_h=1+E_r\) gives \(D_h^\#=P_h(1+E_r)^{-1}\) with \(\|E_r\|=O(h^3)\). A left parametrix gives \(D_h^\#=(1+E_l)^{-1}P_h^{\rm left}\), with \(\|E_l\|=O(h^3)\). It follows in particular that \(D_h^\#=P_h+O(h^3)\) in operator norm and
\[
 D_h^\#\dot B_h^\# D_h^\#
     =P_h^*\dot B_h^\# P_h+O(h^3).
\]
In the second expression use the adjoint of the right parametrix on the left. The middle product is bounded uniformly as a consequence of the weights \(M_h^{-1},M_h,M_h^{-1}\). Thus this error estimate does not require \(\dot B_h^\#\) itself to be a bounded Hilbert operator.

With respect to any fixed source write \(\mathcal D_h=U(t,t_0)^*D_h^\#U(t,t_0)\) and use a prime for its pulled derivative. At strict readings
\[
 \mathcal D_h'=-U(t,t_0)^*D_h^\#\dot B_h^\# D_h^\#U(t,t_0),\qquad
 \mathcal D_h'\ge -C h,\qquad
 \big\|[\mathcal D_h,[\mathcal D_h,\mathcal D_h']]\big\|\le C h^{5/2} .       \tag{5}
\]
The first identity follows by differentiating the inverse form on its common domain, tested against the two inverse vectors. More directly on a compact strict interval, differentiation of the physical inverse is a graph-to-Hilbert resolvent identity. On fixed graph vectors, the derivatives of the exterior unitaries give the material commutator. All resulting sandwiches extend boundedly, by the estimates just proved. The scalar derivative identities then extend to all Hilbert pairs as integral identities. Indeed the graph vectors are dense, the derivative is strongly continuous on strict compact intervals (first on graph vectors and then by the local uniform bound), and the integrated expressions extend by density. This gives the strong product and Fourier differentiation rules for bounded functions used below. The positive-form estimate of (4) gives the lower estimate in (5). Finally substitute the parametrix products into its double commutator. The principal symbols of \(P_h\) and \(P_h^*\dot B_h^\# P_h\) are \(\mathfrak b_h^{-1}\) and \(\mathfrak b_h^{-2}\mathfrak d_h\), respectively, with remainders \(h^2 S(M_h^{-1})\). For the sandwich, the two first-order Weyl terms cancel by the Leibniz rule. The Poisson bracket of these principal symbols is \(-\mathfrak b_h^{-4}\{\mathfrak b_h,\mathfrak d_h\}\), hence lies in \(\sqrt h\,S(M_h^{-2})\) by (4a). The first scalar Weyl commutator lies in \(h^{3/2}S(M_h^{-2})\) because the contraction contributes another \(h\), its two-contraction term vanishes, and brackets with the order-\(h^2\) corrections contribute \(O(h^3)\) in the same symbol class. The next commutator gains \(h\) by the ordinary scalar Weyl rule. Bounded norm errors of order \(h^3\) preserve (5).

## A spectral cutoff with an integrable lower derivative

Let \(g\ge0\) be smooth with support in \((1,2)\) and \(\int g^2=1\), and let \(f(x)=\int_{-\infty}^x g(y)^2dy\). For bounded self-adjoint \(X\) with bounded strong derivative \(Y\), one has
\[
 \left\|\frac{d}{d\sigma}f(X)-g(X)Yg(X)\right\|
              \le C_g\|[X,[X,Y]]\| .                                   \tag{6}
\]
To prove it take \(\widehat \varphi(t)=\int e^{-itx}\varphi(x)dx\). The representation of \(f(X)-f(0)\) uses \(\widehat{f'}(t)(e^{itX}-1)/(it)\). It and its derivative are norm-integrable with the stated boundedness hypotheses, interpreting derivatives in the strong sense. The derivative of \(e^{itX}/(it)\) is \(\int_0^1 e^{ituX}Y e^{it(1-u)X}du\). Insert \(e^{itX/2}\) on both sides and expand the remaining centered conjugation in \((u-\tfrac12)t\). The term linear in this argument vanishes after integration. Its second derivative is bounded by the double commutator. Similarly the product representation of \(g(X)Yg(X)\) has centered argument \((t-s)/2\). Interchanging \(s,t\) cancels its linear contribution. Both constant contributions coincide by \(\widehat {f'}=\widehat g*\widehat g/(2\pi)\). The two integrated remainders are controlled by the fixed second moments of the Fourier transforms. This proves (6), including when \(X\) and \(Y\) do not commute.

Choose \(C_*\) from (5) so that \(\mathcal D_h'\ge-C_*h\). Because \(h'=-h\), the corrected inverse \(\widetilde{\mathcal D}_h=\mathcal D_h-C_*h\) has nonnegative derivative. Its double commutator is the same as in (5). Apply (6) to \(X=(\widetilde{\mathcal D}_h-a)/\delta\) with fixed \(\delta>0\) along the interval from the reference time on. Positivity survives sandwiching, so
\[
 \frac{d}{d\sigma} f((\widetilde{\mathcal D}_h-a)/\delta)
          \ \ge -C_g h^{5/2}\delta^{-3}1 .                             \tag{7}
\]
The scaling of the double commutator gives \(\delta^{-3}\). By (4) the corrected inverse has the same limit (3). If \(2\delta<b-a\), the cutoff therefore converges strongly to \(P_{\rm out}\) by continuous functional calculus on the common compact spectral interval. Integrate (7) from \(\sigma=-\log h\) to infinity to obtain the physical reference-time bound
\[
 P_{\rm out}(t)\ \ge
 f((D_h^\#-C_*h-a)/\delta)-C_g h^{5/2}\delta^{-3}1 .                   \tag{8}
\]
The time integral of \(h^{5/2}\) equals \(2h^{5/2}/5\) at the reference time.

Set \(E_h=D_h^\#-C_*h\), \(D_h=B_h^{-1}\). By (4), \(\|E_h-D_h\|\le C h\). Let \(P={\bf1}_{(-\infty,a+2\delta]}(E_h)\) and \(Q={\bf1}_{[a+4\delta,\infty)}(D_h)\). The restrictions of the two operators to those subspaces have separation at least \(2\delta\). For \(Z=PQ:\operatorname{ran}Q\to\operatorname{ran}P\),
\[
 E_h|_{\operatorname{ran}P}\,Z -Z\,D_h|_{\operatorname{ran}Q}
                        = P(E_h-D_h)Q .
\]
Integrating this relation against the two operator exponentials on \(\operatorname{ran}P\), \(\operatorname{ran}Q\), first subtracting the common scalar \(a+3\delta\), gives \(\|PQ\|\le C h/(2\delta)\). Indeed the exponentials \(e^{r(E_h-a-3\delta)}P\) and \(e^{-r(D_h-a-3\delta)}Q\) each have norm at most \(e^{-r\delta}\) for \(r\ge0\), so the integrated derivative has exactly this bound. The complement of the cutoff in (8) is supported on \(P\). Consequently, for \(u=Qu\),
\[
 \|(1-P_{\rm out}(t))u\|^2
        \le C\big((h/\delta)^2+h^{5/2}\delta^{-3}\big)\|u\|^2 .
 \tag{9}
\]
At any fixed \(0<\Delta<C_0/2\), take \(\delta=\Delta/(4C_0^2)\), decreasing the allowed upper bound on \(\Delta\) so that \(2\delta<b-a\). On the energy range \(B_h\le C_0-\Delta\) one has \(D_h-a\ge\Delta/C_0^2=4\delta\). Thus (9) proves the claimed general estimate. Taking \(\Delta=\gamma\sqrt h\) gives (1).

## Replay

The standard-library companion verifies the three exact source hashes, checks the centered second-order matrix cancellation and computes the rational capture exponents. The proof above establishes the operator estimate for the full four-standing Hamiltonian.

~~~sh
python ch39-radiation-four-standing-spectral-capture.py \
  --normal ../radiation-four-standing-normal-integral/README.md \
  --outer ../radiation-four-standing-outer-weight/README.md \
  --completeness ../radiation-four-standing-outer-completeness/README.md
~~~
