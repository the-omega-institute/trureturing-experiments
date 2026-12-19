# Shrinking upper energy window for four-standing residual states

For the actual four-standing radiation Hamiltonian, each fixed Hilbert input orthogonal to the two outer well families satisfies a pointwise upper energy estimate at precritical readings. With \(h=c-t\), the adapted energy below has asymptotically vanishing probability above \(C_0+C_\rho h^\rho\) for every \(0<\rho<5/6\). This excludes larger than cubic-scale tails in a portion of the negative-cubic, noncharacteristic and large normal-energy regions. The input can have arbitrary occupation moments.

Let \(A(t)\) be the exact Weyl Hamiltonian in the positive analytic drift clock, \(c\) its first quartic critical reading, and \(U_t=U(t,t_0)\) the strict unitary from a fixed precritical source. Put \(\sigma=-\log h\) and \(W=1+\sum_{j=1}^4N_j\), where \(N_j\) are physical oscillator occupations. The critical quartic of \(-A(c)\) is \(p_c\ge0\) with two projective null lines and definite normal Hessian on either line. Its exact critical Gram matrix expresses it as a sum of squares of real quadratics. Use the physical dilation symbol \(m\) of the normal integral. It equals \(x\eta\) in a sufficiently small cone about each oriented critical ray at large radius, and satisfies \(|m|\le C\sqrt{p_c}\). The spectral-capture source is pinned to SHA-256 6b32e4a5cfd65ee9426f8ff8eda83d7329b1f48f16e0edbeb7176b96cf317211, and the normal integral to db0b1415c826be6752863d606d7e6353e3f67d5baea0f77104c328c0d80877fd. [Spectral capture](https://github.com/the-omega-institute/trureturing-experiments/blob/7fae10f69955bb3cc928149d4ae716904b5f4c9e/experiments/quantum-geometry/radiation-four-standing-spectral-capture/README.md) · [Normal integral](https://github.com/the-omega-institute/trureturing-experiments/blob/f58250559504f82d588fe93f81396de401b6e174/experiments/quantum-geometry/radiation-four-standing-normal-integral/README.md) · [Outer well completeness](https://github.com/the-omega-institute/trureturing-experiments/blob/e945ca970297e2123e1bcdbe16526f50ab44fa23/experiments/quantum-geometry/radiation-four-standing-outer-completeness/README.md)

## A damped material derivative

Choose \(C_0\) sufficiently large and use
\[
 B_\alpha=C_0-h^3 A(t)+\alpha h^2m^w,\qquad
              1<\gamma<3,\quad \alpha=1-\gamma/3 .
\]
All these operators have form domain \(D(W)\), strict operator domain \(D(W^2)\), and
\[
 B_\alpha\ge 1+d\,R_h+d h^4W^2,\qquad
             R_h=h^3\operatorname{AW}(p_c).
 \tag{1}
\]
These assertions follow by strict ellipticity, the positive quartic derivative and the bound for \(m\), as in the inverse-energy construction for \(B_1\). Here and below transport of a form by \(U_t\) uses the common strict form domain, obtained by interpolation of its graph invariance and bounded Hilbert action.

Use a dot for \(\partial_\sigma+ih[A(t),\,\cdot\,]\) in physical coordinates. The exact expression for \((\dot{\ }+\gamma)(B_\alpha-C_0)\) has leading symbol
\[
 (3-\gamma)h^3 A-h^4 A_t+
              \alpha h^3\{m,A\}+\alpha(\gamma-2)h^2m .
 \tag{2}
\]
The remaining third Moyal term is bounded in norm by \(C h^3\), since third derivatives of the degree-four polynomial grow at most linearly and those of \(m\) decay as the inverse radius. With \(\{x,\eta\}=1\), \(\{x\eta,x^k\}=-kx^k\). On an inner ray cone the pure cubic coefficient in (2) is \(C(3-\gamma-3\alpha)=0\), for either sign of \(C\). The pure quartic opening coefficient is \(\kappa(-4+\gamma+4\alpha)=-\kappa\gamma/3<0\), where \(A_4(c-h,x,0)=(-\kappa h+O(h^2))x^4\). The critical part of (2) is bounded above by
\[
 -\bigl(3-\gamma-\alpha(2+\varepsilon)\bigr)h^3p_c
                         =-\alpha(1-\varepsilon)h^3p_c ,
\]
using the angular construction of \(m\) and \(\varepsilon<1\).

Off-axis Taylor terms inside the cones are controlled by \(p_c\asymp x^2|(\eta,U)|^2\). For the changed quartic bound them by \(C h^4 |x|^3|(\eta,U)|\), and for the cubic by \(C h^3x^2|(\eta,U)|\). They cost an arbitrarily small fixed fraction of \(h^3p_c\) and \(C(h^5\langle z\rangle^4+h^3\langle z\rangle^2)\) by Young's inequality. The same bound includes the \(O(h^2)\) quartic coefficient error, the \(O(h)\) changed cubic, and the lower polynomial rows. The scalar term involving \(m\) costs a small further fraction of \(h^3p_c\) and \(Ch\). Within these cones \(h^4|z|^4\) is bounded by a constant times \(h^4x^4\), which is controlled by the negative opening row. On the angular transition and away from the inner cones \(p_c\ge d_* |z|^4\) at large radius. Thus the \(O(h^4|z|^4)\) changed quartic and any desired fixed multiple of \(h^4|z|^4\) are absorbed by the negative critical part for small \(h\). The cubic term is absorbed there using \(C |z|^3\le \delta |z|^4+C_\delta\). All terms on the fixed bounded region cost \(Ch\).

The Weyl to anti-Wick comparison of (2) has form error \(C(h^3W+h^2)\) by the second derivative bounds of the physical degree-four and degree-two rows. To absorb this error and the remaining \(C h^3 W\), use \(h^3 W\le \varepsilon h^4 W^2+C_\varepsilon h^2\). The \(h^5W^2\) term is absorbed for small \(h\). This proves the form inequality
\[
 \dot B_\alpha+\gamma(B_\alpha-C_0)\le
                     -d(R_h+h^4W^2)+Ch I .
 \tag{3}
\]
All coefficients here are those of the actual Weyl polynomial, including its changing lower rows. The common graph product rule justifies (3) first on graph trajectories and then as a form inequality at each strict reading.

## The shrinking spectral estimate

Use the regularization of spectral capture, replacing \(m\) by \(m^\#(z)=\chi(\sqrt h z)m(z)\) with \(\chi=1\) outside a fixed ball. The two bounded differences \(B_\alpha^\#-B_\alpha\) and \(\dot B_\alpha^\#-\dot B_\alpha\) are \(O(h)\), because the compensating symbol is supported on \(|z|\lesssim h^{-1/2}\) and the physical Weyl commutator with \(hA\) has only first and third terms. In particular (1) and (3) hold for the regularization, with changed constants. Let
\[
     D=U_t^*(B_\alpha^\#)^{-1} U_t,\qquad a_0=C_0^{-1}.
\]
Its bounded strict-time derivative is the negative inverse sandwich of the material derivative, transported by \(U_t\). In particular (3) implies
\[
                D'\ \ge\ \gamma D(1-C_0D)-C h I .
 \tag{4}
\]
The double commutator estimate of spectral capture survives the constant change of dilation coefficient:
\[
                 \|[D,[D,D']]\|\le C h^{5/2}.
 \tag{5}
\]
In \(Y=\sqrt h z\) the new leading normal rows of \(B_\alpha^\#\) and its material derivative are \(h x^2(a_{\parallel}\eta^2+B(U))\) and \(h x^2(-3a_{\parallel}\eta^2+(-3+2\alpha)B(U))\). Their transverse bracket vanishes identically. Every other critical contribution to their bracket has at least three normal letters, including the longitudinal bracket of those displayed rows. Thus the global \(O(\sqrt h)\) gain for the symbol bracket proved in spectral capture applies with \(\alpha\) in place of \(1\). The reciprocal parametrix and the inverse sandwich have no first-order Weyl correction to their leading scalar symbols, and the second commutator supplies one further factor \(h\). This yields (5). The same graph-to-Hilbert inverse identity and density used there give the strong differentiation of \(D\) on strict compact time intervals.

The transported inverse in (4) has the same strong limit as the \(B_1\) inverse. Indeed the form difference is a multiple of \(h^2m^w\) plus a bounded \(O(h)\) term. Its absolute quadratic form is bounded by \(C\sqrt h(R_h+I)\) using \(|h^2 m|\le C\sqrt{h}\,(h^3p_c)^{1/2}\) and the unit-parameter Weyl to anti-Wick error \(O(h^2)\). By polarization it has the same bound after sandwiching its form by \((R_h+I)^{-1/2}\) on both sides. The form resolvent identity and (1) therefore give \(\|(B_\alpha^\#)^{-1}-B_1^{-1}\|\le C\sqrt h\). If \(P_{\rm out}\) is the fixed-source outer projection, the inverse limit on \(\ker P_{\rm out}\) is \(a_0 I\), as required below.

Choose \(0<\rho<\beta<5/6\) and a sufficiently small fixed \(\delta_*>0\). On \(\sigma\ge S\) put \(\delta(\sigma)=\delta_*e^{-\beta(\sigma-S)}\) and \(X=(a_0-D)/\delta\). Use the nonnegative smooth cutoff \(f\) from spectral capture with \(f'=g^2\), \(g\) supported in \((1,2)\), and \(f=1\) on \([2,\infty)\). For bounded self-adjoint \(X\) in a strict interval the centered Fourier identity gives
\[
 \left\| \frac{d}{d\sigma}f(X)-g(X)X'g(X)\right\|
 \le C_g\|[X,[X,X']]\| .
\]
On the spectral support of \(g(X)\), \(D=a_0-\delta X\), so
\[
 \gamma D(1-C_0D)/\delta=\gamma(1-C_0\delta X)X .
\]
Also \(X'=\beta X-D'/\delta\). Choose \(\gamma(1-2C_0\delta_*)>\beta\). Since \(h/\delta\le e^{-S}/\delta_*\) for all \(\sigma\ge S\), (4) gives \(g(X)X'g(X)\le0\) for large \(S\). The commuting \(\beta X\) part contributes zero to the double commutator. Thus
\[
 \frac{d}{d\sigma} f(X)\le C h^{5/2}\delta^{-3} I,\qquad
 \int_S^\infty h^{5/2}\delta^{-3}\,d\sigma
    =\frac{\delta_*^{-3}e^{-5S/2}}{5/2-3\beta}.
 \tag{6}
\]
For a target \(\sigma=T\), choose \(S=(1-\rho/\beta)T+\beta^{-1}\log(\delta_*^{-1})\), so \(\delta(T)=h(T)^\rho\). The initial cutoff expectation at \(S\) tends to zero on every fixed \(u\in\ker P_{\rm out}\) by strong convergence of the transported inverse and bounded continuous functional calculus with the fixed \(\delta_*\). Equation (6) gives the same at \(T\). At that target, the spectral cutoff equals one when the physical inverse lies below \(a_0-2h^\rho\). In particular it detects all \(B_\alpha^\#\ge C_0+C_\rho h^\rho\) for a sufficiently large fixed \(C_\rho\). Hilbert norm transfer to \(B_\alpha\) follows by the separated-projection estimate of spectral capture, because their inverses differ by \(O(h)\) in norm and slightly enlarging \(C_\rho\) leaves a gap of order \(h^\rho\). The leakage norm is \(O(h^{1-\rho})\). Therefore, for every fixed Hilbert \(u\in\ker P_{\rm out}\),
\[
              \big\|{\bf1}_{[C_0+C_\rho h^\rho,\infty)}(B_\alpha)
                                     U_t u\big\|\longrightarrow0 .
 \tag{7}
\]
The strong-limit hypothesis for the initial cutoff was used only at a fixed spectral width and only on this fixed vector. Consequently (7) requires no density of graph vectors within that projected subspace.

## Pointwise exclusion of positive energy barriers

Use \(Z=hz\), \(r_h(z)=h^3p_c(z)\), and the positive weight
\[
 G_h(Y)=h^\rho+h p_c(Y)+h^{3/2}\langle Y\rangle^3+
                          h^2\langle Y\rangle^4,\qquad Y=\sqrt h\,z .
\]
The Weyl symbol \(b_\alpha^\#\) satisfies
\[
 b_\alpha^\#-C_0
 \ge c r_h(z)+d|Z|^4-A_3(c,Z)-Ch(1+|Z|^3+|Z|^2) .                 \tag{8}
\]
Here \(A_3(c,\cdot)\) is the actual critical cubic. To see the bound integrate the positive quartic derivative at fixed \(z\). The cubic variation after multiplication by \(h^3\) is \(O(h|Z|^3)\), the quadratic and smaller terms have size \(O(h(1+|Z|^2))\), and \(h^2m^\#\) costs a small fraction of \(r_h(z)\) plus \(Ch\). Thus the smaller quartic and lower terms are absorbed by the positive opening and the scalar error as needed.

The following three detectors have asymptotically zero coherent-state probability on \(U_t u\) for every fixed \(u\in\ker P_{\rm out}\). The physical coherent-state transform uses the fixed unit oscillator Gaussian. Constants in the thresholds can be chosen sufficiently large at fixed \(\rho\) and fixed angular cutoffs.

- In a fixed sufficiently narrow cone about a negative-cubic orientation, \(|z|\ge L h^{-1+\rho/3}\).
- At a fixed positive angular distance from all four oriented critical rays, \(|z|\ge L h^{-(3-\rho)/4}\).
- In any angular direction, \(r_h(z)\ge L(h^\rho+|Z|^3)\).

Indeed in a sufficiently narrow negative-cubic cone \(-A_3(c,Z)\ge c'|Z|^3\). In the second region \(p_c(z)\ge c'|z|^4\), so \(r_h\) absorbs the critical cubic for large \(|z|\). In the third region the first term of (8) absorbs the critical cubic by choosing \(L\) large. Keep a positive fraction of \(r_h\) and the opening in each case. On a slightly enlarged detector region, with constants enlarged in the original detector to give fixed plateau margins, these observations give
\[
 b_\alpha^\#-\ell\ \ge d_1\,\big(G_h(Y)+|C_0-\ell|\big)               \tag{9}
\]
for every \(\ell\le C_0+C_\rho h^\rho\), with \(d_1>0\). The terms in \(G_h\) with \(\langle Y
angle\) in place of \(|Y|\) differ by terms controlled by \(r_h+|Z|^4+|Z|^3+h^\rho\). This follows directly from \(h^{3/2}\langle Y\rangle^3\lesssim |Z|^3+h^{3/2}\), and the degree-four equivalent. Any fixed bounded phase region also lies outside each enlarged detector for small \(h\).

Here are the derivative estimates needed to turn this symbol separation into the claimed Hilbert bound. Set \(Y_1=h^{-\rho/6}Y\), with Weyl parameter \(\hbar=h^{1-\rho/3}\). The weight \(G_h\) and \(G_h+|C_0-\ell|\) are uniformly polynomially moderate and have all fixed derivatives bounded by constant multiples of themselves in these coordinates. For the quartic sum-of-squares term write \(p_c=\sum_\nu q_\nu^2\) with \(q_\nu\) quadratic. The factors \(\sqrt h\,q_\nu(Y)\) are bounded by \(G_h^{1/2}\). Their first derivatives in \(Y_1\) are bounded by \(C\sqrt h\,h^{\rho/6}|Y|\le C G_h^{1/2}\), since \(\sqrt h|Y|\le G_h^{1/3}\) and \(h^\rho\le G_h\). Their second derivatives cost \(C\sqrt h\,h^{\rho/3}\le C h^{\rho/2}\). Taylor expansion of each factor gives polynomial moderateness under arbitrary \(Y_1\) shifts. For the radial terms the usual polynomial moderateness of \(\langle Y\rangle\) gives the same estimate since \(h^{\rho/6}\le1\). The symbol \(b_\alpha^\#-C_0\) and its fixed \(Y_1\) derivatives are bounded by \(C_kG_h\). The only nonpolynomial row is \(h^2m^\#\), which has amplitude at most \(C\sqrt{h}\,r_h^{1/2}\). Its \(k\)-th \(Y_1\)-derivative for \(k\ge1\) is at most
\(C_k h\,h^{\rho k/6}\langle Y\rangle^{2-k}\).
For \(k=1\) this is bounded by \(C h^{1/2+\rho/6}G_h^{1/3}\le C G_h\), since \(h^\rho\le G_h\) and \(\rho<1\). Higher derivatives use \(h\,h^{\rho k/6}\le h^\rho\). The row is identically zero near \(Y=0\) by regularization, so these estimates apply smoothly through its transition.

For the bounded detector cutoffs in the first two regions, take radial cutoffs of the stated scaled radius and fixed smooth angular cutoffs. Their \(Y_1\) derivatives are bounded on their supports and uniform under \(h\). For the third, use a cutoff of \(r_h/(h^\rho+h^{3/2}\langle Y\rangle^3)\), increasing from zero to one on a bounded interval about the chosen threshold. In the transition \(r_h\) and the denominator are comparable. The first derivative bound for each sum-of-squares factor can there be refined to \(C(h^\rho+h^{3/2}\langle Y\rangle^3)^{1/2}\), exactly as above, and the same holds for all higher derivatives. The denominator is a moderate weight. The quotient thus has bounded derivatives on the transition. Smoothly enlarged radial, angular and normal-energy cutoffs give the same bounds and preserve (9). This justifies all fixed symbol seminorms of the detectors.

For a detector \(q_h\), divide it by \(b_\alpha^\#-\ell\) on the guard (9) and extend by zero off the support. Its derivatives have the bounds of the reciprocal weight \((G_h+|C_0-\ell|)^{-1}\) by the preceding estimates. Correct its right Weyl product with \(b_\alpha^\#-\ell\) recursively, using the same division for each finite coefficient. Each retained term is supported within the guard, and the uniform weighted Weyl expansion in the constant metric gives norm remainder \(O(\hbar^N)\) for any desired \(N\), because the product of the two weights is one. This uses the full symbols on the whole \(Y_1\) space, including the unbounded portion of a detector. No cutoff at an outer radius is needed.

For each fixed \(h\), the weighted symbol identities apply on the Schwartz core and extend to the operator domain in (1), using graph density and the bounded factored remainder. Applying this factorization to an eigenvector at \(\ell\) gives \(\|q_h^w \phi_\ell\|=O(\hbar^N)\). There are \(O(h^{-8})\) eigenvalues, counting multiplicities, in the window \(\ell\le C_0+C_\rho h^\rho\). The count follows from \(B_\alpha^\#\ge d h^4W^2\) and the number of four-mode occupations at \(W=O(h^{-2})\). Cauchy–Schwarz over the eigenbasis absorbs this fixed polynomial count by increasing \(N\). Consequently the detector has norm \(o(1)\) on this spectral window. Its operator norm outside the window remains uniformly bounded, so (7) applied to \(B_\alpha^\#\) yields \(\|q_h^w U_t u\|\to0\). Finally \((q_h^w)^*q_h^w=\operatorname{AW}(q_h^2)+O(\hbar)\) in norm. Indeed the product estimate uses the parameter \(\hbar\), and the physical Gaussian, after scaling to \(Y_1\), has covariance of order \(\hbar\). The uniform second-order Taylor bound gives the Gaussian comparison. Choose the detector identically one on the region whose probability is being tested. This proves all three exclusions.

As \(\rho\) increases to \(5/6\), the negative-ray radius exponent \(1-\rho/3\) approaches \(13/18\), and the off-characteristic radius exponent \((3-\rho)/4\) approaches \(13/24\). The bounded cubic chart has longitudinal radius \(h^{-2/3}\). The extra negative-ray interval between exponents \(2/3\) and \(13/18\), and the positive cones where the negative normal energy balances the positive critical cubic, remain subject to the larger-scale problem.

## Replay

The companion verifies the source digests, the axial coefficient cancellations, the fixed-window to shrinking-window time exponents, and the symbol-weight scaling of the three detectors. The statements about the full Hamiltonian follow from the proof.

~~~sh
python ch39-radiation-four-standing-residual-energy.py \
  --normal ../radiation-four-standing-normal-integral/README.md \
  --spectral ../radiation-four-standing-spectral-capture/README.md
~~~
