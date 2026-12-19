# Longitudinal Hardy control and scaled compactness for three-standing radiation

For the actual three-standing radiation model near its first strict postcritical opening, we prove a shift-uniform second transverse moment and a longitudinal dilation estimate. Finite outgoing channels are then strongly compact in time and scaled radius on each compact shell. The construction uses a smooth real symplectic shear eliminating one mixed derivative and an order-zero correction canceling the remaining dangerous third Moyal terms of the squared action.

[Transverse action tightness](https://github.com/the-omega-institute/trureturing-experiments/blob/37d3af299952688762950e3345991c63819cc411/experiments/quantum-geometry/radiation-three-standing-transverse-tightness/README.md) · [Weak radial trace identity](https://github.com/the-omega-institute/trureturing-experiments/blob/c0ad0c38e1e5a00539bc398443a6cb208aec3605/experiments/quantum-geometry/radiation-three-standing-channel-traces/README.md)

## Canonical removal of the mixed longitudinal derivative

Use the analytic positive-drift clock \(t\), original physical generator \(A(t)\) and positive oscillator weight \(W=1+N_1+N_2+N_3\). On a compact strict interval \(I\), the real outgoing pole and chirp frame of the moving boundary construction has canonical coordinates \((x,\eta,U)\). The quartic's terms with longitudinal position degree at least two are exactly
\[
 g x^3\eta+x^2\bigl(B[U]+\eta a_1^TU+h_2\eta^2\bigr),\qquad
 g>0,\quad B=B^T<0 .
\]
In particular the \(x^4\) and \(x^3U\) coefficients vanish. The cubic vanishes on the odd longitudinal plane by the physical half-period symmetry, so it has no pure \(x^3\) or \(x^2\eta\). Write \(J_\perp=\operatorname{diag}(J,J)\), \(J_{12}=1\), for the transverse Poisson matrix, and solve
\[
             (2B-3gJ_\perp)c=a_1 .
\]
This matrix is invertible since its symmetric part is definite. Use the change of variables
\[
             U_{\rm new}=U+c\eta,\qquad
             x_{\rm new}=x+c^TJ_\perp U_{\rm new},\qquad
             \eta_{\rm new}=\eta .
\]
The Poisson brackets give the canonical relations directly. In the inverse substitution \(U=U_{\rm new}-c\eta\), \(x=x_{\rm new}-c^TJ_\perp U_{\rm new}\), the coefficient column of \(x_{\rm new}^2\eta U_{\rm new}\) is \(a_1-2Bc+3gJ_\perp c=0\). The outgoing ray and \(g,B\) are preserved. The vector \(a_1\), and hence \(c\), lies in the remaining odd transverse pair, since the quartic in the old chart is even in the even pair and \(B\) is block diagonal. The all-odd restriction of the cubic still vanishes. The degree-two connection of the new moving metaplectic frame is included in the full new symbol \(P(t,x,\eta,U)\), where we resume the original letter names for its coordinates. It changes only the lower-degree terms.

Let \(M(t)\) implement this full real frame. In these coordinates the shifted path \(u=M^*u_\delta^{\rm ph}\) has generator \(C_\delta-i\delta D_\delta\), where the real generator is \(P^w=M^*A M-iM^*M'\). Here \(D_\delta=M^*D_\delta^{\rm ph}M\) and \(C_\delta-P^w\) is a degree-four polynomial with coefficients \(O(\delta^2)\), uniformly on \(I\). Set \(W_t=M^*WM\), \(v=\sqrt\delta W_t u=M^*(\sqrt\delta Wu_\delta^{\rm ph})\). The shifted form satisfies \(D_\delta\ge cW_t^2\), and
\[
          \sup_t\|u(t)\|\le\|\psi\|,\qquad
                       \int_I\|v(t)\|^2dt\le C\|\psi\|^2 .
\]
All first time derivatives below hold the new moving coordinates fixed, with the connection already included. The use of moving observables follows by pulling them back by \(M(t)\), including their connection term in the physical energy derivative.

## Quadratic expansion of the scattering action

Put \(\zeta=(\eta,U)\), \(S=1+|\zeta|^2\), \(R=(1+x^2+S)^{1/2}\), and \(T=x\eta\). Use the admissible metric
\[
                k=dx^2/R^2+|d\zeta|^2/S
\]
with uncertainty parameter \(S\). It has the same canonical coordinates and weight inequalities as the two-standing moment proof. The longitudinal uncertainty factor is \(R\sqrt S\ge S\), and the transverse factor is \(S\). The triangle inequalities for \(R,\sqrt S\) give slow variation and symplectic temperance. We use the Weyl product estimate with \(j\)-th remainder of weight \(m_1m_2/S^j\) for symbols of weights \(m_1,m_2\), and Fefferman–Phong for nonnegative symbols of weight \(S^2\), with bounded loss. In particular weight \(S\) symbols act boundedly relative to \(S^w\), and weight \(\sqrt S\) symbols relative to \((S^w)^{1/2}\), by applying the same inequality to their squared Weyl symbols. [Admissible-metric Weyl calculus and Fefferman–Phong inequality, Sections 2.3 and 2.5](https://webusers.imj-prg.fr/~nicolas.lerner/ch2booklerner.pdf)

The affine scattering construction applies to the new frame as well. In the outgoing high-phase cone put \(z=U/x\), \(\rho=1/x\), \(e=P/x^4\), \(P_y=\partial_{(\eta/x)}(P/x^4)>c\). Write \(\ell\cdot U\) for the \(x^2\) coefficient linear in \(U\), \(U_*=-B^{-1}\ell/2\) for the frozen oscillator center. The co-rotating scaled scattering data satisfy the sharper Taylor expansion
\[
 b_\infty=z-\rho U_*+O\bigl((|z|+|\rho|+|e|)^2\bigr).
 \tag{1}
\]
Indeed, in the normalized energy graph \(y=O(|e|+(|z|+|\rho|)^2)\) the first transverse derivative of \(P/x^4\) is \(2Bz+\rho\ell\) to linear order. The eliminated \(\eta A_1\) coefficient is exactly the only possible linear-in-\(y\) term in this derivative. The denominator \(P_y\) is \(g\) at the origin. After centering \(U/x_0\) by \(\rho_0 U_*\), the co-rotating equation therefore has the same bounded oscillator group and an integrable remainder quadratic in \(z_0,\rho_0,e_0\). The Taylor factors each gain at least \(e^{-s}\) after changing to the log radius \(s=\log(|x|/|x_0|)\) and scaling the energy as \(e=e_0e^{-4s}\). Smoothness and differentiated estimates follow by the integrable variational equations for this co-rotating evolution. In particular (1) holds with its differentiated Taylor remainders and with fixed time derivatives.

Let \(\mathcal I=x^2(-b_\infty^TB b_\infty)\) be its frozen invariant and choose the positive global order-two action \(J\) of the transverse tightness proof in this frame. Its local expression is
\[
 J=C_*+\lambda(\mathcal I+\mathcal I^2/x^2+x^2e^2),\qquad \lambda>0 .
\]
The earlier global patch uses the position and slope of the symmetric-pole chart, both expressed by the present real canonical linear map. The patched middle observable is the square of that original chart position times the corresponding shifted slope power. Canonical covariance transports its exact characteristic bracket inequality and the strict margin on the angular transition. In the inner outgoing cone the two chart positions are uniformly comparable, and the local action above uses the new position. The local invariant and the frozen absolute-energy branch use the full new moving symbol \(P\), whose quadratic connection does not affect those margins. The frozen bracket and the time bound are
\[
      \{J,P\}=-2\lambda P_y\mathcal I^2-6\lambda P_y(x^2e)^2,\qquad
                     |\partial_t J|\le C J
 \tag{2}
\]
on the local cone. The second estimate follows from the fixed-frame derivatives of the vanishing coefficients, giving \(\partial_t e=O(|e|+(|z|+|\rho|)^2)\). Globally \(\partial_t J+\{J,P\}\le CJ\), with \(J\) positive elliptic away from the outgoing cone.

Write \(K_f=P/x^2=gT+K_0\) locally. All remaining monomials in \(P/x^2\) have longitudinal position power at most zero and belong to \(S(S,k)\) in the cone. In particular \(x e=g\eta+O(S/R)\). By (1),
\[
 J=J_{\rm q}+S(R^{-1}S^{3/2},k),\qquad
 J_{\rm q}=C_*+\lambda\bigl(-(U-U_*)^TB(U-U_*)+g^2\eta^2\bigr).
 \tag{3}
\]
This notation for the remainder includes all derivative bounds. They follow by differentiating the normalized scattering formula and the finitely many polynomial powers, using \(R\asymp |x|\) in the cone and \(\sqrt S\le R\). It also gives \(J\asymp S\) by choosing the local cone small, absorbing the \(O(S/R)\) in \(x e\) and the quadratic error of (1). Outside the cone \(S\asymp R^2\), and the ordinary elliptic symbol estimates give \(J\asymp S,\ J\in S(S,k)\) globally. Thus the squared action, after adding a sufficiently large scalar, is a positive form comparable to \(\|S^w u\|^2\).

## Removing the extra third Moyal term

For a polynomial of degree at most four the commutator with \(J^2\) has its Poisson term and a third Moyal term. Near the outgoing ray, let a monomial of \(P\) have longitudinal position count \(r\) and normal count \(d\), with \(r+d\le4\). Let \(k_x,k_\eta,k_\perp\) count the three derivatives of the polynomial in the longitudinal position, longitudinal momentum and transverse letters. The product estimates for the third term give the weight
\[
 R^{r-k_x-k_\eta}S^{\,2+(d-3-k_\perp)/2}.
 \tag{4}
\]
This uses the complementary symplectic derivatives on \(J^2\). A nonzero term with \(r-k_x-k_\eta\le0\) is bounded by \(S\), since \(r+d\le4\) and \(\sqrt S\le R\). The only other possibilities are \(r=2,d=2,k_\perp=2\), and \(r=1,d=3,k_\perp=3\). For the first, \(k_x=1\) and the polynomial term is from \(x^2 B[U]\). The eliminated \(x^2\eta a_1^TU\) is absent and would have contributed at this step. For the second the polynomial term is \(x\) times a homogeneous transverse cubic, allowed by the actual three-mode couplings. A quartic \(x^3\eta\) can only have \(r-k_x-k_\eta=0\) in a nonzero third derivative. Lower degrees also have \(r-k_x-k_\eta\le0\).

In both exceptional contractions the substitution of \(J_{\rm q}^2\) for \(J^2\) costs \(S\), by (3). A third normal derivative of \(J_{\rm q}^2\) is affine linear in \(\eta,U\). Consequently the third Moyal term has the form \(x(a^TU+b\eta+c_0)+S(S,k)\), with smooth coefficients. The \(x^2 B[U]\) contribution uses \(\partial_\eta\partial_U^2 J_{\rm q}^2\) and is a multiple of \(x\eta\). The pure transverse cubic derivative can contribute the additional \(x U\) and \(x\) terms.

Add a real bounded correction
\[
                           j_1=x^{-1}(\beta^TU+\gamma)
\]
inside a sufficient inner outgoing cone. Its leading frozen bracket is
\[
 \{j_1,P\}
   =x\bigl(\beta^T(2J_\perp B-g)U+\beta^TJ_\perp\ell-g\gamma\bigr)
          +S(S,k).
 \tag{5}
\]
Indeed its \(x\)-derivative pairs with the leading \(g x^3\) velocity, while its transverse derivative pairs with \(x^2(2B U+\ell)\). All other derivatives of \(P\) in that expression have the indicated lower weight. The term \(x^2\eta A_1\) is absent. The matrix \(2J_\perp B-g\) is invertible, because \(2J_\perp B\) is similar to real skew-symmetric and \(g>0\). Choose \(\beta,\gamma\) smoothly to cancel \(a^TU,c_0\) by (5). The remaining term \(bT\) will be absorbed by the \(K_f\) square. Extend \(j_1\) by a real smooth high-phase cone cutoff. The cutoff derivative in its bracket is order two on a transition separated from the ray, where \(S\asymp R^2\). The cutoff is one on the inner region in which the cancellation is used. The time derivative and the third Moyal term of \(j_1\in\Gamma^0\) have bounded symbols. Put \(F=J^2+j_1+C_2\) with positive scalar \(C_2\) large enough for equivalence of its form to the squared \(S^w\) norm.

The exact local negative Poisson term from (2) is
\[
                   \{J^2,P\}=-4\lambda JP_y\mathcal I^2-12\lambda JP_y K_f^2 .
\]
The factorized square bound for \(QK_f^2\), \(Q=JP_y\), is the same scalar adapted-calculus inequality as for two standing modes. For precision, extend \(Q\) positively with \(Q^w\ge c S^w\), by extending \(P_y\) close to \(g\) in a small cone and using the large constant in \(J\) to absorb the bounded anti-Wick loss of its order-two positive part. Extend \(K_0\) in the same adapted class. The exact identity for \(T\#Q\#T\) and its Weyl expansion give \(T\#Q\#T-T^2Q\in S(S,k)\): the double commutator uses the dilation field, and the even corrections of the symmetrized product with \(T^2\) have weight \(S\) by their longitudinal derivative factors. Also \(K_0\#Q\#K_0-K_0^2Q\in S(S,k)\) by cancellation of the imaginary first corrections. In the mixed product \(T\# Q\#K_0+K_0\#Q\#T\), the real second remainder of \(Q\#K_0\) has weight 1 and is paired with \(T\). Its imaginary first term has weight \(S\) and is differentiated by the exact dilation commutator. Thus the mixed error has form bounded by \(C\|T^w u\|\|u\|+C\|S^w u\|^2\); all second product corrections of \(QK_0\) against \(T\) have weight \(S\). Use \(g T^w=K_f^w-K_0^w\) and absorb this mixed error as well as the surviving Moyal term \(bT\) into any fixed small fraction of the retained \(K_f\) square. This yields
\[
                   (QK_f^2)^w\ \ge\ c (K_f^w)^*S^w K_f^w-C(S^w)^2
\]
in the localized estimate. The nonnegative \(JP_y\mathcal I^2\) has weight \(S^3\), and can be discarded with error bounded in form by \(C(S^w)^2\). For example use Gaussian anti-Wick comparison in the fixed canonical coordinates: the second derivatives of its symbol have weight \(S^2\), and higher derivatives obey the same adapted bounds. Gaussian convolution preserves the needed bounds and gives the stated form loss. The dilation derivatives, products and correction weights in these arguments involve the same longitudinal canonical pair and a four-dimensional Euclidean transverse block. Their constants are uniform on \(I\).

On any fixed angular transition inside the local cone and separated from the outgoing pole, the negative bracket above is bounded above by \(-c R^6\) at high phase. Indeed \(\mathcal I^2+K_f^2\gtrsim R^4\) there, by \(\mathcal I+x^2e^2+1\asymp S\), or directly by the lower bound on \(|U/x|^2+e^2\). The order-four time derivative and order-two correction do not change this margin. With a smooth squared partition into inner cone, transition and exterior, the exact global consequence is
\[
 \langle u,((\partial_t F)^w+i[P^w,F^w])u\rangle
 \le C\|S^w u\|^2
    -c\|W_t^{3/2}\chi_r^w u\|^2
    -c\|(S^w)^{1/2}K_f^w\chi_p^w u\|^2 .                         \tag{6}
\]
Here \(\chi_p\) is supported in the inner cone, and \(\chi_r=1\) on the high-phase transition of the Hardy cutoff to be used below. This partition can be chosen so the remaining component vanishes near that transition or is wholly outside the Hardy cutoff. To obtain (6), put the local square inequality on \(\chi_p^w u\), and the order-six negative margin on \(\chi_r^w u\) using the ordinary anti-Wick order-four error there. Outside the local cone use the global differential inequality for \(J^2\), including the order-two perturbation from \(j_1\). The same order-four anti-Wick error is bounded in the \(S^w\) norm on that region because \(S\asymp R^2\). The squared partition sandwich of an order-six symbol differs from its Weyl form by order two, as the first Moyal terms cancel and the next terms involve derivatives of cutoffs, supported in the separated region or at bounded phase. Thus these localization errors obey the same upper bound. This accounts for all transition terms in the corrected \(F\).

## The longitudinal Hardy square

With the same nested angular supports define \(K_c=\chi K_f\), where \(\chi=1\) near the outgoing rays at high phase and vanishes outside the exact local cone. Extend \(K_c\) by zero. For the frozen derivative plus the actual time derivative,
\[
 (\partial_t+\{\cdot,P\})K_c
 =-2x^2P_yK_c+\chi(g'T+\partial_tK_0)
                           +((\partial_t+\{\cdot,P\})\chi)K_f.
\]
This follows from \(\{P/x^2,P\}=-2x^2P_y K_f\), and the identities defining \(K_f,K_0\) at fixed moving coordinates. In particular \(\partial_tK_0\) has adapted weight \(S\). Extend \(L=x\sqrt{P_y}\) from the support as a real order-one symbol, with \(L=\sqrt g\,x+L_0\) and \(L_0\) of adapted weight \(\sqrt S\). Indeed \(P_y-g=O(\sqrt S/R)\) locally with the same scaled derivative bounds, and the difference may be smoothly cut off there.

For the Weyl operators, write \(K=K_c^w\), \(L=L^w\). Exact quadratic dilation differentiation and the adapted product rule give
\[
 [K,L]=-igL+E,\qquad E^*=-E,\qquad
 E\in\operatorname{Op}^w S(\sqrt S,k),\quad
 [E,L]\in\operatorname{Op}^w S(1,k).
\]
On \(\chi=1\) this follows from \([T^w,x]=-ix\). Commutators of \(T\) with \(L_0\) are exact dilation derivatives, those of \(K_0\) with \(x\) are exact \(\eta\) derivatives, and the other commutators gain an adapted uncertainty factor \(S^{-1}\). At the angular transitions and the exterior, \(S\asymp R^2\), so the isotropic errors have the stated adapted weights. These statements extend across the support partition by the Weyl expansion and its lower-order remainder. The previous two-standing Hardy identity is purely algebraic:
\[
 -\{K,\{K,L^2\}_+\}_+
    =-4LK^2L+2LKE-2EKL-\{K,[E,L]\}_+ ,
 \qquad \{a,b\}_+=ab+ba .
\]
It holds by expanding products and substituting \(E=[K,L]+igL\). Thus the first term controls \(\|KL u\|^2\), the two mixed terms are absorbed by a small fraction of this norm plus \(C\|S^w u\|^2\), and the last term is bounded in form by \(C(\|K u\|^2+\|u\|^2)\). The exact Weyl derivative of \(K\) agrees with the anticommutator \(-\{L^2,K\}_+\), plus the last two terms in the symbol derivative above and bounded quantization errors. The commutator Moyal remainder is order zero. The symmetric product of the order-two symbols \(L^2,K_c\) has order-zero remainder, and replacing \((L^2)^w\) by \((L^w)^2\) costs even lower order. Their mixed forms with \(K\) are bounded in terms of \(\|Ku\|^2+\|u\|^2\). The term \(\chi g'T\) is bounded relative to \(K\) and \(S^w\), and \(\chi\partial_tK_0\) is bounded relative to \(S^w\). The cutoff derivative contributes an order-six form supported on the transition, bounded by \(C\|W_t^{3/2}\chi_r^w u\|^2+C\|S^w u\|^2\). Localizing this term costs only order two, because the top symbol is supported where \(\chi_r=1\) and the first anticommutator corrections cancel.

It follows that adding a sufficiently small fixed multiple \(\nu K^2\) to \(F^w\) in (6) retains negative margins for \(\|KL u\|^2\), \(\|W_t^{3/2}\chi_r^w u\|^2\) and \(\|(S^w)^{1/2}K_f^w\chi_p^w u\|^2\). Its upper energy error is \(C(\|S^w u\|^2+\|K u\|^2)\). In particular this also controls the integrated norm of \((S^w)^{1/2}Ku\): apply the last square on the inner cone, the transition order-six bound there, and the vanishing high-phase exterior of \(K_c\) on the third part of the partition. The order-zero commutators with the partition cutoffs are supported away from the outgoing ray and cost at most the \(S^w\) norm. It then controls \(\|Kx u\|\) in the time integral. In fact \(L=\sqrt g\,x+L_0^w\), and \([K,L_0^w]\) has weight \(\sqrt S\) by the same product estimates. This gives \(\|K L_0^w u\|\le C\|(S^w)^{1/2}Ku\|+C\|(S^w)^{1/2}u\|\).

For the shifted damping in the squared action, \(W_t^{-1}\) has weight \(R^{-2}\) and \(D_\delta\) weight \(R^4\), with uniformly positive principal product. The normalized anticommutator of \(D_\delta,F^w\) has leading symbol \(2w_{\rm inv}^2 d_\delta F\), where \(w_{\rm inv}\) is the full symbol of \(W_t^{-1}\) and \(d_\delta\) the full damping symbol. The first Weyl corrections cancel by self-adjoint symmetry, and the remaining weight is \(S^2/S^2=1\). Fefferman–Phong gives the lower form bound \(c(S^w)^2-C\) from the positive principal multiplier and \(F\asymp S^2\). For \(K^2\), use \(\{D_\delta,K^2\}_+=2KD_\delta K+[K,[K,D_\delta]]\). The normalized last term has order zero. The first gives \(c\|W_t K W_t^{-1}v\|^2\), and \(W_t K W_t^{-1}=K+O(1)\). Thus it controls \(c\|Kv\|^2-C\|v\|^2\). The \(O(\delta^2)\) shifted real error normalized for the \(F\) commutator has weight \(O(\delta^2 S)\). For the \(K^2\) commutator it is bounded in form by \(C\delta(\|Kv\|+\|v\|)\|v\|\) in normalized variables. These errors are absorbed by the damped squares for small shifts. The \(O(1)\) remainders are bounded by the integrated unweighted dissipation estimate.

For fixed positive shift and \(\psi\in D(W)\), apply the \(W^2\)-moment to finite physical Hermite projections. The normalized real commutator is order six, the damping anticommutator has coercive order eight up to order-six errors, and the latter errors are absorbed by oscillator interpolation at fixed shift. This gives \(u_\delta^{\rm ph}\in L^2D(W^2)\cap C D(W)\), \((u_\delta^{\rm ph})'\in L^2\mathcal H\), by the Hilbert triple and the prior variational uniqueness. Smooth metaplectic covariance preserves these scales on \(I\). The energy product rule for \(F^w+\nu K^2\), including its time-dependent physical conjugation, follows by projection in those graph norms. We have proved
\[
 \sup_{t\in I}(\|S^w u\|^2+\|T^w u\|^2)
  +\int_I(\|S^w v\|^2+\|T^w v\|^2+\|Kx u\|^2)\,dt
                       \le C_I\|W\psi\|^2 .                     \tag{7}
\]
For \(T\) use \(gT=K_c-\chi K_0+g(1-\chi)T\). The latter two symbols have weight \(S\), because the last vanishes on the high-phase inner cone. All constants in (7) are independent of small \(\delta\), for inputs taken at a fixed source in the strict interval. The unscaled moments pass to the real solution by weak graph compactness and the established strong almost-every-target boundary convergence.


## Compactness on scaled radial shells

Fix a source within the strict interval and a time test supported strictly after it. We first work with \(\psi\in D(W)\). For such data the estimates of (7) and the angular dissipation theorem apply simultaneously. The scalar normalized damping acts on the shifted trajectories as
\[
 \|(W_t^{-1}D_\delta W_t^{-1}-d/w_o^2)v\|_{L^2_t{\cal H}}\longrightarrow0.
 \tag{8}
\]
Here \(d\) is the fixed-physical analytic time derivative of the quartic on the normalized outgoing axis, and \(w_o\) is the principal physical number symbol there. The asserted convergence follows by squaring the order-zero symbol difference, whose high-phase principal vanishes on the outgoing lifts, and using the positive angular measure concentration. Negative-order errors vanish by the fixed finite occupation estimate. Canonical conjugation is real, so both values are defined by the physical quartic and physical oscillator weight. The metaplectic connection stays in the real generator.

The full \(W_t\) is a positive elliptic quadratic plus scalar, with leading position term \(w_o x^2\). Terms in \(W_t-w_o x^2\) include \(x\) times a real linear form in \((\eta,U)\). The \(x\eta\) term is controlled by \(T^w\). For any real linear transverse letter \(Q\) one has
\[
 \delta\int\|xQ^w u\|^2
  \le \biggl(\delta\int\|x^2u\|^2\biggr)^{1/2}
       \biggl(\delta\int\|(Q^w)^2u\|^2\biggr)^{1/2}\longrightarrow0 .
\]
The identity before Cauchy–Schwarz uses the commuting operators \(x,Q^w\). The first factor is bounded by the \(W_t\) estimate, the second tends to zero by (7). The remaining quadratic powers have norm at most \(C\|S^w u\|\). This proves
\[
                \sqrt\delta(W_t-w_o x^2)u\longrightarrow0
                        \quad\text{in }L^2_t{\cal H}.              \tag{9}
\]
The mixed \(xU\) term in the physical weight therefore requires the second transverse moment of the bulk path.

We also need an unscaled shell estimate. Let \(m_L(x)\) be a smooth bounded increasing function of \(|x|/L\), with derivative supported in \(L/2\le |x|\le4L\) and \(\operatorname{sgn}(x)m'_L\ge c/L\) on \(L\le |x|\le2L\). Its oscillator graph action is uniformly bounded. The symbol of the first commutator with \(P^w\) is \(m'_L P_\eta\), with leading term \(g m'_L x^3\). Every other term is a linear combination of \(m'_L x^2\) times a normal linear letter, \(m'_L x\) times a normal polynomial of degree at most two, or \(m'_L\) times a polynomial of degree at most three. There are also lower degrees satisfying the same bounds. The \(x^2\) terms are bounded in form by any fixed small fraction of \(g m'_L x^3\) plus \(C\|S^w u\|^2\), using \(|x^2 m'_L|^2\le Cg x^3m'_L\) and Cauchy–Schwarz. The degree-two and degree-three terms are bounded by the same error by placing at most two normal letters on either side of the form. The coefficients and the finitely many derivatives of the rescaled multiplier used in reordering are uniformly bounded. The third Moyal term has \(m_L'''\partial_\eta^3P\), and is also bounded by that error. Thus integrating the shifted expectation of \(m_L\), with bounded endpoint expectations, gives
\[
 \int L^2\|\mathbf1_{L\le |x|\le2L}u\|^2 dt\le C\|W\psi\|^2.
\]
The shift error is bounded in absolute integrated form by \(C\int\delta\|W_tu\|^2\) because \(W_t m_L W_t^{-1}\) and its adjoint are uniformly bounded. The time-independent moving-frame multiplier is used in (and pulled back from) the moving equation with its connection, so no additional quadratic term is omitted. Summing dyadic shells with weights \(L^{-\epsilon}\), \(0<\epsilon<1\), gives \(\int\|\langle x\rangle^{1-\epsilon/2}u\|^2dt\le C_\epsilon\|W\psi\|^2\). The strong time-integrated Hilbert convergence therefore improves to strong convergence in \(L^2_{t,x}\) with squared weight \(\langle x\rangle\), by splitting at a finite position radius and then using the stronger moment for the tail.

On either end put \(\ell=1/(2x^2)\), and let \(\widetilde u=|x|^{3/2}u\) be the radial half-density. Diagonalize the transverse affine oscillator \(L^w\) from the \(x^2\) row by its smooth real transverse unitary \(V_\perp(t)\), including the affine displacement. Its finite-channel time connection has at most quadratic degree. Let \(\Lambda(t)\) be the diagonal operator with entries \(\lambda_n(t)\) on its fixed product Hermite basis. Define \(b_\delta=e^{-i\Lambda\log\ell/(2g)}V_\perp^*\widetilde u\). The leading radial action \(ig\partial_\ell+L^w/(2\ell)\) becomes \(ig\partial_\ell\). Use the real time variable \(\tau=\int^t g(a)\,da\), to make its coefficient exactly \(i\partial_\ell\). For each finite set of channels the \(L^2_{\tau,\ell}\) bounds of \(b_{\delta,n},\,\ell D_\ell b_{\delta,n},\,\ell^3 D_\ell^2 b_{\delta,n}\) follow from (7). Indeed in these variables the dilation is \(i(2\ell\partial_\ell+1)-\lambda_n/g\), and \(\eta\) is a first-order operator with highest coefficient \(i(2\ell)^{3/2}\) and zeroth coefficient of weight \(\ell^{1/2}\). The coefficients in its square consequently have powers \(\ell^3,\ell^2,\ell\) at orders two, one, zero. The finite-channel profiles converge strongly in time-integrated \(L^2\) with squared weight \(1+\ell^{-1/2}\) by the unscaled shell estimate. The logarithmic phases and the smooth transverse affine unitary preserve this convergence.

We record the exact restrictions on the remaining radial differential forms. Every scalar diagonal term of longitudinal derivative order two, three or four has highest radial power respectively \(\ell^2,\ell^4,\ell^6\), with each lower derivative losing at most one inverse radial power per derivative removed. This follows from the longitudinal terms \(x^2\eta^2,x\eta^3,\eta^4\), and the lower pure terms satisfy the same or stronger bounds. In each such form distribute the derivatives between the two arguments with derivative factors \(1,\ell D_\ell,\ell^3D_\ell^2\). The coefficients after removing these weights, including their first time derivatives, are bounded on a fixed small interval \(0<\ell<a_0\). They have no offdiagonal logarithmic phases because the mode is fixed. The Weyl form is Hermitian, and conjugation by its scalar log phase preserves that property.

The actual \(xR(U)\) terms and other multiplication terms are bounded on finite neighboring indices by \(C_n(1+\ell^{-1/2}+|\log\ell|)\), including the phase's time derivative. First-order offdiagonal terms have leading powers at least \(\ell\), because \(x^2\eta A_1\) was eliminated. Their lower multiplication terms have the indicated potential weight. Second-order offdiagonal terms have leading power at least \(\ell^{5/2}\): the largest original position power is one, occurring for \(x\eta^2\) times one transverse letter. The term \(\eta^2\) times a transverse polynomial has power \(\ell^3\). Third-order offdiagonal terms have leading power at least \(\ell^{9/2}\), from \(\eta^3\) times one transverse letter. Each coefficient loses one power for each radial derivative subsequently applied to it, also when differentiating its unit-modulus log phase. All channels involved are in a finite-neighbor set because the operators have degree at most four and the connection degree at most two. On \(0<\ell<2a\), integrate each second-order term once by parts, leaving \(\ell D_\ell\) on each argument with a factor bounded by \(C_n\sqrt a\). For each third-order term put \(\ell D_\ell\) on the first argument and \(\ell^3D_\ell^2\) on the second, also gaining \(C_n\sqrt a\). If the derivative hits the coefficient, leave its two derivatives on the second argument with weight \(\ell^3\), giving the same gain. All lower powers satisfy these bounds or fall under the first-order or potential estimates. This proves the needed bounds even for genuine terms with three transverse letters. The negative spatial end only changes constant signs in these monomial expansions.

## Time Fourier estimate and trace saturation

Let \(\theta\) be a smooth compact time cutoff supported in the strict interior after the source, now in the variable \(\tau\). Let \(\chi_a(\ell)\) equal one on \(0<\ell<a\), and zero for \(\ell>2a\), \(a<a_0/2\). Put \(f_{\delta,n}=\theta\chi_a b_{\delta,n}\). Large time frequencies are tested by \(Q_M=1-p(D_\tau/M)\), with \(0\le p\le1\) a real even smooth compact cutoff, equal to one near zero. It commutes with the radial operators. For a time-Lipschitz coefficient \(c\), \(\|[Q_M,c]\|\le C M^{-1}\|\partial_\tau c\|_\infty\), from the absolute first moment of the convolution kernel of \(p(D_\tau/M)\).

For fixed \(\delta>0\), the stronger graph regularity already used for (7) gives the ordinary time derivative of \(f_{\delta,n}\) in \(L^2\) and its unweighted radial derivative in \(L^2\). Indeed the real frame connection and affine connection are quadratic, and \(x^3D_x\) and every lower differential action have degree at most four in the oscillator graph. The logarithmic time factor is bounded by the physical position-square weight. The \(x^4\) graph term forces zero radial trace at \(\ell=0\). The time cutoff and radial outer cutoff permit integration over the whole time line and radial half-line, and the resulting identity follows by the usual zero-trace approximation in the ordinary first derivative norm and by the weighted derivative bounds for the higher forms.

Take the imaginary part of the integrated pairing of the filtered equation with \(Q_M f_{\delta,n}\). The time derivative and constant leading radial transport have real or zero integrated pairing. The diagonal real remainder has a real pairing after moving one time filter through its coefficient, and its commutator costs \(C_n/M\) by the uniformly bounded time derivatives of the weighted coefficients. For the offdiagonal first-order and potential terms transfer both filters to the test, \(Q_M^2 f_{\delta,n}\). Its unweighted and \(\ell^{-1/2}\)-weighted norm tends to zero as \(M\to\infty\) after the upper limit as \(\delta\downarrow0\), by the weighted strong convergence. For the offdiagonal second- and third-order terms the form estimate above gives \(C_n\sqrt a\), uniformly in \(M,\delta\). On the fixed positive radial annulus of \(\chi_a'\) the radial cutoff commutator has order at most three. Both profiles have uniformly bounded local \(H^2\), and the test has strong local \(H^1\) convergence by interpolation of the strong \(L^2\) convergence. Use one derivative on the test and at most two on a neighboring input to bound each resulting time-filtered commutator pairing by a quantity tending to zero in the same ordered limits. The bounded source from \(\theta'\) is treated directly by strong bulk convergence. These estimates include the time-dependent frame and preserve the fixed-\(a\) order of limits.

For the shifted part of the tested equation reconstruct the selected channel test from \(\theta\chi_a Q_M^2 f_{\delta,n}\) by the inverse log phase, affine oscillator change and radial half-density. Its \(x^2\) weighted norm times \(\sqrt\delta\) is bounded by the corresponding radial norm on \(b_\delta\), since \(x^2\) commutes with the time filter. Equations (7) and (9) give that radial norm bound. Its \(S^w\) and \(T^w\) norms are bounded as well by the fixed-channel radial weights and uniformly bounded coefficients. The normal position and momentum from the affine unitary have finite fixed channel action. The same Cauchy–Schwarz argument for \(xU\) as in (9) therefore applies to the reconstructed vector, uniformly in \(M\) at fixed \(a,n\). Thus (8) reduces the imaginary shifted form to its scalar damping \(-i\delta\kappa/(4\ell^2)\), \(\kappa=d/g\), with error tending to zero at fixed \(a,n,M\). The real shifted difference has form error \(O(\delta)\), since each of the reconstructed vectors has \(W_t\) size at most \(C\delta^{-1/2}\) in \(L^2_t\). Moving one time filter past \(\kappa\) in the scalar damping costs \(C/M\) by the same kernel bound and \(\delta\|\ell^{-1} f_{\delta,n}\|^2\le C\). Uniform positivity of \(\kappa\) then gives
\[
 \limsup_{M\to\infty}\limsup_{\delta\downarrow0}
           \delta\|\ell^{-1}Q_M f_{\delta,n}\|^2\le C_n\sqrt a .
\]
For \(0<A<B<\infty\) apply this on \(A\delta\le \ell\le B\delta\), where \(\chi_a=1\) once \(\delta\) is sufficiently small. Sending \(a\downarrow0\) proves time-frequency tightness of the scaled radial amplitudes \(b_{\delta,n}(\tau,\delta\rho)\) on \(A\le\rho\le B\).

By (7), the normalized dissipation vector \(v\) in \(r=\delta x^2\) half-density has a uniformly bounded ordinary radial derivative on compact shells, since \(T^w\) is exactly \(-i(2r\partial_r+1)\). Projecting onto a finite mode and removing the fixed mode logarithmic phase costs only a bounded logarithmic radial multiplier derivative on that shell. By (9), the corresponding amplitude of \(v\), expressed in \(\rho=1/(2r)\), is the scaled \(b_{\delta,n}(\tau,\delta\rho)\) times \(w_o/(2\rho)\) plus a term tending to zero in local \(L^2\), up to the fixed conversion of phase conventions. The reference convention has (
u=-lambda_n/g), so its multiplier is (|x|^{-i
u}=exp[-ilambda_nlog(2ell)/(2g)]). The ratio to the multiplier used here is (exp[-ilambda_nlog 2/(2g)]), independent of (delta). Both spatial and temporal Fourier tails are thus tight in these scaled channel amplitudes. On compactly supported time-radial rectangles Fourier truncation and the compact restriction operator give strong \(L^2\) relative compactness. A cutoff on a larger shell preserves the estimates before restriction to that rectangle. This proves strong compactness in every fixed outgoing channel, with its two spatial ends.

The prior linear reference identities give the unique weak radial limit in the present outgoing frame. Their cutoff proof applies because the real chart is smooth and canonical, preserves the outgoing pole, and its raising terms are a special case of those used for the moving references and the linear tests. Use the outgoing trace normalization of that result, recording its exponential profile in \(r=\delta x^2\). The strong compactness just proved implies strong convergence to the same profile on each shell. The previous global radial law excludes mass at zero and infinity, summed over the ends, and the transverse tightness excludes mass above every increasing finite channel window. Their combination upgrades strong convergence on fixed shells and finite channels to strong local time-integrated convergence over the complete radial and mode space. All limits now identify the positive norm measure with the squared trace amplitudes:
\[
             d\mu(t)=\sum_{n,\sigma}
                \frac{|B_{o,n,\sigma}(t)|^2}{g(t)}\,dt .
\]
Here \(B_{o,n,\sigma}\) is the linear test trace in the stated gauge. The coefficient follows by integrating the exponential weak profile with the damping weight \(2d/w_o^2\). The proof starts from dense fixed inputs \(\psi\in D(W)\). For all fixed Hilbert inputs the uniform normalized \(L^2\) difference bound from the shifted contraction and its dissipation identity passes strong convergence by density. If the source precedes the strict interval, choose an intermediate strict point before the compact target support with strong convergence of the shifted solution there, available from the fixed-source almost-every-target theorem. Shifted composition and the same difference estimate reduce to a fixed input in the strict interval. Time reversal gives the corresponding incoming saturation for the reverse equation. The result here is local in strictly postcritical time after the source. All-target continuity requires an additional pointwise tail argument.


## Replay

The companion script reconstructs the actual generator at \(X-X_c=10^{-7}\) from the three-standing transverse tightness symbol producer, including its original real metaplectic connection. It checks symplecticity, preservation of the normalized outgoing axis, and the exact coefficient cancellation in the new shear. The old \(x^2\eta U\) coefficient has norm approximately \(3.36453\times10^{-5}\), and the transformed coefficient falls below \(10^{-57}\) at 85-digit working precision. The additional connection of the shear is quadratic. It does not enter the cubic Moyal contraction or change \(B\), the affine center, or the leading bracket of the correction.

The finite Weyl product checks every third contraction against the square of the affine quadratic approximation to \(J\). The exceptional \(xU\) coefficient has norm approximately \(2.62195\times10^{-7}\), while the \(x\eta\) coefficient is approximately \(-5.58464\times10^{-19}\). The computed \(x^{-1}\) correction cancels the unwanted coefficients to the \(10^{-57}\) tolerance. The replay also checks the weighted radial powers of all nine possible offdiagonal derivative types with rational arithmetic. These are finite coefficient and algebra checks. The shift-uniform operator bounds and limiting trace identities use the continuum estimates above.

The script uses mpmath and the pinned earlier symbol producer. Outside the sibling laboratory layout, supply its paths with --flow, --tightness, --two, --three, --endpoint and --critical-seeds.
