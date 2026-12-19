# Separate outer-center projections for four standing radiation modes

The two outer wells of the actual four-standing radiation model each determine an orthogonal projection on the initial Hilbert space. These projections add to the known outer-center projection and give the separate limiting masses of the logarithmic-time averaged coherent-state measures for every fixed input. For every input in the outer-center range, the individual masses also converge at fixed times. This applies to superpositions of the two physical parity sectors.

## Setting and an integrable inverse bound

Let \(c\) be the first critical reading of the positive analytic drift clock, \(h=c-t\), and \(\sigma=-\log h\). Let \(U_t=U(t,t_0)\) be the actual unitary strictly precritical evolution from a fixed source. Use the physical oscillator \(W=1+\sum_{j=1}^4N_j\) and the symbols from the normal integral and outer projection theorems:
\[
 B_h=C_0-h^3 A(t)+h^2 m^w,\qquad R_h=h^3\operatorname{AW}(p_c),
 \qquad q(Z)=C_0+\partial_t A_4(c,Z)-A_3(c,Z).
\]
Here \(p_c=-A_4(c)\) is the nonnegative homogeneous critical quartic, \(Z=hz\), \(A_k\) denotes the degree-\(k\) physical Weyl row, and \(m\) is the real physical dilation observable. Increase \(C_0\) as in the outer projection proof. Then \(B_h\ge1+c_1(R_h+h^4W^2)\) with common form domain \(D(W)\). The two wells are centered at \(z_1,z_2\) in \(Z\) coordinates. The restriction of \(q\) to the two full critical lines has minimum \(E_*=C_0-F(K)>0\), exactly at those two centers. The known limit is
\[
 J=\operatorname{s\!-\!lim}_{t\uparrow c}U_t^*B_h^{-1}U_t
     = a(1-P_{\rm out})+bP_{\rm out},\qquad
           a=1/C_0,\quad b=1/E_* >a .
\]
In this notation \(\operatorname{AW}\) uses the fixed physical coherent-state transform. The normal-integral and outer-weight proof versions used here have SHA-256 db0b1415c826be6752863d606d7e6353e3f67d5baea0f77104c328c0d80877fd and 0f8ed9d8d0f261dc1df210359e9a50121063776514fb9a6bf6378df6172be46f, respectively. [Critical quartic and its two exact rays](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md)

For use in resolvent differentiation, the full symbol proof of the normal integral gives both
\[
 \dot{\mathfrak B}_h \le U_t^*(-c_2R_h+C_2hB_h)U_t,\qquad
 |\dot{\mathfrak B}_h[v]|\le C_3(R_h+hB_h)[U_t v],\qquad
 \mathfrak B_h=U_t^*B_hU_t .                                      \tag{1}
\]
Dots are derivatives in \(\sigma\) on the fixed initial form domain. The first is its established derivative bound after absorbing \(h^5W^2+h^3W+h\) by \(ChB_h\). For the second use the same estimates in absolute value after the exact pure \(h x^4\) and \(x^3\) row cancellations. The fixed critical bracket is bounded on both sides by \(C p_c+C\): \(x\eta\) acting at fixed normal coordinates gives a quartic with at least two normal factors, and the angular cutoff derivative is bounded in the same way. On the small ray cones every remaining error is controlled by Young's inequality by \(C h^3 p_c+C(h^5\langle z\rangle^4+h^3\langle z\rangle^2+h)\). Outside them the critical angular gap absorbs all polynomial terms of degree at most four into this same bound. The Weyl-to-anti-Wick error is absorbed by \(ChB_h\), exactly as in the normal integral. Polarizing the absolute quadratic form bound gives a bilinear estimate with the product of the two square roots of the right-hand positive form.

Here and below differentiation can be taken on any fixed compact strict reading interval. The graph flow preserves \(D(W^2)\) in both directions. It is locally bounded and strongly continuous on \(D(W)\), by Hilbert-scale interpolation and approximation by the graph core. The pullback forms have common domain \(D(W)\). Their derivatives on \(D(W^2)\) are the graph product-rule derivatives, and extend to continuous bounded sesquilinear forms on \(D(W)\) on each such interval. Indeed their physical expressions are Weyl forms of order at most four with continuous coefficients and symbol seminorms, composed with the strongly continuous form-domain flow. Integrating the core identity and using density therefore gives the scalar derivative identity on all form vectors. The paces and sizes of these local estimates may depend on the compact strict interval. The numerical constants in (1) are uniform as \(h\downarrow0\).

For \(f\) in the Hilbert space put
\[
 u_f=B_h^{-1}U_t f,\qquad \rho_h(f)=R_h[u_f].
\]
The same integrating factor that gives the monotone inverse implies
\[
              \int_{\sigma_0}^\infty \rho_h(f)\,d\sigma
                                      \le C\|f\|^2 .             \tag{2}
\]
In fact the form derivative of \(e^{C_2h}\mathfrak B_h\) is bounded above by \(-c_2 e^{C_2h}U_t^*R_hU_t\). Inverse differentiation gives
\(\frac{d}{d\sigma}\langle f,e^{-C_2h}\mathfrak B_h^{-1}f\rangle
\ge c_2 e^{-C_2h}\rho_h(f)\). The inverse derivative can be justified by the difference identity for the two inverse forms. On a compact interval their lower coercivity in \(D(W)\) is uniform. Their form increments are \(O(|\Delta\sigma|)\) in the norm from \(D(W)\) to its dual by the integrated form derivative bound. Thus the inverses are locally Lipschitz in the norm from the dual to \(D(W)\). In the difference identity the inverse vectors converge in form norm, and the scalar derivative form on these fixed vectors is continuous. This yields the stated derivative and (2), using \(B_h^{-1}\le1\). It applies to arbitrary Hilbert \(f\) without a graph-data assumption.

## Resolvent transport of the integrated form

Write \(p_c=\sum_\ell p_\ell^2\) for the exact sum of squares of real homogeneous quadratics from the critical Gram. Set \(Q_\ell=h^{3/2}p_\ell^w\). For each fixed \(h>0\) the following form and commutator estimates hold:
\[
 \left|R_h[v]-\sum_\ell\|Q_\ell v\|^2\right|\le Ch^3\langle v,Wv\rangle,
 \qquad
 \|B_h^{-1/2}[Q_\ell,B_h]B_h^{-1/2}\|\le C\sqrt h .              \tag{3}
\]
The first estimate uses the finite quadratic Weyl square and coherent-state Gaussian comparison. For the second, a quadratic Weyl commutator has only its Poisson term. For \(-h^3 A(t)\) it has order four with coefficient \(h^{9/2}\), hence form bound \(Ch^{9/2}W^2\). For \(h^2m^w\) it has order two with coefficient \(h^{7/2}\), hence form bound \(Ch^{7/2}W\). The bound follows from \(B_h\ge 1+c h^4W^2\) and \(h^2W\le(1+h^4W^2)/2\). The bounded conjugated commutators are defined by their forms.

For \(S_z=(z-B_h)^{-1}\), with \(z\) in a fixed compact real-energy neighborhood with \(0<|\operatorname{Im}z|\le1\), the spectral theorem gives \(\|S_z\|+\|B_h^{1/2}S_z\|\le C|\operatorname{Im}z|^{-1}\). Resolvent insertion in the commutator gives
\[
                     \|[Q_\ell,S_z]\|
                                      \le C\sqrt h\,|\operatorname{Im}z|^{-2}.
\]
The identities hold first on graph vectors and extend by the displayed form bounds. At fixed \(h\) the elliptic order-four \(B_h\) has operator domain \(D(W^2)\). To verify this, its principal part is the strictly elliptic \(-h^3 A_4(t)\); the remaining \(m^w\) has order two. The global elliptic Weyl parametrix gives the maximal graph in \(D(W^2)\), or one can take the common domain of the polynomial part and apply the order-two relative bound. This also justifies the commutator by pairing the two resolvent vectors in the form identity.

Since \(S_z U_t f=(zS_z-1)u_f\), (3) gives
\[
 R_h[S_z U_t f]\le C|\operatorname{Im}z|^{-4}
                  (\rho_h(f)+h\|f\|^2),\qquad
 B_h[S_z U_t f]\le C|\operatorname{Im}z|^{-2}\|f\|^2 .             \tag{4}
\]
For the first, commute \(Q_\ell\) through \(zS_z-1\). The graph error in the square-sum identity is at most \(Ch B_h\), using \(h^3W\le Ch B_h\) as a form. This bounds it both on \(u_f\) and on \(S_zU_t f\). For the second use the spectral bound directly. The same estimates, with a constant depending on the smooth function, hold if \(S_z U_t f\) is replaced by \(k(B_h)U_t f\) for any smooth compact energy function \(k\). Use \(k(B_h)U_t f=(E k(E))(B_h) u_f\) and integrate the resolvent commutator against an almost-analytic extension of \(E k(E)\). The fixed compact spectral support gives the required bound for \(B_h[k(B_h) U_t f]\).

Let \(\chi_h=\chi(hz)^w\) for any real smooth compact phase-space function \(\chi\). It satisfies
\[
 \|[Q_\ell,\chi_h]\|\le C_\chi h^{3/2},\qquad
                 \|W\chi_h\|\le C_\chi h^{-2}.
\]
Indeed under \(Z=hz\) the Weyl parameter is \(h^2\), \(Q_\ell\) has symbol \(h^{-1/2}p_\ell(Z)\), and the commutator with the quadratic is exact. The second bound is the finite polynomial Weyl product. It follows that \(R_h[\chi_h k(B_h)U_t f]\le C(\rho_h(f)+h\|f\|^2)\), by (3), and the \(B_h\) form on this vector is bounded by \(C\|f\|^2\), from its decomposition into \(R_h\), fixed-scale bounded symbols on the support of \(\chi_h\), and the same graph estimate. Alternatively this latter bound follows from the expression for \(B_h\) by finite polynomial multiplication with \(\chi_h\), and the relative \(m\) form bound. Commuting \(Q_\ell\) next through \(S_z\) gives the analogue of (4) for \(S_z\chi_h k(B_h)U_t f\). Only the Hilbert norm of the input is needed for its \(B_h\) bound. The exponent four in (4) suffices throughout.

## Separation in a fixed energy band

Choose real compact smooth functions \(0\le\chi_j\le1\) in \(Z\), equal to one near center \(z_j\), with disjoint supports away from \(0\) and away from the other center. Their transition sets are disjoint from the two centers. Choose a compact guard \(G\) containing neighborhoods of both transition sets and disjoint from \(0,z_1,z_2\). By reducing the neighborhoods if needed, \(q\ge E_*+3d\) on \(G\cap\{p_c=0\}\), for some \(d>0\). The same holds with \(2d\) on an open neighborhood of that intersection. Use a real smooth energy function \(k\) supported in a small compact interval \(I\subset (0,E_*+d)\) about \(E_*\), with \(k=1\) near \(E_*\), \(0\le k\le1\), and \(C_0\notin I\). Write \(F_h=k(B_h)\) and \(\chi_{j,h}=\chi_j(hz)^w\).

A symbol supported in the interior of \(G\) detects each eigenstate of \(B_h\) of energy \(\lambda\in I\) to arbitrary powers of \(h\), in operator norm on that spectral subspace. The same holds for families with support in a fixed interior compact and with each fixed number of derivatives bounded by a fixed power of \(h^{-1}\), provided its derivatives grow no faster than \(h^{-|\alpha|/2}\) times a fixed amplitude power. We give the details for the compact smooth derivative families used below.

In \(Z\) coordinates and at Weyl parameter \(h^2\), the full Weyl symbol \(\beta_h\) of \(B_h\) has the form
\[
 \beta_h(Z)=h^{-1}p_c(Z)+q(Z)+h^2 m(Z/h)+e_h(Z),
\]
where the polynomial \(e_h=O(h\langle Z\rangle^4)\) has the corresponding fixed derivative bounds. Since \(G\) is separated from zero, the smooth order-two symbol \(h^2m(Z/h)\) and every fixed derivative are uniformly bounded near \(G\). Its magnitude is at most \(C\sqrt{p_c(Z)}\). On a slightly larger compact guard with the same critical-line gap, Young's inequality and the positive \(p_c\) away from the two lines give
\[
 \beta_h-\lambda\ge c(1+p_c/h),\qquad
 |\partial^\alpha(\beta_h-\lambda)|\le C_\alpha
                         h^{-|\alpha|/2}(1+p_c/h).                 \tag{5}
\]
The first estimate follows near the zero set from the gap in \(q\), absorbing the \(m\) term into \(p_c/(2h)+Ch\). Away from that neighborhood \(p_c\) has a positive compact minimum, so the first term dominates bounded terms for small \(h\). For first derivatives use \(|\nabla p_c|\le C_G\sqrt{p_c}\) on the guard, which follows, for example, from the quadratic sum of squares. Higher derivatives of \(p_c\) are bounded there. These facts give the second estimate for all \(\alpha\), including zero. In particular the derivative of order \(\alpha\) of \((\beta_h-\lambda)^{-1}\) is bounded by \(C_\alpha h^{-|\alpha|/2}(1+p_c/h)^{-1}\).

For a detection symbol \(a_h\) with compact support inside the guard, divide it pointwise by \(\beta_h-\lambda\). Correct the reciprocal by successively subtracting each nonzero term in the Weyl product of the proposed right factor with \(\beta_h-\lambda\), divided by \(\beta_h-\lambda\). More explicitly to factor \(a_h^w=J_h^w(B_h-\lambda)\), take \(j_0=a_h/(\beta_h-\lambda)\), use the expansion in the ordered product \(j_0\#(\beta_h-\lambda)\), then choose \(j_n\) to cancel its order \(n\) terms from \(j_0,\ldots,j_{n-1}\). Every term with \(n\) symplectic contractions carries \((h^2)^n\) and loses at most \(h^{-n}\) from the derivatives in (5). Consequently \(j_n\) obeys the bounds \(C_\alpha h^{n-|\alpha|/2}(1+p_c/h)^{-1}\), times the stipulated fixed amplitude power of \(a_h\). Every retained symbol is supported inside the chosen compact guard. Replace \(\beta_h\) temporarily by a compactly supported extension that agrees there on a larger neighborhood and is separated from zero in phase radius. On that compact support its derivatives and amplitude are bounded by \(C_\alpha h^{-1-|\alpha|/2}\). Ordinary Weyl product estimation after the dilation of \(Z\) by \(h^{1/2}\) thus bounds the truncated remainder to any desired order by taking enough terms in the effective parameter \(h\). The loss of the fixed amplitude factor \(h^{-1}\) does not affect arbitrary-order control.

The replacement of the full symbol by that compact extension in the product has arbitrary-power norm error. For its polynomial part the Weyl multiplication is finite, so all retained terms agree on the guard, and the compact product remainder has the preceding estimates. For \(h^2m(Z/h)\), use the explicit separated-support Weyl integral on the part outside the larger guard. Its derivatives of order \(k\) are bounded globally by \(C_k h^{-|k|}\langle Z\rangle^2\), while near the fixed positive phase radii the better derivative estimates above hold. Separation of the supports of the compact reciprocal and the omitted factor gives a lower bound on one of the two phase gradients in the Weyl product integral. Integration by parts in that variable gains \(h^2\) per derivative and incurs at most \(h^{-1}\). Extra integrations give arbitrary decay in \(Z\) outside the compact set, absorbing the polynomial order of the omitted factor. For example, in the product phase \(2\omega(Y,Z')/h^2\) of the two phase-space offsets, the separation gives \(\max(|Y|,|Z'|)\ge d_G/2\). Apply integration by parts with the derivative in the other offset, first with a smooth partition according to this inequality. Powers of the resulting inverse phase gradient are integrable after increasing the number of terms, including in the unbounded offset associated to the order-two symbol. The dependence of the compact reciprocal on its derivatives costs only \(h^{-1/2}\) per derivative. The fixed dimension and the integral normalization consume fixed powers, so for every desired \(N\) the result and the fixed additional derivatives used for operator norm are \(O(h^N)\). This justifies the use of the full \(B_h\), including its order-two angular observable, with the actual operator domain.

This proves \(a_h^w=J_h^w(B_h-\lambda)+O(h^N)\) uniformly in \(\lambda\in I\) with arbitrary \(N\). Apply it to an eigenvector at \(\lambda\). Compact resolvent at each \(h\) follows from the form bound (3) of the outer projection theorem. The number of eigenvalues of \(B_h\) in \(I\), counting multiplicities, is \(O(h^{-8})\) by \(B_h\ge c h^4W^2\) and the count of four oscillator occupations at total occupation \(O(h^{-2})\). Summing the squared single-eigenstate bounds incurs at most the square root of this number. It is absorbed by increasing the expansion order. In particular, for every \(N\),
\[
 \|(\chi_j^2-\chi_j)(hz)^w F_h\|
 +\|[B_h,\chi_{j,h}]F_h\|
 +\|(\partial_\sigma\chi_{j,h}+ih[A(t),\chi_{j,h}])F_h\|
                                                        \le C_N h^N . \tag{6}
\]
For the two commutators, the polynomial terms have their finite Weyl expansions, supported at derivatives of \(\chi_j\), with coefficients bounded by fixed powers of \(h^{-1}\) in the scaled coordinates. The explicit derivative of \(\chi_{j,h}\) has symbol \(-Z\cdot\nabla\chi_j\) and the same support. In the \(m\) commutator the local Weyl expansion has all retained terms supported on the transition and the higher remainders are arbitrary-order. To check localization of this commutator, choose a compact guard enclosing the support of \(\chi_j\), including its constant-one region, separated from the origin. Use the same separated-support integral estimate for the far part of \(m\). The bounded derivatives of \(m_h\) on that fixed guard give arbitrary-order local remainders. All transition symbols in (6) have compact support in the original separation guard \(G\), including the factor \(\chi_j^2-\chi_j\). This proves the required separation estimates.

It will also be useful that
\[
                         [F_h,\chi_{j,h}]F_h=O(h^N)
                                  \quad\text{for every }N .        \tag{7}
\]
For a resolvent of \(B_h\), insert its commutator with \(\chi_{j,h}\) between two resolvents. The right resolvent commutes with \(F_h\). On its spectral subspace (6) bounds \([B_h,\chi_{j,h}]\) by arbitrary order. Integrate the resulting bound \(C_N h^N|\operatorname{Im}z|^{-2}\) against an almost-analytic extension of \(k\), with sufficiently many vanishing powers of \(\operatorname{Im}z\). This is the smooth functional calculus formula \(k(B)=\pi^{-1}\int\bar\partial\widetilde k(z)(z-B)^{-1}\,d\operatorname{Re}z\,d\operatorname{Im}z\) with the corresponding orientation convention. Absolute estimates are independent of its overall sign convention.

## Strong limits at the separate centers

On the fixed initial Hilbert space define
\[
                M_j(h)=U_t^*F_h\chi_{j,h}F_h U_t .
\]
For \(f,g\) in that space, differentiate its scalar pairing at fixed strict \(h>0\). The Heisenberg derivative of the middle factor is \(U_t^*(\partial_\sigma\chi_{j,h}+ih[A(t),\chi_{j,h}])U_t\), which is bounded after both energy filters by (6). The other terms differentiate one pulled energy filter. Use the smooth functional calculus formula for the pulled forms \(\mathfrak B_h\), with derivative of each resolvent equal to the insertion of \(\dot{\mathfrak B}_h\) between two resolvents. Here each local strict-time differentiation is valid by the same form difference identity used for (2). The resolvents with \(|\operatorname{Im}z|>0\) have locally bounded norm between the Hilbert spaces needed for the two form slots. The almost-analytic integral, with its fixed compact real support, permits differentiation by taking sufficiently many vanishing powers at the real line.

For the derivative of the left filter, the two form slots after return to the physical representation have the form \(S_{\bar z}U_t g\) and \(S_z\chi_{j,h}F_hU_t f\), up to replacing \(z\) by its conjugate. Use (1) and (4), including (4) for the localized filtered vector. The derivative of the right filter satisfies the exchanged bound. The middle-factor derivative has the bound (6). After integration in the spectral variable this proves
\[
 \left|\frac{d}{d\sigma}\langle g,M_j(h)f\rangle\right|
 \le C
       \sqrt{\rho_h(f)+h\|f\|^2}\,
       \sqrt{\rho_h(g)+h\|g\|^2}
                      +C_N h^N\|f\|\|g\| .                       \tag{8}
\]
The choices of \(k,\chi_j\) are fixed. No energy regularity is required of \(f,g\), since the resolvents and bounded filters supply both form slots. In particular the derivative of an energy filter is controlled with a norm estimate after integration in time even though its derivative need not have a pointwise bound integrable in operator norm.

By (2), the integral up to infinity of the square of the first factor in (8) is finite for fixed \(f\). Its tail tends to zero. The integral of the square of the second factor is bounded uniformly for \(\|g\|\le1\). The Cauchy–Schwarz inequality in time shows that \(M_j(h)f\) is strongly Cauchy, uniformly over comparison times past a common \(S\). Thus \(P_j=\operatorname{s\!-\!lim}_{h\downarrow0}M_j(h)\) is bounded and self-adjoint.

The pulled filters \(U_t^*F_h U_t\) converge strongly to \(P_{\rm out}\). Indeed they are the same continuous function of \(U_t^*B_h^{-1}U_t\), extending \(x\mapsto k(x^{-1})\) by zero at \(x=0\). Its values are zero at \(a\) and one at \(b\), and the bounded continuous functional calculus preserves strong convergence here by uniform polynomial approximation. In particular \(P_j=P_{\rm out}P_jP_{\rm out}\). To prove projection idempotence, use (7) and the strong convergence of the pulled filters to replace, in all products with bounded strongly convergent factors, \(F_h^2\) by \(F_h\) and commute an \(F_h\) through \(\chi_{j,h}\) on the range of another \(F_h\). For a direct bookkeeping identity, with \(F=F_h,\ \chi=\chi_{j,h}\),
\[
 (F\chi F)^2-F\chi^2 F^3
     =F\chi [F^2,\chi]F .
\]
By (7) the right side is \(O(h^N)\). Also \(\chi^2-(\chi_j^2)(hz)^w=O(h^2)\) by Weyl composition, and (6) gives \(\|(\chi_j^2-\chi_j)(hz)^w F^3\|=O(h^N)\). Thus the product tends strongly after pullback to \(P_j\), since \(F^3-F\) tends strongly to zero after pullback and \(F\chi\) is uniformly bounded. This proves \(P_j^2=P_j\). The same computation with \(\chi_{1,h},\chi_{2,h}\), whose symbol supports are disjoint, gives \(P_1P_2=0\).

For \(f\in\operatorname{ran}P_{\rm out}\), \(\|F_h U_t f-U_t f\|\to0\). The pointwise concentration theorem for that range says that the coherent measure of \(U_t f\) concentrates on \(\{z_1,z_2\}\). Since \(\chi_1+\chi_2=1\) near these points and the Weyl-to-anti-Wick comparison for each smooth scaled symbol is \(O(h^2)\), this gives \(\langle f,(P_1+P_2)f\rangle=\|f\|^2\) there. On its orthogonal complement the pulled filters converge strongly to zero. It follows that
\[
                                P_1+P_2=P_{\rm out}.
\]

For such a vector \(f\in\operatorname{ran}P_{\rm out}\), the pointwise expectation of \(\chi_{j,h}\) on \(U_t f\) tends to \(\langle f,P_j f\rangle\). With the pointwise concentration this proves weak convergence of its outer-scale measures to the two point masses with weights \(\|P_j f\|^2\). For general \(f\), split it by \(P_{\rm out}\). Its orthogonal component concentrates at the origin in logarithmic-time average by the earlier two-value projection theorem. On each fixed smooth center readout its cross term with the outer component tends to zero in the same average, by Cauchy–Schwarz for the coherent-state isometry restricted to the support of the readout. Tightness and the three-point support theorem then give unique averaged weak convergence,
\[
 \int_S^{S+1}\widetilde\mu_\sigma\,d\sigma
      \ \rightharpoonup\
       \|(1-P_{\rm out})f\|^2\delta_0+
                  \|P_1 f\|^2\delta_{z_1}+\|P_2 f\|^2\delta_{z_2}.
\]
The measure readout also shows independence of the cutoff shapes, since each pair can be narrowed around the same centers and all the omitted mass vanishes there. Each constructed Cook family lies in its corresponding projection, by its known packet localization and the pointwise conclusion. The unitarily implemented spatial half-period translation interchanges the two limiting projections. This fixes the two outer masses for every physical input, including states with no imposed parity. The completeness of the known moving oscillator channels remains open.

## Replay

The standard-library diagnostic verifies the fixed hashes of the two input manuscripts. Its rational fixtures check the lower barrier bound, the mixed derivative powers in the \(h^2\)-Weyl product, the inverse form identity, and the algebraic projection products. The operator limits and phase-space concentration follow from the written proof.

```sh
python ch39-radiation-four-standing-center-projections.py \
  --normal ../radiation-four-standing-normal-integral/README.md \
  --outer ../radiation-four-standing-outer-weight/README.md
```
