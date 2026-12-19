# Bounded normal scales at the four-standing radiation wells

Every fixed state in the outer sector of the actual four-standing Hamiltonian has tight physical normal coordinates at its two precritical wells. The energy defect is tight at scale \(h\), where \(h=c-t\) is the remaining time to the first critical reading. In either well chart the position \(x-K/h\) is tight after multiplication by \(\sqrt h\). The physical momentum and all six transverse quadratures are tight without rescaling.

Use the positive analytic drift clock and \(\sigma=-\log h\). Let \(U_t=U(t,t_0)\) be the strictly precritical unitary evolution from a fixed source, and \(W=1+\sum_{j=1}^4N_j\) the physical oscillator weight. Put \(Z=hz\) in the original oscillator coordinates. Weyl quantization in \(Z\) has parameter \(h^2\). Anti-Wick quantization \(\operatorname{AW}\) uses the fixed physical coherent states.

Use the modified energy \(\widetilde B_h=C_0-h^3A(t)+\widetilde m_h^w\) from the polynomial well-tightness proof. Near either center its added real symbol is \(Kh\eta\) in the local canonical coordinates \((x,\eta,U)\). Away from the two modifications it is \(h^2m\), with \(m\) the physical dilation symbol from the integrated normal estimate. Let \(p_c=-A_4(c)\), \(R_h=h^3\operatorname{AW}(p_c)\), and \(q(Z)=C_0+\partial_tA_4(c,Z)-A_3(c,Z)\). Here \(A_j\) denotes the homogeneous degree-\(j\) physical Weyl row. If the axial polynomial is \(F(v)=-\kappa v^4+Cv^3\) in \(v=hx\), the well center is at \(K=3C/(4\kappa)\) and \(E_*=C_0-F(K)\). The two \(E_*\) values coincide by the physical half-period translation. Let \(D_h=\widetilde B_h-E_*\) and \(\mathcal W\) be the two well centers in \(Z\). The established estimates are
\[
 \begin{split}
 &\widetilde B_h\asymp \operatorname{AW}(b_0(hz)),\qquad
       b_0(Z)=1+p_c(Z)/h+|Z|^4,\qquad \widetilde B_h\ge c_0 h^4W^2,\\
 &D_h\ge -C_1h+c_1 R_h+c_1\operatorname{AW}\big(\min(1,\operatorname{dist}(hz,\mathcal W)^2)\big),\\
 &\operatorname{s\!-\!lim}_{h\downarrow0}U_t^*\widetilde B_h^{-1}U_t
      =C_0^{-1}(1-P_{\rm out})+E_*^{-1}P_{\rm out}.
 \end{split}                                                       \tag{1}
\]
We also use the previously established spectral tightness of \(h^{-1/2}D_h\) for fixed states in \(\operatorname{ran}P_{\rm out}\). The source manuscript is pinned to SHA-256 cde196928f5d751ba1a4f3e81f52edc4c37a53304e013daa168f6290e61f9208. [Polynomial well-tightness proof](https://github.com/the-omega-institute/trureturing-experiments/blob/990539488747a3aaa886c54ed37001843ade5ef5/experiments/quantum-geometry/radiation-four-standing-well-tightness/README.md) · [Certified four-standing critical quartic and Hessians](https://github.com/the-omega-institute/trureturing-experiments/blob/ba984e518a7933e2f796dbdcb5178b16e52adfd8/experiments/quantum-geometry/radiation-four-standing-threshold/README.md)

## Cancellation of the first-order coupled row

Work first near a well in its fixed canonical chart. Use \(v=hx\), the physical normal coordinates \(\zeta=(\eta,U)\), and \(n=h\zeta\). Define the exact local symbol \(e_h(v,\zeta)=h^3A(c-h,v/h,\zeta)\). The fixed critical shear removes the \(x^2\eta U\) row and leaves a definite normal Hessian. The coefficient Taylor expansion gives
\[
 e_h=F(v)+hG(v,\zeta)+h^2J(v,\zeta)+h^3L_h(v,\zeta).
\]
In \(G,J,L_h\) the normal degrees are at most \(2,3,4\), respectively. Their polynomial coefficients and all fixed \(v\) derivatives, as well as the first \(h\) derivative of \(L_h\), are uniformly bounded on compact \(v\) intervals. For detail the \(x^j\) row gives \(h^{3-j}\) times its smooth physical coefficients at \(c-h\). The \(x^4\) row has zero critical coefficient and the \(x^3\)-linear normal row vanishes at criticality by stationarity. Taylor expansion of these rows through order \(h^2\) in \(e_h\) gives the stated remainder. Free and Wick-to-Weyl terms have lower total degree and are included.

The exact principal derivative of \(D_h\) in the logarithmic clock, plus \(D_h\) itself, has the following local symbol:
\[
 \mathcal G_h=(v-K)\partial_v e_h+(h\partial_h-1)e_h+F(K).
                                                               \tag{2}
\]
Here the displayed \(h\) derivative holds \(v,\zeta\) fixed. Indeed the local symbol of \(D_h\) is \(-e_h+Kh\eta+F(K)\). The time derivative of \(-e_h\) holding physical coordinates fixed is \(h\partial_h e_h+v\partial_v e_h\). Its Hamilton bracket with \(A\) vanishes at each time. The explicit derivative of \(Kh\eta\) is \(-Kh\eta\) and its Hamilton contribution in the logarithmic clock is \(-K h^2\partial_x A=-K\partial_v e_h\). Adding \(D_h\) gives (2). In particular the entire \(hG\) row enters (2) only through \((v-K)hG_v\). This includes its transverse quadratic, mixed coefficients, and affine longitudinal and transverse terms.

Fix \(\alpha=1/16\), set \(r_h=h^\alpha\), and work on the balls \(|v-K|+|n|\le C r_h\) about both well centers. The constants in this section may depend on the fixed chart and the ball multiplier \(C\). The scalar part of (2) from \(F\) is \((v-K)F'(v)+F(K)-F(v)\), bounded above by \(-c(v-K)^2\) there, since \(F'(K)=0\) and \(F''(K)<0\). The terms from \(hG\) obey \(C r_h(h+|n|+|n|^2/h)\). The term \(|n|\) can be bounded by \(C(h+|n|^2/h)\). For \(h^2J\) use the bounds \(h^2,h|n|,|n|^2,|n|^3/h\). The bounds from \(h^3L_h+h^4\partial_hL_h\) are \(O(h^3+h^2|n|+h|n|^2+|n|^3+|n|^4/h)\). They also bound the terms with \(v\) derivatives in (2) on this compact set. The definite Hessian implies \(|n|^2\asymp p_c(Z)\) there. Thus
\[
 \mathcal G_h\le -c(v-K)^2+C r_h(p_c(Z)/h+h),\qquad
                        |\partial_Z^2\mathcal G_h|\le C(1+r_h/h).
                                                               \tag{3}
\]
For the Hessian estimate on the \(hG\) row, the two normal derivatives of \((v-K)hG_v\) retain \(v-K\) and cost \(O(r_h/h)\). One longitudinal and one normal derivative cost \(O(1+|n|/h)\). The two longitudinal derivatives cost \(O(h+|n|+|n|^2/h)\). Two normal derivatives of \(h^2J\) and \(h^3L_h+h^4\partial_hL_h\) cost at most \(C(1+|n|/h+|n|^2/h)\). Their other second derivatives cost no more on the same balls. These bounds also cover all terms multiplied by \(v-K\).

## Quantized upper form at shrinking radii

Choose smooth real cutoffs \(\theta_o,\theta_i\) as fixed shapes rescaled by \(r_h\) about each center. Take \(0\le\theta_o,\theta_i\le1\) and each equal to one on smaller balls. The support of \(\theta_i\) is separated by a fixed multiple of \(r_h\) from the complement of the plateau of \(\theta_o\). The supports of \(\theta_o\) lie inside the local regions of (3), and both cutoffs have derivatives of order \(k\) bounded by \(C_k r_h^{-k}\). Put
\[
 A_{{\rm out},h}=\operatorname{AW}\big((1-\theta_o(hz))^2 b_0(hz)\big).
\]
The physical dilation estimate in absolute value from the polynomial well analysis bounds the global symbol of the log derivative plus \(D_h\) by \(C b_0(Z)\). The same estimate for the compact modifications follows by their support inside cones where \(m=x\eta\) at these radii. The modification in \(Z\) is then a smooth coefficient times the normal letter \(p=h\eta\), and its bracket with \(p_c\) is \(O(|n|^2)\) because \(\partial_vp_c=O(|n|^2)\), \(\partial_np_c=O(|n|)\). This applies on the fixed transitions of the modification as well. The shrinking cutoffs occur only in the right-hand positive form.

We record the sharper Gaussian comparison needed at scale \(h\). For the derivative symbol use the inverse heat expansion through its first correction, subtracting \(\Delta_z\mathcal G_h/4\) before anti-Wick quantization. The bounded error in physical Weyl norm is \(O(h^2)\). To see this globally, before the local decomposition of (2) split the symbol into its polynomial and fixed dilation pieces and the compact-in-\(Z\) modification. The polynomial row of degree at most four has coefficient \(O(h^3)\), apart from the fixed scalar. The commutator with the unmodified \(h^2m^w\) produces \(h^3\) times an order-four symbol, and its explicit derivative and the \(D_h\) contribution are \(h^2\) times symbols of order two. In physical coordinates four and higher fixed derivatives of their symbols are bounded by \(C(h^3+h^2)\). The compact modification commutator, expressed in \(Z\), has fixed derivative bounds \(O(h^{-1})\) on a fixed compact. Subtracting its first heat correction at variance \(h^2\) leaves amplitude \(O(h^3)\) with all fixed derivatives there and with global bounded remainders. These estimates follow from the centered Gaussian Taylor formula through degree three and the operator norm bound for smooth symbols with bounded derivatives. For order-four or order-two symbols at infinity that remainder estimate uses the bounded fourth derivatives, so does not require a compact cutoff. The separate first heat corrections add up to \(-h^2\Delta_Z\mathcal G_h/4\) in the original \(Z\) coordinates. Local linear canonical changes only replace this Laplacian by a fixed positive quadratic derivative matrix. Its absolute bound on the balls in (3) is \(C h r_h\). Globally the heat correction is bounded by \(C b_0\), using the original \(O(h^3)\) order-two physical symbol bound and the compact scaled estimates. The finite third Moyal correction of the physical commutator is \(O(h^3)\) in norm for the original dilation and for the compact modification. In the scaled chart the latter has at worst \(O(h^{-1})\) derivatives in the Poisson calculation, with an extra \(h^4\) from the third contraction relative to the principal one.

Therefore the following is an upper form estimate on the true precritical orbit:
\[
 \frac{d}{d\sigma}(U_t^*D_hU_t)+ U_t^*D_hU_t
   \ \le\ C r_h U_t^*(R_h+h)U_t+C U_t^*A_{{\rm out},h}U_t .
                                                               \tag{4}
\]
Indeed where \(\theta_o\) is active the sharp local bound (3) after the first Gaussian correction applies. Outside the locally signed region \(\theta_o=0\), so \(A_{{\rm out},h}\) dominates the global estimate. The bounded \(O(h^2)\) error is at most \(C h r_h\). The derivative can be taken first on the common strictly precritical operator graph \(D(W^2)\) on any compact strict time interval, where the product rule needs only first actions of \(A\). The unitary flow preserves the form domain \(D(W)\) by interpolation, as in the polynomial tightness proof. On each compact interval the differentiated forms have bounded continuous physical order-four coefficients and the pulled flow is strongly continuous on \(D(W)\). Integrate the identity on the graph core and use density to obtain (4) on this common form domain.

## Energy separation with shrinking nested supports

Let \(I_h=[E_*-d r_h^2,E_*+d r_h^2]\) for a sufficiently small fixed \(d>0\), and \(\mathsf P_h=\mathbf1_{I_h}(\widetilde B_h)\). There is no spectrum below \(I_h\) for all small \(h\) by \(D_h\ge-Ch\). We need
\[
   \|A_{{\rm out},h}^{1/2}\mathsf P_h\|\le C_N h^N
       \quad\text{for every fixed }N,\qquad
                  A_{{\rm out},h}\le C\widetilde B_h .           \tag{5}
\]
The second is the global comparison in (1). The following details give the first with the correct weights.

On a guard of the compact transition of \(\theta_i\) separated by \(c r_h\) from \(\mathcal W\), for \(\lambda\in I_h\) the full scaled symbol \(\beta_h\) of \(\widetilde B_h\) satisfies
\[
 \beta_h-\lambda\ge c(r_h^2+p_c/h),\qquad
 |\partial_Z^\ell(\beta_h-\lambda)|\le
     C_\ell h^{-|\ell|/2}r_h^{-|\ell|}(r_h^2+p_c/h).              \tag{6}
\]
Use the same bounds as in (1) before quantization. On the guard, \(|v-K|^2+|n|^2\gtrsim r_h^2\); the lower axial gap is quadratic and normal linear terms cost \(Ch\) by Young's inequality. Take \(d\) small and use \(h=o(r_h^2)\). The derivative bound for \(p_c/h\) uses \(|\nabla p_c|\le C\sqrt{p_c}\), bounded higher derivatives on the guard, and \(h^{-1/2}r_h^{-1}\) costs. The other rows are bounded with fixed derivatives there, and the right side for first derivatives is at least a constant for small \(h\) since \(r_h/\sqrt h\to\infty\).

This gives arbitrary-order energy localization on the transition, uniformly on \(I_h\), by the explicit reciprocal construction used in the center projection proof. In brief divide an actively supported symbol by \(\beta_h-\lambda\), then remove successive Weyl product terms by further division by the same denominator. An order-\(k\) contraction gains \((h/r_h^2)^k\). The reciprocal costs \(r_h^{-2}\) in amplitude, a fixed power. On the compact guard the expansion is the bounded symbol calculus after phase dilation by \(\sqrt h\,r_h\), with parameter \(h/r_h^2\to0\). For comparison with the full operator, the polynomial factor has a finite product. For the non-polynomial far factor \(h^2m(Z/h)\) use separated supports of distance at least \(c r_h\); integration by parts in the Weyl integral gains a positive \(h\) power per derivative. Explicitly use a smooth partition of the two offsets into the cases where the larger one has modulus at least \(c r_h/2\). An integration by parts in the other offset gives decay in the larger offset and gains \(h^2/r_h\) and costs at most \(C(h^{-1}+r_h^{-1}+h^{-1/2}r_h^{-1})\), including derivatives on the partition and factors. The gain is at least order \(h/r_h^2\) after taking the weakest of these bounds. Use enough integrations also to absorb quadratic polynomial growth and the fixed normalization powers. The resulting compact transition errors are \(O(h^N)\) for every \(N\) after retaining enough terms. The eigenvalue count is \(O(h^{-8})\) on the bounded energy band by the lower form bound \(c h^4W^2\) and the four-oscillator count. Arbitrary-order localization persists in norm on the whole band. It applies, in particular, to all transition terms of \([\widetilde B_h,\theta_i(hz)^w]\): polynomial terms have the same supports and fixed amplitude powers, and the non-polynomial products are treated by the same expansion and separated integral estimates.

Take a third fixed-shape smooth cutoff \(\zeta_i\) equal to one still closer to each center, with support separated from the complement of the plateau of \(\theta_i\) by \(c r_h\). The global anti-Wick inequality
\[
 \widetilde B_h-\lambda\ge c r_h^2\widetilde B_h
                               -C\operatorname{AW}(\zeta_i(hz)),
       \qquad \lambda\in I_h ,
\]
follows from the same lower gap used for (6) outside the plateau of \(\zeta_i\) on bounded sets and from the positive quartic drift at infinity. More precisely retain a fraction of \(p_c/h\) everywhere outside that plateau, and retain \(c r_h^2(1+|Z|^4)\) using the quadratic gap near the wells and the strictly positive fixed gap on the rest of a fixed ball. The quartic term at infinity absorbs the \(O(h\langle Z\rangle^4)\) remainder. On the plateau absorb the bounded possible negative part in \(C\zeta_i\). For an eigenvector \(u\) in \(I_h\), apply this inequality to \(v=(1-\theta_i(hz)^w)u\). The expectation of \(\widetilde B_h-\lambda\) on \(v\) is arbitrary-order small by the transition commutator just proved. The \(\operatorname{AW}(\zeta_i)\) expectation on \(v\) is arbitrary-order small by shape separation and centered Gaussian expansion followed by the separated Weyl product. The costs of the cutoff derivatives in these products are \(r_h^{-k}\), with effective parameter \(h^2/r_h^2\). Dividing by \(r_h^2\) still gives arbitrary-order smallness, as does summing over all eigenvectors. Thus
\[
 \|\widetilde B_h^{1/2}(1-\theta_i(hz)^w)\mathsf P_h\|
                                              \le C_N h^N .
\]
For the remaining inside vector use the support separation of \(\theta_i\) from \((1-\theta_o)^2 b_0\) in (5). Its anti-Wick product with \(\theta_i^w\) is arbitrary-order in norm. Indeed its symbol is the Gaussian convolution of the polynomial \(b_0\) plus that of the compact correction \(((1-\theta_o)^2-1)b_0\). The Gaussian expansion is finite for the polynomial. For the compact part the derivative costs are at most \(O(h^{-1}r_h^{-k})\) and the expansion gives arbitrary-order remainders. All retained products vanish by actual support separation after the two parts are added. The finite polynomial product handles the growth at infinity. This proves (5) by the weighted outside estimate and the positive form Schwarz inequality.

## Strong inverse limit at the exact \(h\) scale

Fix \(d_0\) sufficiently large that \(C_h=d_0+h^{-1}D_h\ge1+c h^{-1}R_h\), by (1). It also controls \(\widetilde B_h\) uniformly. Put \(J_h=U_t^*C_h^{-1}U_t\). On compact strict intervals the pulled coercive forms have common domain \(D(W)\). The differences of two inverses factor through the differences of their forms. The integrated form derivative is locally Lipschitz in the norm from \(D(W)\) to its dual, so that differentiating scalar inverse pairings is valid as in the earlier well estimate. If \(y_h=\langle g,J_h g\rangle\), \(u=C_h^{-1}U_tg\), then \(C_h[u]=y_h\). The derivative of \(h^{-1}\) is \(h^{-1}\) in \(\sigma\); apply (4) to obtain
\[
             \dot y_h\ge -C h^\alpha y_h
                              -C h^{1-4\alpha}\|g\|^2 .          \tag{7}
\]
In fact \(h^{-1}(R_h+h)[u]\le C y_h\). Split the \(A_{{\rm out},h}\) form on \(u\) using \(\mathsf P_h\). Its low-band bound is \(O(h^N)\|u\|^2\) to any fixed order by (5). For energies \(E\ge E_*+d r_h^2\) the outer comparison gives
\[
 \sup_{E\ge E_*+d r_h^2}\frac{E}{(d_0+(E-E_*)/h)^2}
                                           \le C h^2r_h^{-4}.
\]
Bound the mixed term by the positive form Schwarz inequality. Division by \(h\) gives precisely (7).

The integrable errors in (7) give a positive strong limit \(J_1\) of \(J_h\): multiply by a bounded scalar integrating factor tending to one and add the integral of the scalar error times the identity. This makes the resulting family bounded and increasing in the order of positive operators. By (1) the limit annihilates \(P_{\rm out}^{\perp}\). On that subspace the norm in \(\mathsf P_h U_tg\) tends to zero by separation of the inverse band from \(C_0^{-1}\), and the norm of \(C_h^{-1}\) on the high band is \(O(h/r_h^2)\). On \(\operatorname{ran}P_{\rm out}\) the limit is injective. If \(g\ne0\) there and \(\langle g,J_1g\rangle=0\), integrate (7) to infinity to get \(y_h\le C h^{1-4\alpha}\|g\|^2\). But the previous \(h^{-1/2}D_h\) spectral tightness puts a fixed positive norm of \(U_tg\) in \(D_h\le M\sqrt h\) for large fixed \(M\) and all small \(h\). This gives \(y_h\ge c_g\sqrt h\), contradicting \(1-4\alpha=3/4>1/2\).

The positive \(J_1\) has dense range in \(\operatorname{ran}P_{\rm out}\). For \(f=J_1g\) replace \(U_tf\) by \(U_tJ_hg=C_h^{-1}U_tg\) with vanishing norm error. The latter vector has spectral norm above \(C_h>M+d_0\) bounded by \(\|g\|/(M+d_0)\). Extend by density to obtain, for each fixed \(f\in\operatorname{ran}P_{\rm out}\),
\[
 \lim_{M\to\infty}\limsup_{h\downarrow0}
               \|\mathbf1_{\{D_h>Mh\}}U_tf\|=0 .                \tag{8}
\]
By (1) the low-energy vector at threshold \(Mh\) has both normal energy \(R_h\) and squared distance \(\min(1,\operatorname{dist}(hz,\mathcal W)^2)\) expectations bounded by \(C(M+1)h\|f\|^2\). The coherent-state isometry transfers the resulting probability bounds to \(U_tf\), with exterior error controlled by (8). Near either center \(p_c(hz)/h\ge c h|\zeta|^2\) and squared distance bounds \(|hx-K|^2\). Thus the joint physical normal variables \(\zeta\) and the variable \(\sqrt h(x-K/h)\) have tight distributions in each fixed well neighborhood. The definition of tightness is that the upper limit of the exterior coherent-state probability tends to zero with increasing fixed cutoffs. The established oscillator channels have a finer longitudinal width \(h^{-1/4}\); reaching it remains part of the completeness problem.

## Replay

The standard-library diagnostic checks the pinned polynomial well-tightness source. It verifies the local second-derivative powers after the exact \(hG\) cancellation, the sign of the axial force near the well, and the high-band inverse bound with a shrinking gap. The written operator proof establishes spectral tightness and the physical normal-coordinate bounds.

```sh
python ch39-radiation-four-standing-bounded-well-normals.py \
  --polynomial ../radiation-four-standing-well-tightness/README.md
```
