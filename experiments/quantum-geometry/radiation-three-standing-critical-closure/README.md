# Logarithmic radius and the three-standing critical record

Let \(c\) be the first mixed critical reading of the actual interacting three-standing ADM radiation Hamiltonian in the increasing analytic drift clock. This argument treats the last part of the reverse entrance problem. It combines the compact scaled exclusion, the high-radius outgoing basin exclusion and the adapted high-energy estimate with a moving logarithmic threshold. The conclusion is vanishing of the additional critical complementary record and strong convergence of the adjoint evolutions through the critical reading.

[Strict driven record unitarity](https://github.com/the-omega-institute/trureturing-experiments/blob/10a0d3ecb724bfd06711c221c1fb4e113f76177f/experiments/quantum-geometry/radiation-three-standing-driven-records/README.md) · [Compact entrance and outgoing basin exclusion](https://github.com/the-omega-institute/trureturing-experiments/blob/6b5ad7e29afda4b1131614eaf366285338ecd906/experiments/quantum-geometry/radiation-three-standing-critical-compact/README.md) · [Adapted high-energy tightness](https://github.com/the-omega-institute/trureturing-experiments/blob/cbd9df03e0cbbb571e87cabbda46bdc09313e9aa/experiments/quantum-geometry/radiation-three-standing-critical-energy/README.md)

## Fixed critical coordinates and the estimates used

Use the fixed critical canonical shear followed by the fixed transverse translation that cancels the \(x^2\)-linear cubic at \(c\). The translation is a fixed Weyl unitary, so the physical oscillator weight is equivalent to the translated quadratic plus a constant. Let \(s\) increase in reverse physical time, \(h=t-c\) decrease with \(dh/ds=-1\), and \(\epsilon=\sqrt h\). Denote the exact real reversed polynomial by \(H_h\), and put
\[
 X=h^{3/4}x,\quad P=h^{1/4}\eta,\quad Q=h^{1/4}U,\quad
 D=(P,Q),\quad E_0=h^2H_h,\quad
 {\cal G}_h=1+X^4+X^2|D|^2+\epsilon^2|D|^4 .
\]
Here \(U,Q\) have four real components and \((X,P)\) is the longitudinal pair. The instantaneous Weyl parameters are \(\epsilon^2\) longitudinally and \(\epsilon\) transversely. Derivatives with respect to \(s\) hold the original translated critical coordinates fixed. Write \(D_s=\partial_s+\{\cdot,H_h\}\).

For a fixed strict terminal time \(b>c\), let \(z_h=V(b,c+h)^*\eta\) for a fixed terminal bulk state \(\eta\). The strict driven record unitaries and the forward norm balance through \(c\) give the critical forward record isometry \(\mathcal U_c(b)\). Let \(\mathcal K_b\) be the orthogonal complement of its range and \(Q_c(b)\) the bulk compression of that complementary projection. Set \(k_b=P_{\mathcal K_b}(\eta,0)\) and let \(u_h\) be its earlier bulk component under inverse strict transport. The same isometry construction as in the two-standing critical complement gives
\[
 |u_h\rangle\langle u_h|\le \|k_b\|^2 Q_c(c+h),\qquad
 \|u_h\|\longrightarrow\|k_b\|,\qquad
 z_h-u_h\longrightarrow V(b,c)^*\eta\quad\text{in }H .
 \tag{1}
\]
For clarity, extend the strict unitaries to \((c,b)\) by identifying record coordinates prior to their source. A fixed incoming record can be approximated by one supported strictly after \(c\). For such an input, strict concatenation and forward strong continuity give a strong limit of these unitaries, since the difference of the two earlier outgoing records is bounded by the initial short-interval defect and the bulk norm difference. This gives \(\mathcal U_c(b)\), an isometry with exact strict restart. The inverse strict transport of \(k_b\) preserves its norm with earlier outgoing component equal to the restriction of its fixed terminal outgoing record to \((c,c+h)\). That restriction tends to zero. The range component of \((\eta,0)\) has fixed critical input \((V(b,c)^*\eta,I_{c,b}\eta)\), where \(I_{c,b}\) is the glued incoming record of the strict reverse trajectory. At reading \(c+h\) its bulk component tends to this fixed bulk input by strong forward continuity and the vanishing norm of the earlier incoming restriction. This proves (1), including the operator bound from the earlier complementary projection.

We use the adapted-energy construction in the following form. There is a smooth angular basin observable \(0\le a_{\rm out}\le1\), supported at uniformly large \(|X|\), with \(D_s a_{\rm out}\ge0\). Let \(\chi=1-a_{\rm out}\). The real energy \(E\) agrees with \(E_0\) at sufficiently small \(|X|\). On \(\chi>0\) at large \(\mathcal G_h\), one has \(E\asymp\mathcal G_h\) and \(D_s E\le0\). In particular for each fixed large \(M\),
\[
 \chi>0,\ E\le 2M
       \ \Longrightarrow\ {\cal G}_h\le C_M,\quad |XP|\le P_M .
 \tag{2}
\]
For a smooth increasing cutoff \(a_M(E)\) vanishing below \(M\) and equal to one above \(2M\), the already established high-energy readout gives
\[
 \lim_{M\to\infty}\limsup_{h\downarrow0}
                         \|[\chi a_M(E)]^w z_h\|=0 .
 \tag{3}
\]
On energy transitions the scaled symbol derivative cost is at most \(C_{ab,M}\epsilon^{-a/2}\) for \(\partial_X^a\partial_D^b\) on bounded symbols, and at most \(C_{ab,M}\epsilon^{-2-a/2}\) on their reverse time-derivative contributions. Angular order-two contributions to a time derivative at large \(|X|\) obey \(C_k\epsilon^{-2}|X|^{2-k}\) after \(k\) phase derivatives. These are the adapted-energy symbol estimates.

We also use the actual angular basin exclusion on the support of the outgoing observable and its small enlargement, so \(\|a_{\rm out}^w u_h\|\to0\). The compact scaled estimate says \(\|f^w u_h\|\to0\) on every fixed compact \((X,P,Q)\) support separated from \(X=0\). To pass from a compact longitudinal test and a finite normalized-action window to this formulation, compose on the right with a smooth longitudinal cutoff equal to one near the projected support, with a vanishing longitudinal Weyl error. For the two transverse oscillator sums \(J_\epsilon=\epsilon\sum_j\omega_j(2N_j+1)\), the products \(f^w J_\epsilon^m\) are uniformly bounded for each fixed \(m\), by finite Weyl multiplication on a compact symbol. The tail outside \(J_\epsilon\le L\) costs \(O(L^{-m})\). First take \(h\to0\) at fixed \(L\) and then \(L\to\infty\). This also proves the compact test assertion for \(z_h\), by (1) and strong vanishing of the compact symbol moving to longitudinal physical radii of order \(h^{-3/4}\). Bounded families with uniform derivatives on the same compact support obey the same conclusion, by composition with a common smooth cutoff equal to one near the support.

## The small longitudinal coordinate estimate

Put \(p=XP=h x\eta\), \(\sigma=-\log h\), and
\[
 {\cal R}=\log(\sqrt h\,|x|)+2a p
           =\frac{\sigma}{4}+\log|X|+2aXP,\qquad X\ne0 .
\]
The leading scaled reverse quartic is \(aX^2P^2+X^2Q^{\mathsf T}B_0Q-\kappa X^4\), with \(a,\kappa>0\), \(B_0>0\) on the four transverse letters. The Hamilton equations give the exact identities
\[
 hD_s p=-p+(P\partial_P-X\partial_X)E_0,\qquad
 hD_s{\cal R}=-\tfrac12+\partial_P E_0/X+
                         2a[-p+(P\partial_P-X\partial_X)E_0].
 \tag{4}
\]
In particular the transverse Poisson bracket does not act on the test.

For the error terms in (4) the actual scaled monomials have the following powers. For the quartic remainder after its leading row, at position degree \(i=4,3,2,1,0\) and normal degree \(4-i\), the coefficient bounds are
\[
               O(\epsilon^2),\quad O(\epsilon),\quad
               O(\epsilon^2),\quad O(\epsilon),\quad O(\epsilon^2)
\]
respectively. At the critical reading the pure slope and all first projective derivatives vanish. The fixed shear removes the longitudinal-transverse cross block of the definite Hessian at that reading. These facts give the first three remainder bounds and the last two follow by the coordinate scaling. For the cubic rows at position degrees \(i=3,2,1,0\), the bounds are respectively
\[
               O(\epsilon^{3/2}),\quad O(\epsilon^{5/2}),\quad
               O(\epsilon^{3/2}),\quad O(\epsilon^{5/2}) .
\]
In fact their unadjusted weights are \(\epsilon^{5/2-i}\). The pure \(x^3\) coefficient vanishes at the critical reading by the odd longitudinal parity and the vanishing quartic \(x^3U\) row there. The fixed transverse translation cancels the \(x^2U\) coefficient at that reading, and the pure \(x^2\eta\) cubic coefficient vanishes there by the all-odd restriction and the vanishing critical mixed \(x^2\eta U\) quartic row. The two higher position cubic coefficients thus gain \(O(h)\). All quartic and cubic coefficients here are for the full physical polynomial with fixed nonzero interaction. The quadratic coefficients at position degrees \(2,1,0\) have respective bounds \(O(\epsilon),O(\epsilon^2),O(\epsilon^3)\). The remaining rows are smaller.

Suppose \({\cal G}_h\le C_M\) and \(\sqrt\epsilon\le|X|\le1\). Then \(|D|\le C'_M/|X|\). The five quartic remainder rows contribute at most
\(C_M(\epsilon+\epsilon/X^2+\epsilon^2/X^4)\)
to (4). For example applying either \(P\partial_P-X\partial_X\) or \(\partial_P/X\) to an \(X D^3\) term there gives \(O(\epsilon/|X|^2)\). The two lowest-position cubic rows contribute at most \(C_M(\epsilon^{3/2}/|X|+\epsilon^{5/2}/|X|^3)\le C_M\epsilon\). The translated higher-position cubic rows and lower degree terms satisfy the same \(C_M\epsilon\) bound. The leading \(aX^2P^2\) terms cancel exactly between \(\partial_PE_0/X\) and \(-2ap\), and the \(P\partial_P-X\partial_X\) derivative of that term is zero. Consequently
\[
 hD_s{\cal R}=-\tfrac12-4aX^2Q^{\mathsf T}B_0Q+8a\kappa X^4+
             O_M\left(\epsilon+\frac{\epsilon}{X^2}+
                                          \frac{\epsilon^2}{X^4}\right).
 \tag{5}
\]
The polynomial calculation also gives uniform fixed derivatives of the left side bounded by \(C_{ab,M}|X|^{-a}\), for \(\partial_X^a\partial_D^b\) where \(\epsilon/X^2\le1\) at bounded adapted energy. In fact differentiating a monomial in \(X\) costs at most one inverse \(X\), and differentiating in a normal letter removes a factor whose worst-case size was \(C_M/|X|\). The derivatives of the explicit \(1/X\) factor obey the same bound. Positive-order derivatives of \({\cal R}\) itself have this bound as well, since \(\partial_X{\cal R}=1/X+2aP\).

## A decreasing threshold and its Weyl estimate

For fixed \(M\), choose \(D_M>0\) small enough that \(D_M e^{4aP_M+1}\) is below the angle and energy-correction support in \(X\), and small enough that \(8a\kappa |X|^4<1/16\) on the resulting interval. Choose \(T_*>2aP_M\) large enough to make the inverse powers in the error of (5) smaller than \(1/16\) when \(|X|\ge\sqrt\epsilon e^{T_*-2aP_M}\). At an arbitrarily small fixed starting reading \(\rho>0\), let \(\sigma_0=-\log\rho\) and \(T_0=\sigma_0/4+\log D_M+2aP_M>T_*\). Take a smooth nonincreasing \(T(\sigma)\) from \(T_0\) to \(T_*\), eventually equal to \(T_*\), with \(-1/8\le T'\le0\). If \(a_R\) is a fixed smooth increasing cutoff from zero below 0 to one above 1, put
\[
 \beta=\chi\big[a_M(E)+(1-a_M(E))a_R({\cal R}-T)\big],\qquad b=\beta^2 .
 \tag{6}
\]
The logarithmic factor is set to zero at \(X=0\), smoothly at every finite phase point. On its active transition in (6), (2) gives
\[
       \sqrt\epsilon\,e^{T_*-2aP_M}
       \le |X|\le D_M e^{4aP_M+1}.
 \tag{7}
\]
The upper bound follows from \(\sigma\ge\sigma_0\), \(T\le T_0\) and \(|p|\le P_M\). Choose \(h\) small enough for the remaining \(O_M(\epsilon)\) bound in (5). The negative definite term in \(Q\) is favorable. This gives \(hD_s({\cal R}-T)\le-1/8\). The product derivative in (6) then has sign \(D_s b\le0\), using \(D_s\chi\le0\), \(D_s E\le0\) on the energy transition, and \(D_s a_R\le0\) when \(1-a_M\ne0\).

We check the uniform Weyl upper error caused by the logarithmic term. In its active transition \(\chi=1\) and \(E=E_0\). The bounds following (5) and (7) give \(\partial_X^a\partial_D^b\) costs \(C_{ab,M}\epsilon^{-a/2}\) on fixed positive-order derivatives of the cutoff, and \(C_{ab,M}\epsilon^{-2-a/2}\) on \(-D_s b\) and its fixed derivatives there. Terms combining an energy transition with derivatives of the logarithmic cutoff satisfy the same bounds by (2). In the regions where the logarithmic cutoff is constant the old energy and angular bounds apply. The longitudinal coherent-state variance is \(\epsilon^2\), and the transverse one is \(\epsilon\). Centered Gaussian convolution cancels first derivatives. Its second-order error on \(-D_s b\) is bounded by \(C_M\epsilon^{-1}\): a pair of \(X\) derivatives costs \(\epsilon^{-1}\) and is multiplied by \(\epsilon^2\), while a pair of \(Q\) derivatives costs no additional power and gives variance \(\epsilon\). The angular order-two derivative terms also have this bound because their second derivatives no longer grow with \(|X|\). After dilation to parameter one, further derivatives of these errors cost at most constants, since each \(X,P\) derivative gains \(\epsilon\) and each \(Q\) derivative gains \(\sqrt\epsilon\). Order-zero Weyl bounds thus bound the error in operator norm. The anti-Wick form of the exact symbol \(-D_s b\) is positive.

The polynomial Weyl commutator has only its Poisson term and third-order contractions. The physical \(H_h=\epsilon^{-4}E_0\) gives a coefficient \(\epsilon^{-1+l}\) for \(l\) longitudinal contractions. Exactly \(l\) derivatives in \(X\) occur across both factors. On the new transition, the bounded-\({\cal G}_h\) polynomial block estimates and (7) give combined cost at most \(C_M\epsilon^{-l/2}\). For detail, bounds \(|X|\le C_M, |D|\le C_M\epsilon^{-1/2}, |X||D|\le C_M\) on each mixed monomial imply \(|\partial_X^a\partial_D^b E_0|\le C_{ab,M}\epsilon^{-a/2}\). The cubic position-degree-two coefficient has the additional gain from the fixed translation, so it satisfies this estimate as well. Thus the higher commutator remainder has norm \(O_M(\epsilon^{-1})\), including after the parameter-one derivatives. Outside the new transition the earlier high-energy and angular estimates apply. We have proved
\[
 \partial_s b^w+i[H_h^w,b^w]\le C_M h^{-1/2}1 .
 \tag{8}
\]
The constants depend on \(M\) and the fixed thresholds in (7), independently of \(\rho,T_0\) and the length of the threshold descent.

For the bounded cutoff symbols, the same derivatives show first derivatives of size \(O_M(\sqrt\epsilon)\) after the parameter-one dilation and second derivatives \(O_M(\epsilon)\). These bounds yield \(O_M(\epsilon)\) Gaussian comparison and product errors. One direct product proof uses the coherent-state transform \(T_{\rm coh}\), with range projection having a fixed Gaussian kernel bound in those variables. Commuting the projection past a symbol of Lipschitz size \(O_M(\sqrt\epsilon)\) gains this factor in both Schur bounds. Its product error between two such symbols is the product of the two commutator bounds. In particular \((\beta^2)^w=(\beta^w)^*\beta^w+O_M(\epsilon)\).

Apply (8) to the actual shifted reverse solution on any fixed strict interval between \(\rho\) and \(h>0\). Its shifted dissipative generator has real error \(O(\delta^2)\) in the quartic form scale and imaginary part \(-\delta D_\delta\), where \(D_\delta\ge cW^2\). The \(b^w\) expectation is differentiable by the oscillator triple product rule. The nonnegative leading damping product has at most an order-two form loss, by Gaussian comparison at these fixed endpoints. It costs \(C_{h,\rho,M}\delta\int\langle u,(W+1)u\rangle=O_{h,\rho,M}(\sqrt\delta)\|\eta\|^2\), using the shifted norm identity. The real commutator error is also vanishing. Take the strong strict boundary limit after integrating at fixed \(h,\rho\), and use the cutoff-square comparisons at both ends. This gives
\[
 \|\beta(h)^w z_h\|^2\le\|\beta(\rho)^w z_\rho\|^2+
                                     C_M\sqrt\rho\,\|\eta\|^2 .
 \tag{9}
\]

## Exhausting the complementary vector

At \(\rho\), the additional part of \(\beta\) beyond the high energy cutoff has logarithmic argument
\(\log|X|-\log D_M+2a(p-P_M)\).
It is supported in \({\cal G}_\rho\le C_M,|X|\ge D_M\), a fixed compact scaled region separated from \(X=0\), with uniform derivatives. Its action on \(z_\rho\) disappears as \(\rho\downarrow0\). For any tolerance choose \(M\) fixed, large enough to make the high-energy norm limsup small by (3). Then choose \(\rho\) small enough to make both additional terms on the right of (9) small. After the threshold reaches \(T_*\), \(\beta(h)^w\) tends strongly to zero on each fixed physical vector. Its two parts are supported either at large adapted energy or at \(\sqrt h|x|\ge e^{T_*-2aP_M}\). For Schwartz input the coherent-state probability of these regions tends to zero: the physical longitudinal coherent widths are \(h^{-1/4}\) in \(x\) and \(h^{1/4}\) in \(\eta\), and the two transverse widths are of order one, so the scaled \({\cal G}_h\) tends to one in probability and \(\sqrt h|x|\) to zero. Use Gaussian comparison and density. Thus the small norm conclusion of (9) also holds for \(u_h\), by (1).

The real cutoff identity at that stage is exact:
\[
 1=a_{\rm out}+\beta+\gamma_h,\qquad
 \gamma_h=\chi(1-a_M(E))(1-a_R({\cal R}-T_*)).
 \tag{10}
\]
The outgoing term vanishes on \(u_h\) by the basin result. On the support of \(\gamma_h\), \({\cal G}_h\le C_M\) and
\[
 \sqrt h\,|x|\le e^{T_*+1+2aP_M},\qquad
 h(\eta^2+|U|^2)=\epsilon |D|^2\le\sqrt{C_M}.
\]
Hence there \(h w_{\rm phys}\le C\), for \(w_{\rm phys}\) the original positive oscillator quadratic expressed in the translated coordinates. Choose a smooth compact function \(\vartheta(h w_{\rm phys})\) equal to one on a neighborhood of this support. Its scaled derivative costs obey the same coherent-state bounds, since its transition has \(|X|\le C\sqrt\epsilon\), \(|D|\le C\epsilon^{-1/2}\). Thus the product comparison writes \(\gamma_h^w=\gamma_h^w\vartheta(h w_{\rm phys})^w+O_M(\epsilon)\). The isotropic compact critical exclusion gives \(\|\vartheta(h w_{\rm phys})^w u_h\|\to0\). Equivalently if formulated with the projections onto \(W\le L/h\) for every fixed \(L\), use the bound \(\|\vartheta(h w_{\rm phys})^w(hW)^m\|\le C_m\) from finite Weyl multiplication in the isotropic semiclassical scaling. First take \(h\to0\) at fixed \(L\), then \(L\to\infty\). This proves vanishing of the last term of (10).

Quantizing (10) and sending the tolerance to zero shows \(\|u_h\|\to0\). Its norm also tends to \(\|k_b\|\) by (1), so \(P_{\mathcal K_b}(\eta,0)=0\) for every terminal bulk vector and \(Q_c(b)=0\). This holds at every sufficiently near strict target \(b\), because the estimates restart at a smaller strict reading. A complementary element supported only in terminal outgoing records must also vanish. Its reverse strict bulk component is zero at every earlier strict reading by the zero compression there, while its retained early outgoing record tends to zero by the \(L^2\) time norm. Therefore \(\mathcal K_b=0\) and the ordinary critical incoming and outgoing record map is unitary.

The critical adjoint shift convergence follows from the strict incoming norm identity and its glued record at \(c\). The weak reverse limit at \(c\) has the same norm as the one-sided strict and precritical reverse norms because \(Q_c(b)=0\). The actual shifted squared norms are monotone in reverse time, so neighboring strong limits squeeze the norm at \(c\). Weak convergence there is then strong. For earlier targets continue through \(c\) by the subcritical unitary and shifted composition. For the uniform assertion, consider shifts and ordered pairs \((\delta_n,t_n,s_n)\to(0,t,s)\) on a compact time square. If \(t=s\), the uniform short-interval estimate on finite oscillator inputs and density give convergence to the diagonal identity. If \(t>s\), replace \(s_n\) by \(s\) with vanishing norm error on the fixed input, by composition and the same estimate. The norms of \(U_{\delta_n}(t_n,s)\psi\) are bounded between their values at two fixed targets around \(t\) by contractive norm monotonicity. Strong convergence at those targets and continuity of the real trace-balance norm show convergence of the norms to \(\|V(t,s)\psi\|\). Joint weak convergence identifies the strong limit. Reverse time gives the same proof for adjoints, using the just established absence of the critical reverse atom for norm continuity. Compactness of the ordered square gives uniform convergence on each fixed vector. The forward endpoint loss and the reverse strict incoming loss are precisely their ordinary records.

## Replay

The companion script verifies the logarithmic derivative identity and the mixed Weyl exponents exactly over the rationals. It reconstructs the translated three-standing polynomial from the pinned compact entrance replay and evaluates it on both longitudinal ends at three clock offsets. All 72 actual small-radius tests passed. The largest log derivative was approximately −0.500000091, and the largest derivative after subtracting a threshold of speed −1/8 was approximately −0.375000091. These values are sample diagnostics. The uniform bounds and the critical complement conclusion follow from the operator estimates above.

Use the sibling experiment layout or supply --compact, --flow, --two, --three, --endpoint and --critical-seeds explicitly. The script uses Python with mpmath.
