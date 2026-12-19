# Unitary incoming endpoint of the three-standing mixed radiation threshold

Consider the actual three-standing radiation Hamiltonian retaining wave numbers \(1,2,3\), the free oscillators, the cubic Wick interaction with fixed real nonzero coupling, and its quartic Wick interaction with the squared coupling. At the exact first mixed critical threshold \(X_c^{(1,2,3)}=0.007667659099087\ldots\) the principal quartic has a unique projective zero and a negative definite projective Hessian. Its discounted physical derivative is strictly positive on an interval across that threshold. We prove strong unitary incoming propagation to this endpoint, retaining all cubic couplings and lower Weyl-ordering terms. The unique weak total-occupation family admits exact crossing factorization through this incoming unitary.

## Canonical rotation following the mixed stationary direction

Let \(t_c=\sqrt{X_c^{(1,2,3)}}\) in the physical positive conformal time of the standing-mode chart. Write \(H(t)\) for the actual physical selfadjoint polynomial on the finite occupation core, before specifying its extensions. At each positive \(t\) it is the free positive quadratic plus the actual cubic and quartic Wick polynomials, with the positive physical normalization and the fixed couplings. Its homogeneous principal Weyl symbol \(P_{4,t}\) is negative definite for \(t<t_c\) and at \(t_c\) has exactly the two antipodal zero directions of the mixed critical ray, by the [exact three-standing geometry proof](https://github.com/the-omega-institute/trureturing-experiments/blob/dbdf4395bdbd7f8f3077a44f957648ee73148d22/experiments/quantum-geometry/radiation-three-standing-critical-geometry/README.md). The stationarity derivative at the critical point is positive in physical \(t\), since \(X=t^2\) is increasing and the physical amplitude map and positive normalizations preserve the derivative at a stationary homogeneous zero.

Use the usual Euclidean unit sphere of the six fixed physical oscillator quadratures. The definite projective Hessian gives a nondegenerate maximum of the restriction of \(P_{4,t_c}\) to that sphere near either chosen lift of the critical ray. The implicit function theorem yields an analytic unit stationary vector \(v(t)\) on a neighborhood of \(t_c\). The critical ray lies in the two-mode odd subspace of modes one and three. The spatial translation by \(\pi\) acts by minus the identity on this odd subspace and identity on the even mode two. Combined with the global sign symmetry of a quartic, it gives invariance of the quartic under flipping only the even subspace. This symmetry fixes the chosen lift at \(t_c\). Local uniqueness of the analytic stationary continuation forces \(v(t)\) to stay in the odd subspace. No condition of flipping a single rotated odd direction is used.

Identify the two odd physical canonical pairs with \(\mathbb C^2\), using the real positions and momenta as real and imaginary parts. Write the unit stationary vector as \((v_1(t),v_3(t))\in\mathbb C^2\). The complex unitary matrix with columns
\[
 v=(v_1,v_3)^T,\qquad (-\bar v_3,\bar v_1)^T
\]
maps the first real position axis to \(v\). Its real representation is orthogonal and symplectic, analytic in real \(t\), and acts as the identity on the even pair. Use its number-preserving second quantization \(S(t)\), which implements the canonical rotation on the oscillator letters and hence exact Weyl polynomial covariance. It commutes with the full number \({\cal N}=N_1+N_2+N_3\), and its connection \(-iS(t)^*S'(t)\) is a smooth real quadratic plus scalar. In the actual rotated Schrödinger equation the generator is
\[
                  H_{\rm rot}=S^*H S-iS^*S'.
\]
The connection and its time derivative are retained among the bounded-coefficient lower-order polynomials.

In the rotated chart let \(x\) be the position coordinate along the stationary lift, \(\eta\) its canonical momentum, and \(Y\in\mathbb R^5\) all the other phase coordinates, including \(\eta\). The principal quartic in these variables has the exact form
\[
 P_{4,t}(x,Y)=-\varepsilon(t)x^4+x^2 B_t(Y)+x C_t(Y)+D_t(Y).
 \tag{1}
\]
Stationarity on the physical unit sphere at the first coordinate axis eliminates every \(x^3 Y_i\) monomial, including those with the other odd transverse pair. The homogeneous transverse terms \(B_t,C_t,D_t\) have degrees two, three and four. At \(t_c\), \(B_{t_c}\) is negative definite on all five coordinates. Smooth continuation gives the same uniform negativity near the endpoint. The stationary value has a positive derivative at \(t_c\). After restricting the neighborhood,
\[
 \varepsilon(t)>0\quad (t<t_c),\qquad
 \varepsilon(t)\asymp t_c-t,\qquad \varepsilon'(t)\le0 .
 \tag{2}
\]
The actual principal form satisfies
\[
 c(\varepsilon x^4+x^2|Y|^2+|Y|^4)
 \le -P_{4,t}(x,Y)
 \le C(\varepsilon x^4+x^2|Y|^2+|Y|^4).                             \tag{3}
\]
Near the two pure rotated directions, take \(|Y|\le\gamma |x|\) with a fixed sufficiently small \(\gamma>0\). The definite \(x^2 B_t\) term absorbs \(xC_t+D_t\), and \(|Y|^4\) is also bounded there by \(\gamma^2 x^2|Y|^2\). Away from those directions the compact sphere has a uniform negative bound at criticality, by the global uniqueness certificate. That bound persists nearby, and proves (3) on the complement. The upper inequality follows from (1) and Young's inequality.

## Retaining the full cubic

The half-period symmetry acts as minus identity jointly on the rotated two odd-mode pairs, and as identity on the even pair. The cubic restricted to the entirely odd subspace vanishes. In particular its pure \(x^3\) coefficient vanishes at every \(t\) in this rotating chart. Its general exact homogeneous form is
\[
 P_{3,t}(x,Y)=x^2 L_t(Y)+x Q_t(Y)+R_t(Y),                            \tag{4}
\]
with homogeneous degrees one, two and three in \(Y\). Both \(x^2 L_t\) and all the other allowed terms are kept. The linear \(L_t\) can involve only the even transverse pair, since \(x^2\) is invariant under the joint odd sign and a single odd letter changes sign. In particular \(\partial_\eta L_t=0\). In contrast \(x Q_t\) can contain mixed odd-even transverse factors and \(R_t\) can contain the remaining transverse couplings. No individual odd-coordinate sign symmetry is presumed.

The smooth coefficient family and its coefficient derivative obey the same estimates. For arbitrary fixed \(\gamma_0>0\), their cubic absolute values satisfy
\[
 \begin{split}
 |x^2 L_t(Y)|&\le \gamma_0 x^2|Y|^2+C_{\gamma_0}x^2,\\
 |x Q_t(Y)|&\le \gamma_0 x^2|Y|^2+C_{\gamma_0}|Y|^2,\\
 |R_t(Y)|&\le \gamma_0 |Y|^4+C_{\gamma_0}.
 \end{split}                                                       \tag{5}
\]
The first inequality is the necessary extra absorption for the genuine three-mode \(x^2\)-linear-even coupling. It requires control of \(x^2\) with a fixed positive coefficient, which we include in the energy. It requires no estimate by the degenerating \(\varepsilon x^4\).

## Positive anisotropic energy and integrable derivative

Let \(W=1+{\cal N}\), and choose fixed constants \(L,C_0\) sufficiently large. Use on the Schwartz core
\[
 K(t)=-H_{\rm rot}(t)+L x^2+C_0,\qquad
 E_\varepsilon=\varepsilon x^4+x^2|Y|^2+|Y|^4+x^2+1.
\]
In three normalized coherent oscillator coordinates, the anti-Wick operator of a real symbol \(a\) is its integral against the coherent-state rank-one projectors with the normalized phase-space measure. Its Weyl symbol is \(e^{\Delta/4}a\). For polynomials, the exact anti-Wick readout of a Weyl operator with symbol \(P\) is therefore \(e^{-\Delta/4}P\), with a finite heat expansion. The Wick-to-Weyl ordering of the actual Hamiltonian also lowers degrees by two. Both finite conversions and the rotating quadratic connection have smooth bounded lower coefficients in the neighborhood. The term \(Lx^2\) under the latter conversion is \(Lx^2-L/2\).

Using (3) and (5) for the anti-Wick readout of \(K\), absorb the mixed and transverse cubic powers by taking \(\gamma_0\) small. Absorb the remaining \(|Y|^2\) terms into \(|Y|^4+1\), then take \(L\) large to dominate the remaining \(x^2\) terms and \(C_0\) large enough to cover constants including the heat correction \(-L/2\). The upper bound follows by the same inequalities. Positivity of anti-Wick quantization gives the uniform two-sided form estimate
\[
 c_1\langle\psi,\operatorname{AW}(E_\varepsilon)\psi\rangle
 \le\langle\psi,K(t)\psi\rangle
 \le C_1\langle\psi,\operatorname{AW}(E_\varepsilon)\psi\rangle .  \tag{6}
\]
In particular this controls the physical oscillator weight uniformly:
\[
                         \langle W\rangle_\psi
                              \le C_2\langle K(t)\rangle_\psi.     \tag{7}
\]
Indeed \(E_\varepsilon\ge c(1+x^2+|Y|^2)\). The anti-Wick operator of the quadratic \(x^2+|Y|^2=2\sum_{j=1}^3|z_j|^2\) is \(2({\cal N}+3)\). More generally the anti-Wick operator of \((\sum |z_j|^2)^m\) is diagonal with value
\[
                  ({\cal N}+3)({\cal N}+4)\cdots({\cal N}+m+2).
\]
This follows by angular integration and the sum of the three independent squared-radius Gamma variables of shapes \(n_j+1\).

The derivative of the anti-Wick energy has principal part
\(\varepsilon' x^4-x^2 B'_t(Y)-x C'_t(Y)-D'_t(Y)\).
The first term is nonpositive by (2). The other terms are bounded in absolute value by \(C(x^2|Y|^2+|Y|^4)\). The missing \(x^3Y\) terms of (1) remain missing after differentiation because the chart tracks stationarity at every time. The derivative of the cubic has the exact form (4) with differentiated coefficients and satisfies (5). The remaining derivatives, including the connection derivative and the two finite ordering corrections, have bounded degree at most two. It follows from (6) and positive anti-Wick comparison that
\[
                          K'(t)\le C_3 K(t)                       \tag{8}
\]
in quadratic form sense on the core.

The only commutator needed in the energy derivative is the exact quadratic Weyl commutator
\[
           i[H_{\rm rot},x^2]
                     =\operatorname{Op}^w(2x\partial_\eta P_t),  \tag{9}
\]
where \(P_t\) is the full real Weyl symbol of \(H_{\rm rot}\). All higher odd contractions vanish for \(x^2\). The sign uses \(D=-i\partial_x\), so \(i[D,x^2]=2x\). From (1) the \(x^4\) contribution is zero. The largest degree-four term is bounded by \(C|x|^3|Y|\), and
\[
 |x|^3|Y|\le \frac{1}{2\sqrt\varepsilon}
                      (\varepsilon x^4+x^2|Y|^2).
\]
The remaining quartic powers in (9) are bounded by \(C(x^2|Y|^2+|Y|^4)\). In (4), \(x^2L_t\) gives no contribution because \(\partial_\eta L_t=0\); the \(xQ_t\) term contributes at most \(C x^2|Y|\), and \(R_t\) contributes at most \(C |x||Y|^2\). Both are controlled by (5). The lower degrees and the anti-Wick corrections to (9) have the same bounded quadratic and scalar estimates as before. Consequently
\[
       |\langle\psi,i[H_{\rm rot},x^2]\psi\rangle|
          \le C_4(1+\varepsilon^{-1/2})\langle\psi,K(t)\psi\rangle .
                                                                    \tag{10}
\]
This coefficient is integrable up to \(t_c\).

## Domains, graph product rule and the endpoint limit

For any compact strictly subcritical time interval the principal quartic is strictly elliptic. On the finite occupation core, the operator \(-H_{\rm rot}\), after adding a scalar, is symmetric and bounded below by one, by the anti-Wick form argument. Every matrix entry of the full polynomial is bounded by \(C(1+{\cal N})^2\), and the number of nonzero occupation increments is fixed. For completeness choose a smooth diagonal cutoff \(\chi_K({\cal N})\) equal to one below \(K\), zero above \(2K\), with finite-increment differences bounded by \(C/K\). Let \(A\ge1\) denote the shifted negative Hamiltonian on the core. For a deficiency vector \(u\in\ker(A^*\mp i)\), testing its adjoint equation against \(\chi_K^2u\) and taking the real part gives
\[
  \langle\chi_Ku,A\chi_Ku\rangle
     =-\tfrac12\langle u,[\chi_K,[\chi_K,A]]u\rangle .
\]
The double commutator has entries equal to the original finite-band entries multiplied by squared cutoff differences. They have fixed uniform bounds, and lie at occupations comparable to \(K\). Their contribution tends to zero by the vanishing Hilbert norm tail of \(u\). Since the left side is at least \(\|\chi_Ku\|^2\), the deficiency vector is zero. Thus the operator is essentially selfadjoint on the finite product Hermite core.

The closure has common operator domain \(D(W^2)\). One direction of the graph norm equivalence follows from the weighted finite-band entries. Conversely the exact Weyl product for \(H_{\rm rot}^2\) has degree-eight principal term \(P_{4,t}^2\), positive elliptic uniformly on the compact strictly subcritical interval, with lower terms of degree at most seven. Its anti-Wick symbol is bounded below by \(c(x^2+|Y|^2)^4-C\). The radial coherent moment formula above gives
\[
 \|H_{\rm rot}\psi\|^2\ge
 16c\langle\psi,({\cal N}+3)({\cal N}+4)({\cal N}+5)({\cal N}+6)\psi\rangle
                              -C\|\psi\|^2 .
\]
The resulting reverse graph equivalence completes the finite core to \(D(W^2)\). The physical generator has the same domain, since the rotating unitary commutes with \({\cal N}\) and the connection has bounded quadratic coefficients. The coefficients and their derivatives define continuously differentiable maps \(D(W^2)\to{\cal H}\) with uniform bounds on each such compact interval. The common-domain nonautonomous theorem for selfadjoint generators therefore gives its unitary evolution, graph-continuous on \(D(W^2)\) and Hilbert-strong differentiable there. The evolutions on overlapping compact intervals agree by uniqueness.

Take graph-domain initial data and the rotated orbit \(\psi(t)\). For \(J(t)=\langle\psi(t),K(t)\psi(t)\rangle\), the Hilbert product rule, graph continuity and coefficient differentiability give
\[
  J'(t)=\langle\psi,K'\psi\rangle
               +L\langle\psi,i[H_{\rm rot},x^2]\psi\rangle .
\]
The \(-H_{\rm rot}\) contribution paired with \(-iH_{\rm rot}\psi\) has zero real part. For the commutator this identity uses the mixed pairing of \(H_{\rm rot}\psi\) with \(x^2\psi\). Both are Hilbert vectors for \(\psi\in D(W^2)\); no second application of \(H_{\rm rot}\) to such a vector is needed. The polynomial identities and form bounds proved on the core extend by graph density. Equations (8)–(10) imply
\[
                   J'(t)\le C(1+\varepsilon^{-1/2})J(t).
\]
By (2) and Gronwall's inequality \(J\) stays uniformly bounded for each fixed graph-domain datum as the endpoint is approached. By (7) the physical and rotated orbits therefore have uniformly bounded first occupation moment, since \(S(t)\) commutes with the number operator. The corresponding finite total-occupation projections have finite rank and the squared norm tails beyond occupation \(K\) are at most \(C/(1+K)\) for that orbit. Thus the physical forward orbit is norm precompact.

For the physical unitary subcritical family \(U(t,s)\), its inverse maps \(U(s,t)\) converge strongly as \(t\uparrow t_c\). On a fixed finite occupation vector \(\phi\), the source derivative is \(iU(s,t)H(t)\phi\). Its norm is uniformly bounded near \(t_c\) because the polynomial coefficients extend there. This gives strong Cauchy convergence on the finite core and then on every vector by the norm-one bound. Denote the limiting isometry by \(T\). Forward adjointness gives the weak limit \(U(t,s)\psi\rightharpoonup T^*\psi\). For graph-domain data norm precompactness implies strong convergence to this unique weak limit. Density and norm-one bounds extend the forward convergence to all Hilbert inputs. Both families have strong limits and satisfy the inverse identities, so the endpoint \(U(t_c,s)=T^*\) is unitary with inverse \(T\). This proves an actual strong unitary incoming endpoint.

## Unique weak crossing family and its factorization

The earlier [positive discounted physical drift proof](https://github.com/the-omega-institute/trureturing-experiments/blob/13cbbc50762629f0e28fa39dcd942c5c588d0fee/experiments/quantum-geometry/radiation-three-standing-positive-drift/README.md) covers an interval across this three-standing threshold, with discount 200. In the analytic increasing clock whose derivative in physical \(t\) is \((t/t_*)^{200}\), the generator \(A_0\) is the physical generator multiplied by \((t/t_*)^{-200}\). Its derivative is
\[
 A_0'(\tau)=\frac{(t/t_*)^{-400}}{t}\,[tH'(t)-200H(t)]
\]
and its principal quartic is the positive principal derivative just proved. The uniform lower bound is a positive multiple of the fourth power of the six-dimensional Euclidean phase radius. The anti-Wick readout of that radial quartic is exactly \(4({\cal N}+3)({\cal N}+4)\), by the three-Gamma moment identity above. The Weyl-to-anti-Wick conversion and all the actual lower-order terms give polynomial degrees at most three, and their absolute symbol values are bounded by an arbitrarily small positive multiple of the radial quartic plus a constant. Absorb these terms using positivity of the anti-Wick form. This gives the radial occupation form estimate \(A_0'(\tau)\ge cW^2-C\) on all finite vectors. The same estimate holds on each total-occupation compression since the latter commutes with \(W\). The radial anti-Wick estimate therefore yields
\[
                     A'(\tau)\ge cW^2
\]
after an affine scalar addition to \(A_0(\tau)\). This preserves the physical propagators up to the explicit scalar phase and analytic time reparametrization. The conjugated form \(W^{-1}A(\tau)W^{-1}\) is bounded and norm analytic, since the full three-mode polynomial has finitely many occupation increments of degree at most four and analytic coefficients. Consequently the lower shift \(A(\tau-i\delta)\) obeys
\(\operatorname{Im}A(\tau-i\delta)\le-c_1\delta W^2\)
for sufficiently small positive \(\delta\). These are precisely the finite-band and positivity hypotheses of the earlier coupled common-shift construction. The number of possible increments is fixed, their entries are bounded by a constant times the squared total occupation plus one, and compression to the finite total-degree subspace exhausts the common graph scales. They apply in three oscillators with \({\cal H}=\ell^2(\mathbb N_0^3)\), independently of the number of transverse boundary channels.

For clarity the convergence argument uses only these hypotheses. Compress the generator to finite total occupation, extended by zero in the exterior. At fixed positive shift the exact contraction identity bounds the retained solutions in \(L^\infty({\cal H})\cap L^2(D(W))\), and their equation bounds time derivatives in \(L^2(D(W)^*)\). Test a weak scale subsequence on finite core vectors and pass to the unique variational solution with the given source, using the usual Hilbert triple product rule. The strictly dissipative imaginary form gives uniqueness. Lower semicontinuity of the positive dissipation integral and the limiting exact norm identity then give strong convergence at each target. This also proves ordered composition of the shifted family. For real finite sections every finite matrix element has uniformly bounded target and source derivatives, because the polynomial maps a fixed finite vector into finitely supported vectors smoothly. Thus their unitary norms and scalar Arzelà–Ascoli give joint weak subsequential limits.

The uniqueness of those real weak limits follows from the same scalar analytic common-shift identity. For fixed ordered relative times and scalar pairings \(F_K(z)\) of the finite common-shift solutions, holomorphy and the uniform contraction bound for both real and sufficiently lower shifts give, for \(g\) a smooth compactly supported real-shift test,
\[
 \left|\int g(x)\big(F_K(x-i\delta)-F_K(x)\big)\,dx\right|
                   \le \delta\|g'\|_{L^1}\|\phi\|\|\psi\|.
\]
It follows by the Cauchy–Riemann equation and one integration by parts. The lower-shift limits are unique at fixed positive \(\delta\); two continuous real subsequential scalar limits therefore define identical distributions by this bound as \(\delta\downarrow0\). They agree pointwise. Thus the full sequence converges weakly uniformly in fixed matrix elements on compact ordered squares. Bounded vector-valued analytic Hardy boundary values give strong limits for almost every common real shift. Composition passes to those strong limits for almost every ordered triple, by Fubini in the common shift and two relative time differences. Continuity of the scalar pairings in the source and target for each good intermediate time extends it to all ordered endpoints at almost every intermediate time. The argument uses no two-mode-specific trace identities. Undo the scalar phase and time change to denote the physical weak family by \(V(t,s)\).

On compact strictly subcritical intervals the real finite sections converge strongly to the just-constructed common-domain unitary \(U\). For graph-domain input, variation of constants tests the difference \((P_KH(r)P_K-H(r))U(r,s)\psi\). The finite projections converge in \(D(W^2)\), and the graph image of this orbit on a compact interval is compact. Uniform graph operator bounds and finite nets give uniform convergence of the difference there, then the norm integral tends to zero. Density extends it to all inputs. The weak limit \(V(t,s)\) agrees with \(U(t,s)\) on that interval, and by scalar continuity at \(t_c\) it agrees with the proved unitary \(U(t_c,s)\) for \(s<t_c\).

Strong fixed-vector source continuity also holds for \(V(t,s)\), uniformly over ordered targets. Integrate the finite-section source derivative on a fixed finite input; the norm of its finite generator image has a uniform bound. Pass to weak limits using lower semicontinuity of the difference norm, and extend this estimate to every fixed input by approximation and contraction. For \(s<t_c<t\) in the drift neighborhood choose good intermediate times \(r_j<t_c\) approaching \(t_c\) and satisfying the almost-every-intermediate composition identity. Then \(V(t,s)=V(t,r_j)U(r_j,s)\). The incoming unitary endpoint and the strong fixed-input source continuity give
\[
             \boxed{V(t,s)=V(t,t_c)U(t_c,s),\qquad s<t_c<t.}
\]
In particular, for a fixed postcritical target, the positive squared-norm deficit operator of any precritical source is unitarily equivalent to the deficit from \(t_c\):
\[
 1-V(t,s)^*V(t,s)
       =U(t_c,s)^*(1-V(t,t_c)^*V(t,t_c))U(t_c,s).
\]
This theorem establishes the incoming endpoint and crossing factorization for the full actual three-standing polynomial. Strict postcritical trace saturation, all-intermediate composition through the later strict region, and the critical complementary-record problem require further analysis in this three-mode model.

## Replay

The replay verifies the exact quadratic Weyl commutator for all fifteen longitudinal monomials, all 3003 six-variable finite inverse-heat round trips of degree at most eight, and 625 three-oscillator radial Gamma moment cases. It then reconstructs the actual three-standing cubic and quartic coefficients in physical oscillator coordinates at \(M=a_{\rm rad}=\lambda=1\). The diagnostic omits their common positive physical normalization in the displayed cubic and quartic numbers. At three strictly subcritical readings \(X=0.0076670,0.0076676,0.0076676590\), it finds the stationary physical odd-block lift and builds the corresponding unitary two-odd-mode frame. The five transverse stationary coefficients \(x^3 Y_i\) vanish to the stated high-precision tolerance. The rotated cubic has zero \(x^3\) coefficient, and all its \(x^2\)-linear odd coefficients vanish. The even transverse pair, however, has two genuinely nonzero measured \(x^2\)-linear coefficients. At the final sample they are approximately \(-6.3877801\times10^{-6}\) and \(5.3891370\times10^{-7}\) before the common normalization. The stationary quartic deficits decrease to approximately \(9.8299\times10^{-18}\), the fixed-physical stationary derivative remains positive, and the largest eigenvalue of the five-dimensional transverse quadratic remains negative, approximately \(-6.9615\times10^{-9}\). The analytical uniform estimates follow from the prior exact critical geometry and the full energy proof. The script needs mpmath and its pinned Fourier and two-standing ordering sources, supplied by --two, --three and --endpoint when their paths differ from the sibling defaults.
