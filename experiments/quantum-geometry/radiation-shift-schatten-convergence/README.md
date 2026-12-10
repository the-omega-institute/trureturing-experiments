# Schatten convergence of the radiation lower-shift propagators

Consider the inversion-even marked ADM radiation Hamiltonian restricted to one standing scalar mode, with its free curvature oscillator, quartic Wick interaction and fixed nonzero real coupling. The analytic common-time lower shift gives a contractive variational evolution. Its real boundary value is the unique weak limit of the real hard occupation sections. The outgoing construction identifies this real family as a contraction evolution across the first repeated characteristic direction. The occupation multiplier estimate proves that every positive-duration strictly postcritical segment is compact with singular values decreasing faster than every inverse power. [Outgoing evolution](https://github.com/the-omega-institute/trureturing-experiments/issues/2492) · [Hermite boundary flux](https://github.com/the-omega-institute/trureturing-experiments/issues/2494) · [Occupation smoothing and compactness](https://github.com/the-omega-institute/trureturing-experiments/issues/2498)

We prove convergence of the strictly shifted variational propagators to the real outgoing evolution in operator norm and in every Schatten norm or quasi-norm of positive exponent. This holds for every ordered pair of times containing a positive-duration strictly postcritical interval, including a source exactly at the critical time and a source before it. The proof of the critical-source case uses the holomorphic common-shift family and the continuity of its real boundary values from the precritical-source side.

## Setting and variational scale

Use the analytic time reparameterization and scalar shift of the positive-drift construction, and fix one parity Hilbert space \({\cal H}=\ell^2(\mathbb N_0)\). Physical occupations are \(n=2k+\varepsilon\) in parity \(\varepsilon\), and \(W=1+{\cal N}\) is the diagonal operator with entries \(1+2k+\varepsilon\). Put \({\cal V}=D(W)\), with norm \(\|Wv\|\), and let \({\cal V}^*\) be its Hilbert dual with \({\cal H}\) as the central space. The inner product is antilinear in its first argument, and the corresponding form pairing agrees with that product on the central space.

The analytic generator \(A(z)\) is a bounded form map \({\cal V}\to{\cal V}^*\) for all complex \(z\) near the short real drift interval \(J\) containing the first critical time \(t_c\). The form matrix \(W^{-1}A(z)W^{-1}\) is norm holomorphic, and satisfies the Schwarz adjoint identity. Its derivative on the real interval is uniformly positive. Thus there are constants \(C,c>0\) such that, for all sufficiently small \(\delta>0\) and real \(r\in J\), the Hermitian form parts
\[
 C_\delta(r)=\operatorname{Re}A(r-i\delta),\qquad
 D_\delta(r)=\operatorname{Im}A(r-i\delta)
\]
satisfy
\[
 \|C_\delta(r)-A(r)\|_{{\cal V}\to{\cal V}^*}\le C\delta^2,
 \quad \|D_\delta(r)\|_{{\cal V}\to{\cal V}^*}\le C\delta,\quad
 D_\delta(r)\le-c\delta W^2.
\tag{1}
\]
Indeed even powers of the imaginary Taylor shift are Hermitian and odd powers are skew-Hermitian. These estimates are uniform on compact subintervals lying inside the analytic region. The actual quartic coefficients satisfy these hypotheses by the earlier energy-drift proof. [Analytic complex shift](https://github.com/the-omega-institute/trureturing-experiments/issues/2476)

Write \(U_\delta(t,s)\) for the forward solution operator of \(i u'=A(r-i\delta)u\), and \(V(t,s)\) for its real boundary value. For every Hilbert input \(\psi\) the shifted trajectory belongs to \(L^2([s,t];{\cal V})\) with weak derivative in \(L^2([s,t];{\cal V}^*)\), and is strongly continuous in \({\cal H}\). Its norm identity gives
\[
 \delta\int_s^t\|Wu_\delta(r)\|^2\,dr
        \le \frac1{2c}\|\psi\|^2,\qquad
 u_\delta(r)=U_\delta(r,s)\psi.
\tag{2}
\]
Both \(U_\delta\) and \(V\) obey the ordered contraction law. The previously established strong Hilbert convergence holds at every fixed ordered pair, including crossing pairs. The real evolution before the first threshold is unitary up to and including the critical time.

On every compact strictly postcritical interval \(I\subset J\cap(t_c,\infty)\) we will also use strong convergence of the adjoints. This follows by applying the strict-postcritical outgoing construction to the time-reversed generator \(\widetilde A(r)=-A(-r)\). Its real principal angular symbol has the same two separated simple unit roots with opposite orientation, and its time derivative has the same positive form bound. Its lower shift \(-A(-r+i\delta)\) yields the adjoint of the original shifted forward propagator by the Schwarz identity, first on finite sections and then on the variational limits. The transformed strict-interval reference selects the reversed outgoing root, exactly as in the outgoing construction. Thus \(U_\delta(t,s)^*\to V(t,s)^*\) strongly for fixed \(s<t\) in \(I\). For a precritical pair, adjoint strong convergence follows already from forward strong convergence, contractivity, and unitarity of the real limit. In fact for a unitary limit \(V\), applying weak convergence of \(U_\delta^*\) and \(\|U_\delta^*\psi\|\le\|\psi\|=\|V^*\psi\|\) forces the convergence of their norms and hence strong convergence.

## Uniform smoothing of the shifted variational solutions

The earlier occupation multiplier construction works on a compact strictly postcritical interval \(I\). In parity coordinates the Hamiltonian row of the real \(A(r)\) is of fixed width with expansion \(A_l(r,k)=\alpha_l(r)k^2+\beta_l(r)k+O(1)\). Its real angular symbol \(p(r,\theta)=\sum_l\alpha_l(r)e^{il\theta}\) has exactly two simple separated real zeros. From a positive finite trigonometric weight \(a\) with \(\int a p=0\), take a real trigonometric primitive \(f_\theta=-ap\) with positive value at the outgoing zero and negative value at the incoming zero. Let \(F\) be its half-line Toeplitz matrix and put
\[
 g_R(k)=1+\lambda\chi(k/R),\qquad
 M_R(r)=(F(r)g_R+g_R F(r))/2 .
\]
Here \(\chi\) is the bounded monotone radial profile in the compactness construction, with positive derivative on \([1,2]\), and \(\lambda>0\) is sufficiently small and fixed on \(I\). The earlier lower bound on the real commutator is
\[
 \langle v,i[A(r),M_R(r)]v\rangle
 \ge bR\|P_{[R,2R]}v\|^2-C_I\|v\|^2
\tag{3}
\]
on finite sequences, with \(b>0\) independent of \(R\ge1\). Its proof uses the principal symbol
\[
 k^2g_R' p_\theta f-2kg_R p f_\theta
\]
and a sum of three positive Toeplitz forms with uniformly bounded fixed-band errors. The positive radial term gives the lower bound at the two angular zeros, and the nonnegative angular term controls its possible negative part away from the zeros.

The observables \(M_R\) and their time derivatives are bounded uniformly on both \({\cal H}\) and \({\cal V}\). To check the latter assertion directly, the number of shifts is fixed and each entry and its time derivative is uniformly bounded in \(r,k,R\). The conjugation \(W M_R W^{-1}\) multiplies an entry at \((k,k+l)\) by \((1+2k+\varepsilon)/(1+2(k+l)+\varepsilon)\). On a fixed band within the half-line this ratio is bounded by a constant depending only on the width. The same argument for \(\dot M_R\) proves the stated uniform bound on the variational space. Their self-adjointness on \({\cal H}\) supplies the uniformly bounded dual actions on \({\cal V}^*\).

In particular \(i[A,M_R]\), understood as \(i(AM_R-M_RA)\) using the variational and dual actions, is a bounded map \({\cal V}\to{\cal V}^*\). Finite sequences are dense in \({\cal V}\), so (3) extends to it with the same constants by form continuity.

For a shifted path \(u=u_\delta\), the time-dependent observable identity is valid in its variational scale:
\[
 \frac{d}{dr}\langle u,M_Ru\rangle
   =\langle u,\partial_r M_Ru\rangle
       +\langle u,i[C_\delta,M_R]u\rangle
       +\langle u,(D_\delta M_R+M_R D_\delta)u\rangle .
\tag{4}
\]
The products involving an unbounded form mean the form pairing with \(M_R\) acting on the appropriate argument. To justify (4), project \(u,u'\) to finite occupations and apply the ordinary product rule to the projected vectors and observables. The projections converge strongly on \({\cal V}\) and its dual, and the projected vectors and derivatives converge in their respective time \(L^2\) spaces. Since \(M_R\) is uniformly bounded on the scale spaces, the derivative pairings converge in \(L^1\) by Cauchy-Schwarz. The scalar expectations converge at each endpoint in the central Hilbert space. This gives the integrated identity and hence its almost-everywhere derivative. Substituting \(u'=-i C_\delta u+D_\delta u\) gives exactly (4), with the sign \(i[C_\delta,M_R]\) in the antilinear-first convention.

By (1) and the uniform multiplier bounds,
\[
 \begin{split}
 |\langle u,i[C_\delta-A,M_R]u\rangle|
       &\le C_I\delta^2\|Wu\|^2,\\
 |\langle u,(D_\delta M_R+M_R D_\delta)u\rangle|
       &\le C_I\delta\|Wu\|^2 .
 \end{split}
\tag{5}
\]
For example the two dissipative pairings are bounded separately by
\(\|D_\delta\|_{{\cal V}\to{\cal V}^*}\|u\|_{\cal V}\|M_R u\|_{\cal V}\). Thus the time integrals of both errors are uniformly bounded by \(C_I\|\psi\|^2\) by (2). The endpoint expectation differences on the left of (4), and the integral of \(\partial_rM_R\), have the same type of bound by contractivity. Combining (3)–(5) gives
\[
 bR\int_s^t\|P_{[R,2R]}U_\delta(r,s)\psi\|^2dr
       \le C_I\|\psi\|^2
\tag{6}
\]
for \(s<t\) in \(I\). All terms have been evaluated in the variational space, including at arbitrarily large occupations. This uses the strong dissipative form estimate for the lower shift.

Summing the dyadic shells gives
\[
 \int_s^t\|P_{\ge R}U_\delta(r,s)\psi\|^2dr
       \le C_I'R^{-1}\|\psi\|^2
\tag{7}
\]
uniformly in the shift and source. The real \(V\) has the same estimate from the compactness theorem, or by passing to the already established pointwise strong real boundary limit in (7).

## Operator norm convergence on strict intervals

Fix \(s<t\) strictly postcritical. Ordered composition for either family \(Q_\delta=U_\delta\) or \(Q_0=V\) gives
\[
 Q_\delta(t,s)=\frac1{t-s}\int_s^t
                        Q_\delta(t,r)Q_\delta(r,s)\,dr
\]
on each vector. Insert \(P_{<R}\), the projection onto the first \(R\) parity indices, between the factors. The difference in operator norm is bounded by
\[
 (t-s)^{-1}\sup_{\|\psi\|\le1}\int_s^t
        \|P_{\ge R}Q_\delta(r,s)\psi\|\,dr
 \le C_{I,s,t}R^{-1/2}
\tag{8}
\]
by (7) and Cauchy-Schwarz. This estimate is simultaneous in the shifted and real families.

For fixed \(R\) and \(r\in(s,t)\), the finite-middle-factor integrand converges in operator norm. In detail \(U_\delta(t,r)P_{<R}\to V(t,r)P_{<R}\) in norm by the strong convergence on the finite-dimensional range. Similarly \(P_{<R}U_\delta(r,s)\to P_{<R}V(r,s)\) in norm by adjoint strong convergence for strict pairs. All these factors have norm at most one. Thus their products converge in norm for each \(r\). Their integrals converge in norm by dominated convergence, using the continuity of the finite-middle integrands described next. Together with (8), taking \(\delta\downarrow0\) and then \(R\to\infty\) proves
\[
 \lim_{\delta\downarrow0}\|U_\delta(t,s)-V(t,s)\|=0
 \qquad(t_c<s<t).
\tag{9}
\]

## Uniform singular-value estimates

Both factors with a finite occupation projection admit operator-norm Lipschitz bounds in the middle time, uniformly in the lower shift. The actual analytic row and column matrices satisfy
\[
 \|P_{<R}A(r-i\delta)\|+\|A(r-i\delta)P_{<R}\|
     \le C_I(1+R)^2 .
\tag{10}
\]
The matrix entries have uniform quadratic growth, and each row and column has at most the fixed number of nonzero positions. The target estimate for \(P_{<R}Q_\delta(r,s)\) follows by integrating the finite-coordinate equation against fixed Hilbert input and output tests. The source estimate for \(Q_\delta(t,r)P_{<R}\) follows by integrating the source derivative on finite sections, \(iQ_{\delta,K}(t,r)A_K(r-i\delta)\), and using their contraction bounds and (10). For shifted evolution the finite sections converge strongly on fixed inputs, so the estimate passes to the limit. For the real weak cutoff limit use weak lower semicontinuity of the Hilbert norm. It follows that
\[
 \|Q_\delta(t,r)P_{<R}Q_\delta(r,s)
      -Q_\delta(t,r')P_{<R}Q_\delta(r',s)\|
       \le C_I'(1+R)^2|r-r'|,
\tag{11}
\]
for \(\delta\ge0\), on the ordered time interval.

A uniform time partition of mesh at most \(R^{-5/2}\) now approximates the finite-middle integral in operator norm with error \(O(R^{-1/2})\). The resulting sum has rank \(O_{s,t}(R^{7/2})\), since each summand has rank at most \(R\). Together with (8) this proves compactness of \(Q_\delta(t,s)\) and the uniform singular bound
\[
 s_j(Q_\delta(t,s))\le C_{I,s,t}j^{-1/7} .
\tag{12}
\]
For each fixed integer \(m\), split \([s,t]\) into \(m\) positive-duration segments and use the product singular-value inequality. It follows that
\[
 s_{m(j-1)+1}(Q_\delta(t,s))\le C_{I,s,t,m} j^{-m/7} ,
\tag{13}
\]
uniformly in sufficiently small \(\delta\ge0\). Thus for any \(N>0\) there is \(C_N\) with \(s_j(Q_\delta(t,s))\le C_N j^{-N}\). The same uniform estimates hold for ordered pairs crossing the first threshold whenever a fixed strictly postcritical suffix is available, by composition and contractivity of the earlier factor.

Combining (9) with (13) gives convergence in every Schatten class on strict intervals. Indeed
\(s_{2j-1}(U_\delta-V)\le s_j(U_\delta)+s_j(V)\), and each fixed singular value of the difference tends to zero by (9). For \(p>0\) choose \(N\) with \(Np>1\). The uniform bound just proved gives a summable majorant of \(s_j(U_\delta-V)^p\), so
\[
 \sum_j s_j(U_\delta(t,s)-V(t,s))^p\longrightarrow0 .
\tag{14}
\]
The argument applies to the Schatten quasi-norm for \(0<p<1\) in the same manner.

## The critical source and one-sided analytic boundary continuity

The critical-source pair \(s=t_c<t\) requires control of the initial time of the shifted family as well as its strictly postcritical suffix. We establish this without assuming strong convergence of the adjoints at the critical time.

Fix \(t>t_c\). Choose \(r_0\in(t_c,t)\) and a small lower half-disk of complex shifts
\(\Omega=\{z:|z|<h,\ \operatorname{Im}z<0\}\).
Take \(h>0\) so that the shifted real endpoints \(r_0+x,t+x\), \(|x|<h\), lie in a single compact strictly postcritical interval, with uniform positive duration. The analytic coefficients and positive-drift bound persist for the common lower shifts in this disk within the original drift neighborhood. At the endpoints of a smaller crossing interval one can take the surrounding analytic margin used in the original complex-shift construction.

Let \({\cal F}(z)\) denote the variational solution operator from relative time \(t_c\) to \(t\) with generator \(A(r+z)\). For \(z=x-i\delta\) it equals \(U_\delta(t+x,t_c+x)\). The ordered factorization at relative time \(r_0\), (13) uniformly on its suffix, and contraction of the earlier factor show that \({\cal F}(z)\) is uniformly bounded in the Hilbert–Schmidt space \({\cal S}_2\) on \(\Omega\). The constants in (6)–(13) can be chosen uniformly for these shifted real endpoints, since the strict interval and suffix duration are fixed. Thus the entire lower half-disk has this uniform bound.

The common-shift construction gave scalar matrix-element holomorphy. For every dual Hilbert–Schmidt test \(L\), the function
\(\operatorname{tr}(L^*{\cal F}(z))\) is holomorphic by uniform approximation with finite-rank tests, using the uniform Hilbert–Schmidt bound. Weak holomorphy in the Hilbert–Schmidt space and its local norm bound imply norm holomorphy there. For example take scalar Cauchy integrals on a small closed interior circle and use the uniformly bounded linear dual evaluations to define Hilbert–Schmidt Cauchy coefficients. Their norms obey the usual geometric Cauchy bounds, so they yield a norm-convergent power series with the correct scalar evaluations. This gives the required norm-holomorphic Hilbert–Schmidt family directly.

At every real \(x\) in the half-disk's diameter the scalar boundary values of this family are those of \(V(t+x,t_c+x)\), including for Hilbert–Schmidt dual evaluations. Indeed (13) with a strict suffix, or weak compactness and the uniform Hilbert–Schmidt bound, puts this real operator in \({\cal S}_2\) uniformly. Pointwise weak Hilbert matrix-element convergence and approximation of the dual test by finite-rank operators then give the same scalar boundary for every Hilbert–Schmidt dual test.

As \(x\uparrow0\) from the negative side these real boundary operators converge in Hilbert–Schmidt norm to
\[
 {\cal F}_0=V(t,t_c).
\tag{15}
\]
To see this, use ordered composition and the unitary precritical prefix:
\[
 V(t+x,t_c+x)=V(t+x,r_0)V(r_0,t_c)V(t_c,t_c+x)
 \qquad (x<0\text{ small}).
\]
The fixed middle factor \(V(r_0,t_c)\) is Hilbert–Schmidt by the compactness theorem and composition. The left factor converges strongly to \(V(t,r_0)\) by the real strong target continuity, and its norm is bounded. The right factor is unitary and tends strongly to the identity as \(x\uparrow0\). Its adjoint also tends strongly to the identity. Multiplying a fixed Hilbert–Schmidt operator on the left by a uniformly bounded strongly convergent sequence, or on the right by one whose adjoints converge strongly, preserves Hilbert–Schmidt convergence. This follows by finite-rank approximation of that fixed operator. The displayed factorization therefore proves (15).

We now use an elementary bounded analytic boundary estimate. Fix a sufficiently small \(0<a<h/2\) so that the real boundary difference in (15) has Hilbert–Schmidt norm at most \(\epsilon\) for \(-a<x<0\). For every dual test \(L\) of Hilbert–Schmidt norm at most one, the scalar holomorphic function
\[
 f_L(z)=\operatorname{tr}\big(L^*({\cal F}(z)-{\cal F}_0)\big)
\]
has modulus bounded by a common constant \(M\) throughout \(\Omega\), and boundary modulus at most \(\epsilon\) on \((-a,0)\). The scalar two-constants estimate gives
\[
 |f_L(-i\delta)|\le M^{1-\omega_\delta}\epsilon^{\omega_\delta},
\tag{16}
\]
where \(\omega_\delta\) is the harmonic measure in the lower half-disk of the boundary segment \((-a,0)\), evaluated at \(-i\delta\). This estimate follows by applying the harmonic measure inequality to the subharmonic logarithm of the modulus. Bounded analytic functions have the required almost-everywhere Hardy boundary values. Equivalently, apply the Poisson representation on a conformally mapped disk to the bounded subharmonic regularization \(\log(|f_L|^2+\eta)^{1/2}\), then let \(\eta\downarrow0\). The real boundary values of every \(f_L\) are already identified above.

For the full lower half-plane the same boundary segment has harmonic measure at \(-i\delta\) equal to \(\pi^{-1}\arctan(a/\delta)\), tending to \(1/2\). Its harmonic extension is nonnegative and, on the semicircular arc of radius \(h\), is at most \(C|\operatorname{Im}z|\), because the segment is separated from the arc by at least \(h/2\). The maximum principle thus bounds the difference of the full half-plane measure and the half-disk measure between zero and \(C|\operatorname{Im}z|\). Hence \(\omega_\delta\to1/2\).

All constants in (16) are independent of the unit Hilbert–Schmidt dual test. Taking their supremum, then the upper limit as \(\delta\downarrow0\), and finally \(\epsilon\downarrow0\), proves
\[
 \|U_\delta(t,t_c)-V(t,t_c)\|_{{\cal S}_2}\longrightarrow0 .
\tag{17}
\]
This establishes operator-norm convergence at the exact critical source even when the strict-postcritical domain estimates deteriorate as the source approaches the threshold.

For a strictly precritical source \(s<t_c\), factor through \(t_c\). The earlier shifted prefix converges strongly to its known unitary real limit, with strong convergence of its adjoints as well. Equation (17), Hilbert–Schmidt compact-factor convergence for multiplication on the right, and contractivity imply
\[
 \|U_\delta(t,s)-V(t,s)\|_{{\cal S}_2}\longrightarrow0
 \qquad (s\le t_c<t).
\tag{18}
\]
The uniform singular-value estimates for crossing pairs follow from the strict suffix as in (13). Operator-norm convergence from (17)–(18) and the same summability argument as in (14) yield convergence in every Schatten class of positive exponent for all these pairs.

The argument applies to both parity sectors, hence to their Hilbert direct sum. Its time and scalar phase are those of the complex-shift construction. Returning to the real physical conformal time and removing the real scalar phase keeps the stated properties of the real evolution and its specified analytically shifted approximants. The real finite hard occupation propagators remain unitary on their retained spaces, whereas the outgoing limit on a crossing interval has strict norm loss. The operator-norm and Schatten convergence shown here concern the lower-shift variational evolution after the occupation limit at each fixed positive shift.

## Finite weighted-form replay

Run the accompanying script with NumPy, SciPy and mpmath, passing the four earlier coefficient and multiplier scripts with the named arguments when their directories differ. The replay verifies their SHA256 digests. At conformal times 0.3317 and 0.3320 it uses the actual analytically continued radiation coefficients, the reparameterization constant 600 and scalar derivative addition \(10^7\), and the squared Fejér weight of the earlier compactness calculation. It tests both parity sectors, retained sizes 64 and 128, radial radii 8, 32 and 128, and lower shifts \(10^{-6},10^{-7},10^{-8}\).

The calculation verifies the positive sign of the normalized dissipative matrix, the bounded weighted multiplier \(WM_RW^{-1}\), and the two normalized form errors in (5) after division by their respective powers of the shift. For each instance it also evaluates the observable derivative directly with \(u'=-iA(r-i\delta)u\), and compares it with the commutator and anticommutator expression at the same fixed time. The observed normalized errors remain bounded as the shift decreases. These tests concern finite weighted forms for the actual radiation coefficient data. Equations (6)–(18) establish the operator-limit claims analytically.
