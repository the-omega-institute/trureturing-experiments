# Temporal compactness and saturation of coupled radiation boundary traces

Consider the actual two-standing-mode radiation generator with the positive-drift analytic time, on a compact interval strictly in its first postcritical region. The transverse action and its strengthened dilation estimate give uniform second moments of the normalized lower-shift dissipation vectors and an ordinary radial derivative bound on every compact scaled radial shell. We prove tightness in time frequency after the outgoing chirp, transverse oscillator diagonalization and logarithmic phase are removed. This identifies the full positive time dissipation measure with the sum of squared moving outgoing trace amplitudes.

The estimates are first made for fixed initial data in the total-occupation graph. Density then extends the conclusion to each fixed Hilbert input, including an earlier source. All assertions concern compact strictly postcritical time interiors and both spatial ends.

## Previous estimates and notation

Use the fixed physical canonical coordinates \(Z=(U,x,\xi)\), where \(U=(q_1,\xi_1)\) and \(x=q_2\). Let \(A(t)=a(t,Z)^w\) be the real analytic polynomial generator, with quartic principal part \(p\). Its outgoing pure second-mode root \(y(t)\) is simple, with
\[
 g(t)=p_\xi(t,0,1,y)>0,\qquad d(t)=p_t(t,0,1,y)>0,\qquad
 w(t)=(1+y^2)/2,\qquad \kappa(t)=d/g,\qquad y'=-\kappa.
\]
The derivatives of \(p\) here hold the physical canonical coordinates fixed. On a compact strict interval all these functions are smooth and \(g,d,w\) have positive lower bounds. Write
\[
 \eta=\xi-y(t)x,\quad
 S=1+|U|^2+\eta^2,\quad T=x\eta,\quad W=1+N_1+N_2.
\]
The corresponding Weyl actions of \(S,T\) are the positive adapted oscillator and the symmetric outgoing dilation. Choose an initial time \(s\) in the strict interval and a fixed \(\psi\in D(W)\). Let \(u_\delta(t)=U_\delta(t,s)\psi\) and \(v_\delta=\sqrt\delta W u_\delta\), with shifted generator \(C_\delta-i\delta D_\delta\). The real path \(u=V(t,s)\psi\) is the strong \(L^2_t\mathcal H\) limit of \(u_\delta\). The previous second moment and Hardy-dilation estimates give
\[
 \begin{split}
 \sup_t(\|S^w u_\delta\|^2+\|T^w u_\delta\|^2)
  +\int (\|S^w v_\delta\|^2+\|T^w v_\delta\|^2)\,dt
       &\le C_I\|W\psi\|^2,\\
 \int\|v_\delta\|^2dt&\le C_I\|\psi\|^2 .
 \end{split} \tag{1}
\]
Here and below constants may depend on the compact interval and fixed source. The operator \(D_\delta\) is uniformly positive as a weighted form, and \(C_\delta-A\) has order-four symbol seminorms \(O(\delta^2)\). The positive radial dissipation theorem and angular concentration also give
\[
 \|(W^{-1}D_\delta W^{-1}-d/w^2)v_\delta\|_{L^2_t\mathcal H}\to0 .
 \tag{2}
\]
Indeed the normalized real damping symbol has degree-zero principal value \(d/w^2\) on the pure outgoing directions, the normalized lower terms are compact, and the squared-action angular statement gives (2). The difference between \(D_\delta\) and \(A'\) after normalization is \(O(\delta^2)\).

The scalar total position measure has exponential radial law in \(r=\delta x^2\), with no mass at zero or infinity. With temporal marginal \(\mu=-\partial_t\|u\|^2\), the law summed over the two ends is
\[
 \frac{2d(t)}{w(t)^2}\|v_\delta(t,x,\cdot)\|_\perp^2\,dx\,dt
 \longrightarrow \kappa(t)e^{-\kappa(t)r}\,dr\,d\mu(t).
 \tag{3}
\]
The transverse projections \(\Pi_n(t)\) diagonalize the negative outgoing mixed quadratic. Their normalized measures are tight in the index by (1). We use the previously established moving trace distributions \(B_{n,\sigma}\), with sign convention specified again below. All limits here and in the proof are on compact time supports strictly after the fixed source.

## A uniform unscaled radial shell estimate

Choose a smooth real bounded function \(m_L(x)\), increasing in \(|x|/L\), with derivative supported on \(L/2\le |x|\le4L\) and \(\operatorname{sgn}(x)m_L'(x)\ge c/L\) on \(L\le |x|\le2L\), for \(L\ge1\). All such multipliers and their weighted scale actions \(Wm_LW^{-1}\) are uniformly bounded by the oscillator commutation formulas. At fixed time use the outgoing chirp so that the momentum letter is \(\eta\). The first Weyl commutator term of \(i[A,m_L]\) has symbol \(a_\xi m_L'\). The pure quartic contribution starts with \(g x^3 m_L'\), which is nonnegative and at least \(cL^2\) on the shell. Its other possible monomials have the form \(m_L'\) times \(x^2\eta,x\eta^2,\eta^3,xU^2,\eta U^2\), with bounded coefficients and transverse polynomial factors of the indicated degrees. The lower polynomial terms give lower powers. The potentially large first-order mixed form \(x^2m_L'\eta\) is estimated by Cauchy-Schwarz with the leading multiplication weight. Indeed \(|x^2m_L'|^2\le C\,g x^3m_L'\) since \(|x m_L'|\le C\). Its symmetrized expectation is bounded in magnitude by any fixed small fraction of \(\langle u,g x^3m_L'u\rangle\) plus \(C\|\eta u\|^2\). The terms \(x\eta^2m_L'\) and \(xU^2m_L'\) have bounded longitudinal multiplier. Their forms are bounded by \(C\|S^w u\|^2\), using symmetric ordering and bounded derivative factors. For \(\eta^3m_L'\) and \(\eta U^2m_L'\) pair at most second derivatives on one argument with first derivatives on the other. All these normal polynomial norms are bounded by \(C\|S^w u\|\) in the chirped chart. Derivatives of the multiplier in the reorderings are uniformly bounded. The third Moyal contraction involves \(\partial_\xi^3 a\) of degree at most one and \(m_L'''\); its terms are likewise bounded by the same form. The full real symbol therefore gives
\[
 i[A,m_L]\ \ge\ cL^2{\bf1}_{L\le |x|\le2L}-C(S^w)^2
 \tag{4}
\]
as a quadratic form on the Schwartz core, uniformly in \(L\). The elementary form estimates used here follow by moving one or two longitudinal derivatives through a bounded multiplier, with transverse polynomial actions commuting with the longitudinal multiplier, and the ordinary quadratic oscillator estimate for each normal polynomial of degree at most two.

The expectation identity for \(m_L\) follows in the shifted scale and the errors from \(C_\delta-A\) and \(-\delta D_\delta\) are bounded in absolute time integral by \(C\int\delta\|Wu_\delta\|^2\) uniformly in \(L\). Indeed both the multiplier and its weighted conjugation are uniformly bounded, and the shifted forms have sizes \(O(\delta^2)\) and \(O(\delta)\) in the \(W\) scale. Combining (1), (4) and the bounded endpoint expectations gives
\[
 \int L^2\|{\bf1}_{L\le |x|\le2L}u_\delta\|^2dt\le C\|W\psi\|^2 .
\]
Sum over dyadic \(L\ge1\) with weights \(L^{-\varepsilon}\) to obtain, for each \(0<\varepsilon<1\),
\[
 \int\|\langle x\rangle^{1-\varepsilon/2}u_\delta\|^2dt\le
                        C_\varepsilon\|W\psi\|^2 .
 \tag{5}
\]
This is a time-integrated spatial weight. In particular the strong unweighted bulk convergence implies strong convergence with every smaller power of the spatial weight, by splitting at a fixed position radius and using the uniform weighted bound on its complement.

## Fixed-channel compactified transport

We use the radial coordinate \(\ell=x^{-2}/2>0\) on one end, first taking \(x>0\). The other end is obtained by reflection, which only changes the sign of the coefficients with an odd number of longitudinal letters after chirp. Every argument applies to both. Remove the quadratic outgoing phase and use the longitudinal unitary half-density:
\[
 u(t,x)=e^{iy(t)x^2/2}x^{-3/2}\widetilde u(t,\ell).
\]
The compensated real expression for \(\widetilde u\) includes \(+y'(t)x^2/2\) from the time derivative. Its highest longitudinal transport terms are
\[
 g(x^3D_x-\tfrac32 ix^2)+x^2L(t)^w,\qquad
 L=B_o+c_2+y'/2,
\]
where \(B_o\) is the strictly negative transverse quadratic and \(c_2\) the scalar longitudinal quadratic coefficient. Under the half-density these become \(ig\partial_\ell+L/(2\ell)\). Choose the smooth transverse Williamson unitary \(T_o(t)\) such that \(T_o^* L^w T_o\) is the diagonal operator \(\Lambda(t)\) in the fixed product Hermite basis, with real eigenvalues \(\lambda_n(t)\). The quadratic chirp and dilation construction gives this smooth choice on the compact interval. Its time derivative connection is a transverse quadratic, with bounded coefficients. Define
\[
 E(t,\ell)=\exp\big(i\Lambda(t)\log\ell/(2g(t))\big),\qquad
 b_\delta(t,\ell)=E(t,\ell)^* T_o(t)^*\widetilde u_\delta(t,\ell)
\]
on the end. The factor \(E\) removes \(L/(2\ell)\) exactly. Reparameterize real time by \(\tau=\int^t g(v)\,dv\); this is a smooth increasing change with all relevant derivatives bounded on \(I\). Then the leading compensated real generator in the radial chart is \(i\partial_\ell\), independent of time. This is only a real time reparameterization of the already shifted trajectory.

Write \(b_{\delta,n}\) for its fixed transverse Hermite component. On every finite set of channel indices, (1) gives the uniform bounds
\[
 \int\left(\|b_{\delta,n}\|^2+
       \|\ell D_\ell b_{\delta,n}\|^2+
       \|\ell^3 D_\ell^2 b_{\delta,n}\|^2\right)d\tau\le C .
 \tag{6}
\]
Here the radial norms may be restricted to \(0<\ell<a_0\) for a fixed sufficiently small \(a_0\). To verify these estimates, the operator \(T^w\) becomes \(i(2\ell\partial_\ell+1)-\Lambda/g\). On the chosen finite channels the scalar shift is bounded. The outgoing momentum \(\eta\) becomes
\(i(2\ell)^{3/2}\partial_\ell+(3i/2)(2\ell)^{1/2}-\lambda_n(2\ell)^{1/2}/g\)
on channel \(n\). Its square has leading second derivative of size \(\ell^3\) and lower terms of size \(\ell^2\partial_\ell\) and \(\ell\). Hence the \(\eta^2\) and dilation bounds in (1) imply (6), with uniform constants for fixed \(n\). The unitary transverse changes preserve finite mode norms. The bulk convergence of \(b_{\delta,n}\) is strong in time-integrated radial \(L^2\), since the changes of Hilbert coordinates depend on \(t,\ell\) but are independent of \(\delta\). By (5) it is also strong in the weaker weighted space with squared norm weight \(\ell^{-1/2}\) on \(0<\ell<a_0\). Indeed choose \(\varepsilon<1\) in (5). Its squared weight is proportional to \(\ell^{-1+\varepsilon/2}\), strictly stronger than \(\ell^{-1/2}\). Splitting at a fixed small \(\ell\) and then shrinking it proves the weighted strong convergence. All fixed powers of \(|\log\ell|\) are smaller than this weight near zero.

For clarity we list the actual remainder powers in this coordinate. The pure longitudinal terms after the outgoing shear are scalar Weyl monomials \(x^2\eta^2,x\eta^3,\eta^4,x\eta,\eta^2,\eta\), and scalar potentials. The \(x\)-linear potential can be retained with the cubic below. The pure longitudinal derivative monomials remain diagonal in the chosen transverse basis, since \(E\) contributes only its diagonal logarithmic derivative. For derivative orders \(b=2,3,4\) their highest radial differential coefficients are respectively proportional to \(\ell^2,\ell^4,\ell^6\). All lower derivatives from composition have corresponding powers reduced by one power of \(\ell\) per derivative removed. The coefficients are smooth in time, including their time derivatives, and have no logarithmic phases. Set \(a_0=1,a_1=\ell,a_2=\ell^3\) in this paragraph. The diagonal derivative remainder on each finite channel has a formally symmetric derivative form
\[
 R_{nn}^{\rm diag}=\sum_{j,k=0}^2 D_\ell^j c_{jk}(t,\ell)D_\ell^k,
 \qquad
 \left|\frac{c_{jk}}{a_j a_k}\right|
       +\left|\partial_t\frac{c_{jk}}{a_j a_k}\right|\le C_n .
 \tag{7}
\]
To verify the form statement, integrate by parts one derivative in the order-two term, one or two in the order-three term, and two in the order-four term. The resulting leading form weights are \(\ell^2,\ell^4,\ell^6\), which are precisely \(a_1^2,a_1a_2,a_2^2\). Derivatives on those coefficients decrease one power of \(\ell\) and one differential order, which satisfy the same or stricter remaining weight bounds. The diagonal Weyl expression is real symmetric, including the conjugation by \(\ell^{i\lambda_n/(2g)}\), so the coefficients may be chosen formally Hermitian. Lower scalar quadratic and linear derivative terms satisfy (7) directly. Any time-dependent coefficient here has bounded time derivative, since its diagonal phase occurs only as \(\lambda_n/g\) and radial powers of \(\ell\). The logarithm from the temporal derivative of that phase is a separate potential.

The remaining actual expressions couple only finitely many neighboring indices, with difference at most four. The conjugation by \(T_o\) preserves the polynomial degree, and \(E\) multiplies each matrix coefficient by a unit-modulus logarithmic phase. The moving transverse connection is degree two, and the logarithmic phase derivative is a diagonal potential of size \(O_n(1+|\log\ell|)\). The mixed term \(x\eta C(U)\) becomes first order in the radial variable with coefficient \(O_n(\ell)\) and bounded lower potential. The term \(\eta^2 D(U)\) has second-order coefficient \(O_n(\ell^3)\), first-order coefficient \(O_n(\ell^2)\), and potential \(O_n(\ell)\). Its derivative forms are consequently controlled by the two factors \(\ell^{3/2}D_\ell\) and lower factors of \(\ell^{1/2}\) times the vector. The term \(\eta S(U)\) is first order with coefficient \(O_n(\ell^{3/2})\) and lower potential \(O_n(\ell^{1/2})\). These powers follow directly from the momentum formula above, with logarithmic phase coefficient derivatives costing one inverse power of \(\ell\). The cubic term \(xR(U)\), including its scalar term, has potential \(O_n(\ell^{-1/2})\). The pure transverse quartic and quadratic are bounded matrices on these finite neighboring indices. No transverse operator of higher degree occurs. Thus, in addition to (7), the remaining projected real expression consists of
\[
 \begin{array}{c|c}
 \text{order in }D_\ell & \text{bound on its coefficients or corresponding forms}\\
 2& \ell^{3/2}D_\ell\ \text{on both arguments, with lower bounded terms}\\
 1& O_n(\ell)D_\ell,\quad O_n(\ell^{3/2})D_\ell\\
 0& O_n(1+\ell^{-1/2}+|\log\ell|).
 \end{array} \tag{8}
\]
All these statements follow for each fixed finite set of indices including its finitely many neighbors. The cubic is left in (8) and requires no asymptotic approximation of its transverse action.

## Temporal high-frequency estimate

Take a smooth real time cutoff \(\theta\) supported in the strict interior, now viewed in \(\tau\), and a smooth radial cutoff \(\chi_a(\ell)\), equal to one for \(0<\ell<a\) and zero for \(\ell>2a\), with \(0<a<a_0/2\). Use \(f_{\delta,n}=\theta\chi_a b_{\delta,n}\), extended by zero in real time outside the compact interval. The norm bounds (6) hold for \(f_{\delta,n}\) uniformly for \(0<a<a_0/2\), since \(\ell\chi_a'\), \(\ell^3\chi_a''\), and \(\ell^2\chi_a'\) are bounded. The weighted bulk convergence established above also holds for \(f_{\delta,n}\).

Let \(P_M\) be a real even smooth time Fourier multiplier with symbol \(p(\omega/M)\), where \(0\le p\le1\), \(p=1\) near zero and \(p=0\) for large argument. Put \(Q_M=1-P_M\). These operators are bounded self-adjoint contractions on time \(L^2\), and commute with every radial multiplier and derivative. We use the elementary commutator bound
\[
 \|[Q_M,c]z\|_{L^2}\le C M^{-1}\operatorname{Lip}_t(c)\|z\|_{L^2}
 \tag{9}
\]
for a scalar time-dependent coefficient with bounded derivative, uniformly also for a family depending on \(\ell\). This follows from the convolution kernel \(M\widehat p(Mt)\) and its finite absolute first moment, using the difference \(c(t')-c(t)\). All time coefficients needed in (7) and the positive damping coefficient may be extended smoothly outside the original compact interval with these bounds and positive damping. On its support the multiplied equation is unchanged.

Set \(q_\delta=Q_M f_{\delta,n}\). We integrate the imaginary energy pairing of its filtered equation over the entire time line and the radial half-line. The time-derivative pairing integrates to zero, since it is the derivative of the ordinary Hilbert norm and all functions are convolutions of compact-time functions. The principal \(i\partial_\ell\) term commutes with the time filter and has real quadratic form. This last fact holds at each fixed positive shift with the available graph regularity. In fact the original \(u_\delta\in L^2D(W^2)\), \(u_\delta'\in L^2\mathcal H\) at fixed \(\delta\), so finite channel profiles have square-integrable ordinary radial derivative and trace zero at \(\ell=0\): the derivative is given by the leading \(x^3 D_x\) action and lower polynomial actions of degree at most four, and the \(x^4\) bound forces the trace to vanish. The other radial end is zero by \(\chi_a\). The time derivative of the transformed profile at fixed positive shift is also in \(L^2\) after the spacetime cutoff. The physical derivative belongs to \(L^2\mathcal H\), the quadratic chirp and transverse Williamson derivative terms act by quadratic polynomials, and the fixed-index derivative of \(E\) contributes \(\log\ell\) times a bounded scalar. The last multiplier on the fixed end is controlled by the physical \(x^2\) weight. The transformed fixed-index profile therefore has the ordinary time derivative in \(L^2\). Temporal convolution preserves both this regularity and the closed zero radial trace condition at fixed \(\delta\). The diagonal form calculation can also be made with a cutoff vanishing for \(0<\ell<\ell_1\), then sent to zero there. Its derivatives of order \(j\) are \(O(\ell_1^{-j})\) on the transition shell. The weighted first and second derivative forms in (7) converge by (6), since multiplying these cutoff errors by \(\ell\) or \(\ell^3\) gives bounded coefficients times vanishing weighted tails. The leading first-order transport converges in its ordinary \(H^1\) graph by the zero trace and the standard one-dimensional cutoff approximation in \(H^1_0\). The diagonal real remainder (7) similarly has real integrated form. Its commutator contribution after filtering has magnitude at most \(C_n/M\) by (9) and (6), commuting each time filter with the radial derivatives and weights \(a_j\).

We estimate all remaining offdiagonal forms of (8) by transferring one \(Q_M\) to the test. Thus that test is \(Q_M^2 f_{\delta,n}\). Its unweighted and \(\ell^{-1/2}\)-weighted squared norms tend to zero as \(M\to\infty\), after taking the upper limit as \(\delta\to0\), by the strong weighted bulk convergence and the ordinary time Fourier convergence of \(Q_M\) to zero. First-order mixed terms pair this test without a radial derivative against the finite neighboring \(\ell D_\ell f_{\delta,m}\), bounded by (6). Pure potentials, including the cubic and logarithmic connection, pair the two vectors with squared weight at most \(C(1+\ell^{-1/2})\), using the same stronger weighted convergence for the test. Their integrated pairings tend to zero. For the second-order terms in (8) integrate by parts once in the radial variable. On \(0<\ell<2a\) each leading derivative factor \(\ell^{3/2}D_\ell\) is bounded by \(\sqrt{2a}\) times the \(\ell D_\ell\) factor in (6). The lower factors give the same or smaller estimates. The total absolute contribution of these terms is at most \(C_n a\), uniformly in \(M,\delta\). There is no commutator estimate in time needed for this part.

The time cutoff generates a bounded source proportional to \(\theta' b_{\delta,n}\), whose filtered pairing tends to zero by unweighted bulk convergence. The radial cutoff commutators of the full real polynomial are differential operators of order at most three, supported in the fixed positive radial annulus \(a\le\ell\le2a\). Their coefficients and finitely many derivatives are bounded for fixed \(a\), and their transverse entries have finite bandwidth. On this annulus (6) gives an ordinary \(H^2_\ell\) bound. Strong bulk \(L^2\) convergence and interpolation give strong local \(L^2_\tau H^1_\ell\) convergence on every slightly larger compact annulus. Pair a commutator of order at most three with at most two radial derivatives on its input and one derivative on the \(Q_M^2 f_{\delta,n}\) test. The former norms are bounded and the latter tend to zero by this local strong \(H^1\) convergence. Here \(a\) is held fixed as \(M\to\infty\). These estimates include all radial and time localization sources.

It remains to justify the damping pairing and the shifted real error. This can be done before expanding the high-order differential damping in the radial chart. Reconstruct the physical test vector \(z_\delta\) from the finite-channel vector \(\theta\chi_a Q_M^2 f_{\delta,n}\) by the inverse time-dependent logarithmic, transverse and longitudinal unitaries and its selected spatial end. The reconstructed vector has
\[
 \|\sqrt\delta W z_\delta\|_{L^2_t}\le C_{a,n},\qquad
 \|\sqrt\delta(W-w(t)x^2)z_\delta\|_{L^2_t}\to0 .
 \tag{10}
\]
Indeed the exact physical weight in the outgoing chirp is
\(W=w x^2+y T^w+(\eta^2+|U|^2)^w/2\).
The terms after \(w x^2\) are bounded on the reconstructed test by (6), because the time filter commutes with the radial weights and derivatives, and the fixed transverse index and bounded changes give the transverse estimate. Multiplication by \(\sqrt\delta\) makes this contribution vanish. The leading \(\sqrt\delta x^2\) norm is bounded by its radial multiplication norm on \(b_\delta\), since the time filter commutes with \(x^2=1/(2\ell)\) and the cutoffs are bounded. This leading norm is bounded from (1) and the same \(W-wx^2\) relation applied to \(u_\delta\). That relation also gives
\(\sqrt\delta(W-wx^2)u_\delta\to0\) in \(L^2_t\). These bounds hold at fixed \(a,n,M\), and the leading normalized bound is uniform in \(M\).

By (2) and (10),
\[
 \delta\int\langle z_\delta,D_\delta u_\delta\rangle dt
      =\delta\int d(t)\langle x^2z_\delta,x^2u_\delta\rangle dt+o(1).
\]
This follows by expressing the left side as the inner product of \(\sqrt\delta W z_\delta\) with \(W^{-1}D_\delta W^{-1}v_\delta\), using its scalar action (2), and then replacing both normalized weights by \(\sqrt\delta w x^2\). Inclusion of the smooth bounded time change factor \(1/g\) gives the same calculation in \(\tau\). In that coordinate the leading damping is the scalar \(-i\delta\,\kappa(t)/(4\ell^2)\). The imaginary pairing of this part of the filtered equation equals
\[
 -\delta\int \frac{\kappa(t)}{4\ell^2}|q_\delta|^2\,d\tau\,d\ell
\]
up to \(O(1/M)+o(1)\). To see the \(O(1/M)\) error, commute \(Q_M\) with the scalar time coefficient \(\kappa/4\) by (9) and use the uniform \(\delta\|\ell^{-1} f_{\delta,n}\|^2\) bound. The real shifted error from \(C_\delta-A\) has absolute pairing bounded by \(C\delta^2\|Wz_\delta\|_{L^2}\|Wu_\delta\|_{L^2}=O(\delta)\). Thus actual damping and all real shift remainders have been accounted for in the integrated test energy. All identities are legitimate for the reconstructed test at fixed positive shift by the weighted regularity and the finite transverse projection. Equivalently one may cut off first at a finite radial interval, apply the graph-domain identity, and pass to its full weighted finite-\(\delta\) limit.

Combining the preceding estimates and using the positive lower bound of \(\kappa\) gives
\[
 \limsup_{M\to\infty}\limsup_{\delta\downarrow0}
            \delta\|\ell^{-1}Q_M f_{\delta,n}\|_{L^2_{\tau,\ell}}^2
                         \le C_n a .
 \tag{11}
\]
For the scaled radial shell \(A\le\rho\le B\), \(\ell=\delta\rho\), the cutoff \(\chi_a\) is equal to one for every sufficiently small \(\delta\). The time filter commutes with it. Hence the change of variables in (11) gives
\[
 \lim_{M\to\infty}\limsup_{\delta\downarrow0}
    \int_A^B\int |Q_M(\theta b_{\delta,n}(\tau,\delta\rho))|^2
                                     \,d\tau\,d\rho=0 ,
 \qquad 0<A<B<\infty ,
 \tag{12}
\]
by sending \(a\downarrow0\) after the two upper limits. This proves the required time-frequency tightness of every finite outgoing mode on compact scaled radial shells.

## Strong scaled compactness and the limiting trace

Define \(c_{\delta,n}(\tau,\rho)=b_{\delta,n}(\tau,\delta\rho)\). On each compact scaled shell it is uniformly bounded in \(L^2_{\tau,\rho}\). The Hardy estimate for \(T^w v_\delta\) gives radial \(H^1\) bounds for the normalized dissipation vector in its outgoing chirp and scaled radial half-density, also after the fixed-channel logarithmic phase. To relate this vector to \(c_{\delta,n}\), use \(\sqrt\delta(W-wx^2)u_\delta\to0\) and the half-density unitary. In the scaled coordinate its leading factor is \(w(t)c_{\delta,n}/(2\rho)\). Thus \(c_{\delta,n}\) on compact scaled shells is a sum of a family with uniform radial \(H^1\) bound and a term tending to zero in \(L^2\), with the smooth nonzero radial factor \(2\rho/w(t)\) harmless. Equation (12) gives uniform time-frequency tightness. Applying time and radial smooth cutoffs inside a larger compact shell gives a bounded family on a bounded rectangle with vanishing large Fourier frequencies in both variables, up to a vanishing norm error. The Fourier compactness criterion proves relative compactness in \(L^2\) there. Explicitly, truncate in the two Fourier variables, where the truncated functions on a fixed compact physical rectangle have a compact restriction operator, and then use the two frequency tail estimates. This applies to every compact time support and radial subinterval, for every fixed mode and each spatial end.

We identify each strong sublimit by the scaled equation. In the compact scaled variable \(\rho=\ell/\delta\), multiply the compensated, logarithmically gauged equation by \(\delta\). The principal radial and time terms are \(i\partial_\rho c_{\delta,n}\) and \(i\delta\partial_\tau c_{\delta,n}\), respectively. Every remainder of (7)–(8) tends to zero in distributions on compact scaled shells. For example the pure longitudinal second, third and fourth terms have leading scaled coefficients \(\delta \rho^2,\delta^2\rho^4,\delta^3\rho^6\) multiplying the corresponding radial derivatives, respectively. Integrate those derivatives onto a smooth test supported in the shell. Derivatives of the powers and bounded time coefficients preserve the small factors. The offdiagonal \(x\eta C\) term has a factor \(\delta\), the \(\eta^2D\) term a factor \(\delta^2\), and the cubic potential a factor \(\sqrt\delta\). The logarithmic time potential is \(O_n(\delta(1+|\log\delta|))\). The logarithmic mode phases in the other coefficients have bounded radial derivatives on the scaled shell, with unit modulus. These estimates require only the uniform boundedness of each neighboring scaled channel and smoothness of its time test. The time derivative term also tends to zero in distributions.

The shifted damping on the scaled shell equals \(-i\kappa(t)c_{\delta,n}/(4\rho^2)\) in distributions up to a vanishing term. For an exact verification reconstruct a physical test from a compactly supported smooth mode test of \((\tau,\rho)\), evaluated at \(\rho=\ell/\delta\), using the same unitaries. When converting the scaled pairing back to the physical radial measure \(d\ell\), the factor \(\delta^{-1}\) from \(d\rho\) cancels one of the two factors of \(\delta\) in the scaled damping \(\delta^2 D_\delta\). Thus its pairing is precisely a \(\delta D_\delta\) form against the reconstructed test. The normalized weight of the latter is bounded, with leading \(\sqrt\delta w x^2\); its remaining \(W-wx^2\) terms tend to zero after multiplication by \(\sqrt\delta\). For instance in the scaled radial test \(T\) is of order \(\rho D_\rho\), and \(\eta^2\) has leading coefficient \(\delta\rho^3D_\rho^2\). The longitudinal radial \(L^2\) norm of the test has the extra factor \(\sqrt\delta\). Its transverse component is fixed index. Equation (2) therefore gives the same scalar damping replacement as (10). The real shifted difference similarly gives \(O(\delta)\) after pairing. It follows that any strong sublimit \(c_n\) satisfies the distributional equation
\[
 \partial_\rho c_n=\frac{\kappa(t)}{4\rho^2}c_n .
\]
Multiplication by \(\exp(\kappa(t)/(4\rho))\) makes its radial derivative vanish. On each connected compactification interior the solutions are
\[
 c_n(t,\rho)=a_{n,\sigma}(t)e^{-\kappa(t)/(4\rho)}
 \tag{13}
\]
for a measurable scalar time function, locally in the time interval. This equation holds in the original time variable as well, since its time derivative has disappeared in the limit.

Use the mode-resolved scalar radial measure and its lack of endpoint masses. The normalized damping mass in the scaled coordinate of (13) is
\[
 \frac{d(t)}2\int_0^\infty \rho^{-2}|c_n(t,\rho)|^2\,d\rho\,dt
       =g(t)|a_{n,\sigma}(t)|^2\,dt .
 \tag{14}
\]
Here \(\delta x^4\,d\ell=(4\rho^2)^{-1}d\rho\) after accounting for the rescaled mode profile, and \(\int_0^\infty \rho^{-2}e^{-\kappa/(2\rho)}d\rho=2/\kappa\). Strong shell convergence and the prior radial endpoint exclusion justify the use of this expression as the limiting mode dissipation measure. Equivalently one may first integrate over any compact radial interval, identify the density there, and then use the exact exponential mode law to identify its temporal marginal on the whole half-line.

Finally the reference trace pairing identifies \(a_{n,\sigma}\) uniquely. Use the earlier outgoing moving reference with leading term
\[
 \varphi_n(t,x)=e^{iyx^2/2}|x|^{-3/2-i\lambda_n/g}\phi_n(t)
\]
on its end, with smooth fixed large-radius cutoff and its actual inverse-radius cubic correction. The latter does not affect the leading trace pairing. The phase in the present logarithmic gauge is \(\ell^{i\lambda_n/(2g)}\), so the reference leading amplitude differs by a time-dependent unit-modulus scalar \(2^{i\lambda_n/(2g)}\). The radial-dependent residual tests in the mode-resolved trace proof have leading normalized vector proportional to
\[
 \frac{i\sqrt\delta}{w}\,
     e^{iyx^2/2}|x|^{1/2-i\lambda_n/g}
     \big(d\,b_{\rm cut}(t,\delta x^2)
                    -2g\,\partial_r b_{\rm cut}(t,\delta x^2)\big)\phi_n
\]
with compact radial cutoff \(b_{\rm cut}(t,r)\) satisfying \(b_{\rm cut}(t,0)=1\). Their Hilbert-norm errors tend to zero for each fixed channel. With the earlier convention \(B_n=\langle F_n,u\rangle-i\partial_t\langle\varphi_n,u\rangle\), the normalized test pairs with a minus sign. The strong sublimit (13) in the same physical coordinate gives the pairing \(i a_{n,\sigma}\) times the conjugate unit phase and the scalar integral
\[
 \frac12\int_0^\infty
      e^{-\kappa r/2}\big(d\,b_{\rm cut}-2g\,\partial_r b_{\rm cut}\big)\,dr
     =g .
\]
Indeed \(d=g\kappa\), and the integrand after division by two equals
\(-g\partial_r(e^{-\kappa r/2}b_{\rm cut})\). This determines \(a_{n,\sigma}\) from the fixed weak boundary distribution, in particular
\[
 |B_{n,\sigma}(t)|=g(t)|a_{n,\sigma}(t)|
 \quad\hbox{almost everywhere.}
\]
The test near radial zero is treated by cutoff and the absence of radial endpoint mass, since its normalized test norm there tends to zero with the cutoff size. Compactly supported radial tests otherwise use the strong convergence already proved.

This proves uniqueness of every strong subsequential shell profile and hence convergence along the entire lower-shift family. The mode time marginal has the saturated equality
\[
 d\mu_{n,\sigma}=\frac{|B_{n,\sigma}(t)|^2}{g(t)}\,dt .
 \tag{15}
\]
The transverse tightness estimate makes the omitted high-index dissipation arbitrarily small. Summing (15) therefore gives
\[
 \boxed{\displaystyle
 d\mu(t)=\sum_{n,\sigma}\frac{|B_{n,\sigma}(t)|^2}{g(t)}\,dt .
 }\tag{16}
\]
In particular the positive time dissipation measure is absolutely continuous on strict postcritical interiors.

For an arbitrary fixed Hilbert input at a strictly postcritical source, approximate by one vector in \(D(W)\) and use the uniform integrated bound on \(\sqrt\delta W u_\delta\) for the difference input. It makes the normalized profiles uniformly Lipschitz in the initial Hilbert vector, in their full weighted time-radial norms. The strong convergence, the uniqueness of the profile, and the trace identity extend by density. For a fixed earlier source, choose an intermediate strict postcritical time before the target compact support where the shifted solution converges strongly to its fixed real value. This exists by the almost-every-target strong boundary convergence. Exact shifted composition and the same energy estimate for the input difference on the strict subinterval give the conclusion there. The result covers every compact strictly postcritical target interval reached from the drift interval.

The time measure equality (16) determines the continuous monotone representative of the squared norm on these intervals. Identification of the real pointwise norm with this representative at every exceptional target and the ordered composition identity at every intermediate time are further questions.

## Replay

Run the companion Python script with mpmath installed. It reads the pinned two-standing drift, frozen quantum channel and moving-loss scripts from adjacent experiment directories (or explicit `--two`, `--channels` and `--moving` paths). It verifies their SHA-256 digests before evaluating the actual outgoing root and sheared monomials at (X=0.02746). For the radial differential forms it enumerates the powers generated by Weyl ordering, the half-density and logarithmic phase, then distributes the derivatives between the two form arguments. It checks the phase cancellation directly on trial powers using exact rational real and imaginary coefficients, and verifies the exponential radial law and flux normalization.

The replay reports (g=0.0001620958710225776) and (kappa=255.8120343283821), verifies the finite list of remainder monomials and exits successfully. The uniform analytic estimates and limiting assertions are proved above.
