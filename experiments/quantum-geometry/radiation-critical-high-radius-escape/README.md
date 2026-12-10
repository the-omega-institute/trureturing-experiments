# Earlier escape beyond the logarithmic isotropic scale

The logarithmic isotropic occupation exclusion used compact regular-flow tubes. That mechanism cannot persist on all fixed initial compact supports for arbitrarily large constants multiplying the logarithmic time. We show directly that the actual pure second-mode reversed classical flow escapes at earlier strict time for such constants. We also prove an actual quantum exclusion for outgoing annuli at arbitrary longitudinal radii above the critical radius \(h^{-3/4}\), with bounded critical normalized transverse action. The latter uses a local escape clock and the actual compensated outgoing packet operator, with constants uniform in the large physical radius. It establishes a restriction on individual annular regions of the unbounded critical-scale tails.

[Actual two-standing coefficients and analytic drift](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Critical projective Hessian](https://github.com/the-omega-institute/trureturing-experiments/issues/2506) · [Actual compensated critical packets](https://github.com/the-omega-institute/trureturing-experiments/blob/4f9e213020c59d34301d5b2dfe41389a808a84f5/experiments/quantum-geometry/radiation-coupled-critical-packets/README.md) · [Critical record complement](https://github.com/the-omega-institute/trureturing-experiments/issues/2553)

## Actual pure ray beyond regular logarithmic time

Use the increasing analytic drift time \(t\) and first critical reading \(c\), with the fixed canonical critical shear. Let \(h=t_{\rm terminal}-c>0\). The actual two-mode quartic has even degree in each oscillator block, and its cubic has degree two in the first mode and degree one in the second. The lower terms from its Wick-to-Weyl conversion have the same first-mode parity. Together with the free oscillator and the fixed shear this gives even total polynomial degree in the first-mode pair. Thus the first-mode zero plane \(U=0\) is an invariant classical subspace of the full real polynomial, by its Hamilton equations and uniqueness. The pure longitudinal scalar restriction includes its actual quartic and scalar lower terms.

Use the same isotropic scaling as the preceding logarithmic proof, with \(R^2=T/h\), \(\hbar=R^{-2}=h/T\), increasing scaled reverse time \(s=R^2(c+h-t)\), and now \(T=K\log(1/h)\) for a sufficiently large fixed \(K\). In the pure plane, writing \(y=P/X\), its exact reversed scaled Hamiltonian has the form
\[
 H_h(s,X,P)=X^4 f(t,y)+\hbar X^2 c_2(t,y)
                      +\hbar^{3/2}X c_1(t,y)+\hbar^2 c_0(t),
       \qquad t=c+h-\hbar s. \tag{1}
\]
All lower coefficient rows are bounded on small compact slope intervals near zero. The scalar pure longitudinal cubic of degree three is absent by the actual cubic bidegree. The linear term in (1) may be nonzero due to the Weyl lower contraction of that cubic. The critical scalar quartic satisfies
\[
 f(c,0)=f_y(c,0)=0,\quad f_t(c,0)=-\kappa<0,\quad
 f_{yy}(c,0)=2a>0 .
\]
These are the actual reversed signs and strict Hessian from the fixed shear, the positive derivative certificate and the unique critical zero.

On a fixed small slope interval \(0\le y\le y_*\), for small positive \(t-c\) the Taylor formula gives constants \(C,a_*,c_*>0\) such that
\[
 f(t,y)\le C y^2-c_*(t-c),\quad
 f_y(t,y)\ge a_* y-C(t-c),\quad
 f(t,y_*)\ge c_*>0 .
 \tag{2}
\]
The constant in the last inequality can be decreased independently. To prove the first, expand in \(t-c\) and \(y\), using the negative first time derivative and positive second slope derivative. The cross term \(O((t-c)y)\) is absorbed into a larger \(C y^2\) and \(O((t-c)^2)\) by Young's inequality. The pure cubic and higher slope terms are controlled on the small interval. The second follows from the strictly positive critical second slope derivative. At \(y=0\), \(f(t,0)\le-c_*(t-c)\) as well.

Take fixed \(X_0>0\) large and \(p_0>0\) with initial slope \(y_0=p_0/X_0^2\in(0,y_*)\). These are fixed scaled initial data on the compact pure longitudinal plane. At \(h\downarrow0\) their energy tends to \(X_0^4 f(c,y_0)>0\). Let \(E_*>0\) be a strict lower bound for sufficiently small \(h\). On the interval \(s\le T/2\), the physical time distance satisfies \(h/2\le t-c\le h\).

During any portion \(X\ge X_0,\ 0\le y\le y_*,\ s\le T/2\), the energy is nondecreasing. Indeed the explicit derivative of the reversed scaled Hamiltonian is \(\hbar R^{-4} A'(t,RZ)\) at the physical ray, with the fixed canonical shear. Its principal quartic is uniformly positive definite on the actual drift interval. This is the previously established discounted derivative positivity certificate. Its lower-degree polynomial terms have, after scaling, factors \(R^{-1},R^{-2},\ldots\) relative to the quartic. They cannot change the positive sign on \(X\ge X_0\), for sufficiently small \(h\), because the physical radius is at least \(RX_0\to\infty\). More explicitly the scaled principal lower bound is \(c|Z|^4\), and the sum of all lower magnitudes is bounded by \(C(R^{-1}|Z|^3+R^{-2}|Z|^2+R^{-3}|Z|+R^{-4})\), uniformly on the compact physical time interval. Dividing by \(|Z|^4\) and using \(|Z|\ge X_0\) makes the ratio tend to zero. Thus \(H_h\ge E_*\) on every such portion.

Combining (1)–(2) and the compact slope bounds, we find
\[
 E_*\le C X^4 y^2-c_1 h X^4
             +C(\hbar X^2+\hbar^{3/2}X+\hbar^2)
       \le C X^4y^2-\tfrac12 c_1 h X^4.
\]
The final inequality is uniform on \(X\ge X_0\) for small \(h\), since \(\hbar/h=1/T\to0\). In particular \(y\ge c_2 X^{-2}\) and \(y\ge c_3\sqrt h\). The slope derivative lower bound in (2) then gives \(f_y\ge c_4 y\) there for small \(h\). The exact Hamilton velocity of \(X\), including its scalar lower derivatives, satisfies
\[
 X'=X^3f_y+\hbar X c_{2,y}+\hbar^{3/2}c_{1,y}
             \ge c_5 X+c_6\sqrt h\,X^3 . \tag{3}
\]
Here the lower derivative magnitudes are \(O(\hbar X+\hbar^{3/2})\), absorbed into a fraction of the positive \(X^3y\) term because \(y\ge c_2 X^{-2}\).

The slope chart persists until escape or \(T/2\). For a homogeneous term \(X^k d(t,y)\), direct Hamilton differentiation gives its contribution to \(y'\) as \(-k X^{k-2}d(t,y)\). In particular
\[
 y'=-4X^2 f-2\hbar c_2-\hbar^{3/2}X^{-1}c_1 .
\]
At \(y=0\), it is strictly positive by (2) and \(\hbar/h\to0\). At \(y=y_*\), it is strictly negative. At a first exit through \(X=X_0\), inequality (3) points strictly inward. The ordinary first-exit argument proves the claimed chart persistence.

Inequality (3) implies that \(X\) reaches \(h^{-1/4}\) within \(C_7\log(1/h)+O(1)\) scaled time, using its first linear term. Thereafter its reciprocal square satisfies
\((X^{-2})'\le-2c_6\sqrt h\); starting at \(X^{-2}=\sqrt h\), it must reach zero in at most \(1/(2c_6)\) additional scaled time. Thus for \(K>2C_7\), enlarged if necessary, there is actual finite-radius blowup strictly before \(s=T/2\) for all sufficiently small \(h\). One may express escape by ordinary ODE continuation in this bounded-slope chart, whose \(X\) tends to infinity. This exhibits an actual fixed compact terminal pure ray for which the full reversed flow fails regularity strictly before criticality at large logarithmic time. It sets a limit on uniform regular-flow propagation of all such initial compact sets. It is a classical obstruction to that particular propagation mechanism, rather than an obstruction to norm exclusion by outgoing quantum loss.

## Local scaling at a radius above the critical scale

We now consider the actual quantum outgoing cone at physical longitudinal radii \(R\ge L h^{-3/4}\), with \(L>0\) sufficiently large and fixed. Put \(\epsilon=\sqrt h\). Use the local scaling
\[
 x=RX,\qquad \eta=\epsilon R P,\qquad
 \hbar=\frac1{\epsilon R^2},\qquad
 \lambda=\frac1{\epsilon^2 R^2},\qquad
 \hbar=\epsilon\lambda .
\]
Scale reverse time by \(s=(t_{\rm terminal}-t)/\hbar\), and divide the entire actual physical reversed Weyl symbol by \(\epsilon^2 R^4\). This gives the equation \(i\hbar\partial_s\), with the transverse physical Hilbert coordinates kept unscaled. Set \(\omega=\lambda/\epsilon\le L^{-2}\), so \(t=c+\epsilon^2(1-\omega s)\). On bounded local reverse-time intervals choose \(L\) sufficiently large that \(1-\omega s\ge1/2\), uniformly in all the radii. In particular their physical local earlier-escape targets lie strictly before the critical endpoint.

The exact full scaled generator has form
\[
 {\cal H}_{\epsilon,\lambda}
     =p_{\rm sc}(s,X,P)1+\lambda X^2 K_{\epsilon,\lambda}(s,X,Y)
                              +\hbar^2 E(s),\qquad Y=P/X,
 \tag{4}
\]
\[
 K_{\epsilon,\lambda}=B(t,\epsilon Y)
                   +\epsilon\sqrt\lambda\,X^{-1}T(t,\epsilon Y),
 \quad
 p_{\rm sc}=X^4 f_{\epsilon,\omega}(s,Y)
       +\lambda X^2 c_2(t,\epsilon Y)
       +\epsilon\lambda^{3/2}X c_1(t,\epsilon Y)+\hbar^2 c_0(t),
\]
where \(f_{\epsilon,\omega}=\epsilon^{-2}f(t,\epsilon Y)\). The transverse quadratic is positive definite near \(Y=O(1)\) with leading \(B_0\) in the reverse convention. The transverse-only \(E\) has degree at most four. These are the actual scaling factors obtained directly from the block degrees. In particular \(R^{-1}=\epsilon\sqrt\lambda\), giving the new inverse-radius cubic coefficient. The pure function converges with fixed-order derivatives, uniformly for \(0<\omega\le L^{-2}\), to \(aY^2-\kappa(1-\omega s)\), with error \(O(\epsilon)\). Its outgoing simple root \(\rho_{\epsilon,\omega}(s)>0\) and root derivative \(g_{\epsilon,\omega}\) are smooth and bounded above and below on a suitable fixed strict outgoing interval.

Retain the fixed critical transverse oscillator basis with \(B_0^w=\omega_0(2N_\perp+1)\), \(\omega_0>0\), and the normalized action window \(j_n=\epsilon\omega_0(2n+1)\le J\) for any fixed finite \(J\). In particular \(n=O(1/\epsilon)\), independently of \(R\). The instantaneous frequency eigenvalues \(\Lambda_n(s,X,Y)\) of \(K_{\epsilon,\lambda}\) satisfy \(\lambda\Lambda_n=O(\lambda/\epsilon)=O(1)\) with all fixed derivatives in the compactified tail. We use the exact scalar eigenvalue Hamiltonian \(e_n=p_{\rm sc}+\lambda X^2\Lambda_n\).

We prove the outgoing estimate on a fixed outgoing annulus with \(X\) near a sufficiently large constant \(A_0\) and \(Y-\rho_{\epsilon,\omega}(0)=O(X^{-2})\). Choose fixed small supported product windows in the labels \(A,\xi\) of phases
\[
 S_0(A,\xi)=\tfrac12\rho_{\epsilon,\omega}(0)A^2+J_*\log A+A\xi ,
 \qquad A\asymp A_0,\quad|\xi|\le d/A_0,
 \tag{5}
\]
where \(J_*\) lies in a fixed bounded interval. One can cover any compact subset of this smaller chosen outgoing annular cone by these patches. With \(\ell=X^{-2}\), the scalar Hamiltonian is \(X^4 F\), where \(F=f_{\epsilon,\omega}+\ell q_{\epsilon,\lambda,n}\) and \(q_{\epsilon,\lambda,n}\) has uniformly bounded derivatives in \((s,Y,\sqrt\ell)\). The scalar lower terms and eigenvalue contribution in (4) give these bounds, including \(\lambda\Lambda_n=O(1)\). On the graphs (5) the initial \(J=(Y-\rho)/\ell=J_*+A\xi\) is uniformly bounded. The exact compactification equations
\[
 s_\ell=-(2F_Y)^{-1},\qquad
 \ell Y_\ell=(2F-\ell F_\ell)/F_Y
\]
then give the same stable regular-singular \(J\) equation as in the actual earlier-escape proof for bounded normalized action. Its coefficients are uniformly bounded here, and the pure root derivative \(g\) has a fixed positive lower bound. The small-\(\ell\) quadratic remainder and the stable logarithmic \(J\) equation prove existence to \(\ell=0\) in a uniform local time before a fixed \(s_1<\infty\), including all fixed differentiated label estimates. The leading \(s_A|_\ell\) derivative is \(-1/(g(0)A^3)+O(A_0^{-5})\), by the same integration of the leading \(-\ell/(A g(0))\) derivative at fixed logarithmic radius and then changing to fixed \(\ell\). Thus the escape times are separated by the label derivative and every supported graph is noncaustic. Choose \(L\) so \(\omega s_1<1/2\). The corresponding real eikonal \(S_n\) satisfies
\[
 \partial_\xi S_n=A(s,\ell,\xi),\qquad
     0<d_0\le|\partial_\ell A|\le d_1,
\]
with all its required fixed \(\xi\) derivatives bounded. These are uniform over \(R\ge Lh^{-3/4}\), the retained action window and small \(h\).

## Uniform quantum residual on these outgoing annuli

We give the altered coefficient estimates relative to the already proved bounded-normalized-action earlier-escape packet. Relative oscillator norms \(\|(1+|N_\perp-n|)^m \cdot\|\) of instantaneous metaplectic vectors and the required derivatives have uniform bounds here: their classical parameters are \(O(\epsilon)\), and \(n\le C/\epsilon\). The near-identity finite-band quadratic exponential proof and exact symplectic covariance of the number operator give the same relative-index bounds. The reduced inverse of \(K_{\epsilon,\lambda}-\Lambda_n\) on its eigenline complement has uniformly separated unscaled gaps, and preserves the differentiated relative-weight estimates.

In the spatial parallel scalar gauge \(\langle\phi,d_X\phi\rangle=0\), the instantaneous transverse eigenvector on each ray has expansion
\[
 \phi=\phi_\infty+X^{-1}\phi_1+O(X^{-2}),\quad
       \phi_1=O(\sqrt\lambda),\quad
 \langle\phi_\infty,\phi_1\rangle=0 .
\]
The inverse-radius coefficient of the transverse quadratic in (4) is \(\epsilon\sqrt\lambda\), and differentiation of its eigenvector costs \(O(n+1)\), giving \(O(\sqrt\lambda)\). Its slope variation \(Y-\rho=O(X^{-2})\) gives an eigenvector difference \(O(\epsilon X^{-2}(n+1))=O(X^{-2})\). Higher inverse-radius remainders and differentiated estimates follow from the same smooth metaplectic coefficients. The material derivative along the scalar velocity \(v=e_{n,P}=gX^3+O(X)\) is
\(D_v\phi=-gX\phi_1+O(1)\), with uniform relative norm bounds and differentiated symbol orders.

The scalar Weyl transport velocity difference
\({\cal H}^{(0)}_P-v\), with \({\cal H}^{(0)}=p_{\rm sc}+\lambda X^2K_{\epsilon,\lambda}\), has coefficients \(O(\lambda\epsilon X)\), hence relative operator size \(O(\lambda X)\) on these channels. The scalar connection consists of the spatial-parallel Berry time derivative and the imaginary velocity-derivative pairing, as in the earlier-escape proof. Both have uniformly bounded size and differentiated estimates. The transverse-only term divided by \(\hbar\) is \(\hbar E=\epsilon\lambda E\), whose relative operator size is \(O(\lambda/\epsilon)=O(1)\) since the degree is at most four. Include its real diagonal expectation in the scalar half-density's phase transport, with connection \(i\hbar\langle\phi,E\phi\rangle\). The scalar projection of the first divided residual then vanishes. The noncaustic ray estimates give the half-density amplitude \(A_{\rm amp}=O(X^{-3/2})\), with fixed position derivatives gaining \(X^{-1}\) and label derivatives preserving that power.

In the exact finite longitudinal Weyl expansion conjugated by \(S_n\), the principal divided transverse term is
\(\epsilon^{-1}X^2(K_{\epsilon,\lambda}-\Lambda_n)\), since \(\lambda/\hbar=1/\epsilon\). The first derivative transport and its divergence are the ordinary ones of \({\cal H}^{(0)}\). Higher-order Weyl terms, after division by \(\hbar\), are \(O(\hbar X^{-3/2})\) on these amplitude families, because two explicit Weyl factors reduce the degree-four longitudinal power by four. All mixed relative coefficient bounds are uniform as above. The uncorrected amplitude \(A_{\rm amp}\phi\) therefore has growing divided residual \(igX A_{\rm amp}\phi_1\), with bounded \(O(X^{-3/2})\) remainder and scalar projection \(O(\hbar X^{-3/2})\).

Use the inverse-radius correction
\[
 [\lambda(K_\infty-\Lambda_\infty)+i\hbar g]\zeta=-i\hbar g\phi_1 .
 \tag{6}
\]
It has size \(O(\epsilon\sqrt\lambda)\le O(\epsilon^{3/2})\) in the required relative norms and derivatives. Add \(X^{-1}\chi_{\rm tail}\zeta\) in the amplitude as before, with the cutoff zero at finite initial support. Its leading transport and principal gap terms cancel the growing residual exactly by (6). The difference \(K-K_\infty\) has relative size \(O(X^{-2}+\sqrt\lambda X^{-1})\), from the slope and inverse-radius cubic variations. Multiplying this difference by \(\epsilon^{-1}X\zeta\) costs only \(O(\sqrt\lambda X^{-1}+\lambda)\). The remaining derivative and transverse-only terms give the same or smaller bound; the compact cutoff transition costs \(O(\sqrt\lambda)\). Thus the intermediate exact divided residual \(r^{(0)}\) is \(O(X^{-3/2})\) with scalar projection bounded by \(O(\sqrt\epsilon X^{-3/2})\). As before the scalar projection of the gap term vanishes exactly against \(\phi\), and that of the leading inverse-radius transport gains from \(\zeta\perp\phi_\infty\). All fixed differentiated label estimates have the same orders.

Add the second amplitude correction
\[
 b^{(1)}=-\epsilon X^{-2}(K_{\epsilon,\lambda}-\Lambda_n)^{-1}_\perp
                                  (1-\Pi_\phi)r^{(0)} .
\]
Its size is \(O(\epsilon X^{-7/2})\), with corresponding symbol derivatives. The principal gap term cancels the off-diagonal bounded residual exactly. The remaining divided transport is \(O(\epsilon X^{-3/2})\), using the \(X^3\) velocity and \(X^2\) divergence and the two extra inverse-radius powers. These estimates are uniform in the arbitrarily small positive \(\lambda\), because \(\lambda/\hbar=1/\epsilon\) and only upper bounds for \(\lambda/\epsilon\) were needed. Hence the final packet has divided residual \(O(\sqrt\epsilon X^{-3/2})\) in each fixed relative oscillator norm, with uniform fixed \(\xi\) derivatives. It is zero after the common local escape time \(s_1\).

Superpose the packets in the Fourier label \(\xi\) and retained transverse channels, using (5) and a smooth compact label cutoff. In the compactified position \(\ell=X^{-2}\), the unitary half-density removes the \(X^{-3/2}\) decay. Each matrix component from input channel \(n\) to output \(m\) then has residual amplitude and its two needed \(\xi\) derivatives bounded by \(C_M\sqrt\epsilon(1+|m-n|)^{-M}\). The longitudinal mixed phase derivative is bounded away from zero, so the \(TT^*\) kernel estimate from two \(\xi\)-integrations by parts gives component norm at most that same bound, uniformly in \(\hbar\). A second Schur bound in the channel indices sums \((1+|m-n|)^{-M}\) for \(M>1\) and gives full residual operator norm \(O(\sqrt\epsilon)\). This is exactly the earlier high-action packet summation, with the local parameter \(\hbar=\epsilon\lambda\) in the Fourier normalization.

The initial metaplectic field matches arbitrary physical localized data on the smaller outgoing patch. Indeed its fixed-basis column map is the instantaneous metaplectic Weyl operator after the fixed longitudinal initial chirp and product cutoff in \(X,\xi\). Left versus Weyl conversion has error \(O(\hbar)\) by the uniform bounded-window symbol derivatives. The initial parallel-gauge scalar phase is undone in the initial amplitude. The metaplectic operator is microlocally unitary up to \(O(\hbar)\) in operator norm on enlarged safe action windows, by its pointwise unitary identity and first Weyl connection. Its leakage across a fixed margin in the critical action \(j=\epsilon\omega_0(2n+1)\) is arbitrary-order small by the near-identity finite-band exponential estimates. Thus any physical data localized by a compact cutoff on this smaller patch are obtained by the inverse dressed scalar input and initial packet map, up to \(O(\epsilon)\) in norm. The second amplitude correction has precisely that initial norm bound, and the inverse-radius correction vanishes at the initial finite patch.

The shifted Duhamel passage is valid for each fixed \(h,R\). The pure quartic derivative \(\partial_s f_{\epsilon,\omega}\) is strictly positive for the given positive \(\omega\), by the actual positive drift principal derivative on the outgoing near-root direction. Thus its transported damping grows comparably to \(X^2\) on the escaping tail, with constants allowed to depend on \(h,R\). This suffices to justify the positive lower shift, take the shift to zero first and use the real residual estimate. As in the earlier compensated-packet proof, multiplication by the transported Gaussian gives an actual graph-regular path for every positive shift. The leading imaginary quartic term cancels its transport derivative, and all remaining residual terms converge in the time-integrated amplitude norm by the integrable half-density and bounded polynomial factors in the damping variable. The action window is finite for each fixed \(h,R\); the same argument gives convergence after the operator superposition, using Hilbert–Schmidt bounds at these fixed parameters. Uniform shift convergence in \(R\) is unnecessary because the final real estimate is uniform after this limit. The packet is zero after \(s_1\), so contractive Duhamel proves real reverse output norm at most \(C\sqrt\epsilon\) for each initial localized annular input.

Thus let \(\chi(X,P)\) be supported in one such smaller outgoing annular phase-space patch, and let \(\Pi_{I,\epsilon}\) be any critical normalized-action interval \(I\subset[0,J]\). The cutoff and its first Fourier chart may depend smoothly on the actual root \(\rho_{\epsilon,\omega}(0)\), with uniform compact margins; a fixed smaller support is also possible for the whole small-\(\omega,\epsilon\) range. Write \(\mathcal T_{h,R}\) for the physical unitary local scaling including the fixed shear. Since the real reversed contraction is the adjoint of \(V\) by the analytic upper/lower reversal and the strict all-target result, the critical atom propagation law gives, at \(t_1=c+h-\hbar s_1>c\),
\[
 \begin{split}
 \|V(c+h,t_1)^*\mathcal T_{h,R}^{-1}
                    (\chi^w\otimes\Pi_{I,\epsilon})\|
                       &\le C\sqrt\epsilon,\\
 Q_c(c+h)&=V(c+h,t_1)Q_c(t_1)V(c+h,t_1)^* .
 \end{split}
\]
With \(0\le Q_c(t_1)\le1\), this yields the uniform unbounded-radius statement
\[
 \boxed{\displaystyle
 \sup_{R\ge L h^{-3/4}}
 \|Q_c(c+h)^{1/2}\mathcal T_{h,R}^{-1}
                  (\chi^w\otimes\Pi_{I,\sqrt h})\|
                          \le C h^{1/4}. }\tag{7}
\]
The Weyl parameter in the annular cutoff is \(\hbar=(\sqrt h R^2)^{-1}\), and the scaled angular slope is the positive reversed pure direction. This result covers arbitrary later radius scales in that outgoing near-characteristic regime, with bounded critical normalized transverse action. For a possible entrance it rules out concentration in any selected compact annular phase-space patch of this form, even when the chosen radius tends to infinity in critical units.

The classical obstruction at the large logarithmic scaled time above reaches an outgoing physical radius \(R_{\rm iso} h^{-1/4}=h^{-3/4}\sqrt{T}\) before strict escape. This lies within the high-radius regime of (7). Propagation of arbitrary terminal quantum states from their earlier isotropic compact data into that outgoing regime over the intervening growing scaled time, summation across infinitely many radius scales, and the inward or high normalized-action tails remain separate issues. The annular estimate is an actual partial exclusion of the unbounded scaled tails; it does not assert global tightness.

## Replay

The companion replay checks the pinned actual pure-plane bidegree and shear signs, the exact scalar slope derivative and local Hamiltonian scaling identities, and computes representative earlier escape times for the actual large-log pure ray. It also samples the actual high-radius outgoing scalar charts for very different relative \(\lambda/\epsilon\) and fixed bounded critical normalized actions. The quantum norm exclusion follows from the uniform compensated residual and matrix Schur estimates above.
