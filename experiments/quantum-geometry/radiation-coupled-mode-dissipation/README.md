# Transverse channels of coupled radiation dissipation

Consider the genuine two-standing-mode radiation Hamiltonian with its actual cubic and quartic Wick interactions in the analytic positive-drift time. Work on a compact strictly postcritical time interval \(I\) strictly after a fixed source time. The earlier phase-space dissipation theorem concentrates the outgoing lower-shift defect on the two antipodal pure second-mode directions. Here we resolve the radial law within each fixed transverse oscillator channel and bound the moving boundary distributions by its positive channel measure. The scalar radial law continues to allow a remainder in arbitrarily high transverse channels. We exhibit this limitation by a high-index test sequence for the actual polynomial and its actual outgoing quadratic.

[Coupled phase-space dissipation profile](https://github.com/the-omega-institute/trureturing-experiments/issues/2518) · [Frozen quantum channels](https://github.com/the-omega-institute/trureturing-experiments/issues/2510) · [Moving quantum channels](https://github.com/the-omega-institute/trureturing-experiments/issues/2516)

## Setting and coordinate normalization

Let \(x=q_2,\xi=\xi_2\), and let \(U=(q_1,\xi_1)\) be the two transverse canonical variables. The Hilbert space is \(L^2(\mathbb R_x;{\cal H}_\perp)\), with \({\cal H}_\perp=L^2(\mathbb R_{q_1})\). The total weight is \(W=1+\mathcal N_1+\mathcal N_2\). Its Weyl polynomial is \(w(Z)=|Z|^2/2\) in four phase-space dimensions. Use the antilinear-first inner product.

Write \(A(t)\) for the actual analytic generator and \(p(t,Z)\) for its homogeneous quartic. Use coordinates \(x,\xi\) in the fixed physical curvature chart. In the first strictly postcritical neighborhood the two pure longitudinal simple roots are \(y_o(t),y_i(t)\) of \(p(t,0,1,y)\), with
\[
 g_j=p_\xi(t,0,1,y_j),\quad g_o>0>g_i,\qquad
 d_j=p_t(t,0,1,y_j)>0,\qquad w_j=(1+y_j^2)/2 .
\]
Here \(p_t\) and \(p_\xi\) are partial derivatives holding the original phase-space coordinates fixed. The outgoing angular concentration theorem says that every scaled positive phase-space measure lies on the two antipodal directions \(U=0,\xi=y_o x\). The theorem also gives the outgoing radial law in a homogeneous amplitude coordinate \(R\). The physical position \(x\) is nonzero on these directions, and \(R/x\) is a smooth nonzero factor. On using the physical radial variable \(s=\delta x^2\), the same law is
\[
 d\Lambda_o(t,s,\sigma)=
       \frac{w_o(t)^2}{2g_o(t)}
          e^{-\kappa_o(t)s}\,ds\,d\mu_\sigma(t),
 \qquad
 \kappa_o=d_o/g_o>0,\qquad \sigma=\pm1 .
 \tag{1}
\]
In this normalization \(\mu_++\mu_-=\mu\), the unique positive time dissipation marginal. This transformation follows from the Hamilton bracket of \(x^2\) along the pure ray, which is \(2g_o x^4\), while the positive damping is \(2d_o x^4\). In particular the coefficient and exponent in (1) are the same ones obtained by applying the original radial transport identity directly to the coordinate \(x\). There is no radial mass at \(s=0,\infty\). The separate end measures can be subsequence dependent.

For the lower horizontal common shift set
\[
 u_\delta(t)=U_\delta(t,t_{\rm source})\psi,\qquad
 v_\delta=\sqrt\delta W u_\delta,\qquad
 u(t)=V(t,t_{\rm source})\psi .
\]
The earlier estimates give \(u_\delta\to u\) strongly in \(L^2_t{\cal H}\), \(\int_I\|v_\delta\|^2dt\le C\|\psi\|^2\), vanishing of every fixed finite occupation projection of \(v_\delta\) in that integrated norm, and \(\|W^{-1} A W^{-1}v_\delta\|_{L^2_t}\to0\). We use the full positive phase-space concentration and radial law just recalled. All time tests below have compact support in the interior of \(I\).

The dynamic channel construction gives a transverse oscillator basis \(\phi_{j,n}(t)\) on each root. It diagonalizes the real negative quadratic \(B_j^w\) obtained from the mixed homogeneous quartic at \(\xi=y_j x\). The time derivative of the longitudinal chirp contributes a scalar \(y_j'/2\), which changes the channel eigenvalues and leaves the basis unchanged. These vectors depend smoothly on \(t\) in Schwartz topology for each fixed \(n\), by the explicit quadratic chirp and dilation formulas. In the outgoing basis let \(\Pi_n(t)\) be the orthogonal rank-one transverse projection, tensored with the longitudinal identity. We prove the result first for any finite sum \(\Pi=\sum_{n\in F}\Pi_n\). All such projections commute with \(B_o^w\). Their time derivatives and commutators with \(W\) are bounded transverse finite-rank operators with Schwartz range and corange.

## A mode-projected radial measure

For definiteness take a sequence of shifts tending to zero. For every fixed transverse projection \(\Pi(t)\) the positive position measure
\[
 \|(\Pi(t)v_\delta)(t,x,\cdot)\|_{{\cal H}_\perp}^2\,dx\,dt
\]
can be pushed forward by \(s=\delta x^2\) and the sign of \(x\), using the compactification \([0,\infty]\) of \(s\). It is dominated by the analogous measure without \(\Pi\), because \(\Pi\) is a contraction at every longitudinal position. On any subsequence with a full phase-space measure limit, this unprojected position marginal converges to (1). Here one may first test with bounded smooth functions of \(\delta x^2\) and smooth sign cutoffs. The Husimi position marginal is the position measure convolved with a fixed-width Gaussian, by the coherent-state resolution. Multiplication by a test of \(\delta x^2\) whose first derivative in \(x\) is \(O(\sqrt\delta)\) changes the measure by \(o(1)\) under that convolution. For the sign cutoff the same assertion is valid away from bounded \(x\), and bounded \(x\) carries vanishing mass by the high-phase angular concentration at \(x\ne0\) on the pure rays. Density and the absence of radial endpoint mass extend the assertion to continuous compactification tests. Thus every subsequential mode-projected limit \(\Lambda_{\Pi,\sigma}\) is dominated by (1) and has no radial endpoint atoms.

We derive its transport identity with an operator observable. Take a real smooth \(\chi(s)\), bounded on \(s\ge0\), with \(\chi(0)=0\) and \(|\chi^{(j)}(s)|\le C_j(1+s)^{-j}\) for each \(j\). Use a smooth sign cutoff \(\alpha_\sigma(x)\) equal to one on large \(x\) of the indicated sign and zero on the other end. Put
\[
 M_\delta=m_\delta(x)\Pi(t),\qquad
 m_\delta(x)=\alpha_\sigma(x)\chi(\delta x^2).
\]
This bounded self-adjoint observable is uniformly bounded on \(D(W)\) together with its time derivative. Indeed its longitudinal part and finitely many derivatives are uniformly bounded, and \([W,\Pi]\) is bounded. It tends strongly to zero, as does its time derivative. Apply the variational Hilbert-scale product rule to \(u_\delta\); it follows first on finite oscillator projections, and passes to their strong limits in the scale spaces. Integrate against a compact smooth time test \(\eta\). The expectation derivative and \(M_\delta'\) terms tend to zero by the strong time-integrated convergence of \(u_\delta\). The shifted Hermitian parts differ from \(A\) and \(-\delta A'\), respectively, by bounded scale-form maps of order \(O(\delta^2)\) and \(O(\delta^3)\). These errors vanish in the integrated product rule by the uniform bound for \(v_\delta\). The remaining normalized operators acting on \(v_\delta\) are
\[
 {\delta}^{-1}W^{-1}i[A,M_\delta]W^{-1},
       \qquad -W^{-1}(A'M_\delta+M_\delta A')W^{-1}.
 \tag{2}
\]

## Finite-rank and normalized polynomial remainders

We give the estimates for (2) in detail. We use the following consequences of global polynomial Weyl calculus and the fixed angular support.

1. For a polynomial \(Q\) of degree at most \(2j\), the normalized action \(Q^w W^{-j}\) is bounded, by the oscillator ladder formulas. For degree less than \(2j\) it is compact, because the finite occupation increments and their weighted entries tend to zero at large total occupation. Uniformly smooth polynomial coefficient families on \(I\) have the corresponding uniform bounds. For degree four, the degree-zero principal symbol of \(W^{-1}Q^w W^{-1}\) is \(Q_4/w^2\) away from zero. The lower-order remainder is compact with uniform bounds. The analogous statement for \(Q^w W^{-1}\) holds for degree two. These are the polynomial cases of the normalized Weyl calculus in the phase-space dissipation proof.
2. If such a principal normalized symbol is zero at both outgoing directions, its normalized operator applied to \(v_\delta\) tends to zero in \(L^2_t\) by testing its squared norm against the positive limiting angular measure. The same assertion, with a scalar subtraction from the operator, holds when the symbol equals a given scalar on both directions. Compact, smoothly parametrized families act strongly to zero in this norm on \(v_\delta\). This follows from vanishing finite occupation projections and a uniform bound followed by finite-net approximation of the compact family.
3. For a bounded smooth longitudinal multiplier with uniformly bounded derivatives up to any fixed order, a normal-ordered polynomial term of degree at most three and with that multiplier among its factors has a sandwiched action, with \(W^{-1}\) on both sides, tending strongly to zero on \(v_\delta\). To see the assertion with uniform coefficients, distribute its polynomial letters so that at most two stand to the left and at most one to the right of a bounded multiplier. Reorder by the canonical commutation rules. Each derivative hitting the multiplier removes a letter and gives another uniformly bounded multiplier, and the same splitting applies to the lower terms. The left factor \(W^{-1}Q_L\) is bounded, the right factor \(Q_RW^{-1}\) is compact and acts on \(v_\delta\), and the intervening multiplier is uniformly bounded. This gives the strong-zero assertion without needing a global isotropic symbol bound for a multiplier depending solely on position.

At time \(t\) conjugate just the longitudinal letters by the outgoing quadratic phase, or equivalently use the longitudinal expression \(\eta_o=D_x-y_o(t)x\). The actual polynomial has transverse coupling \(x^2 B_o(U)+x\eta_o C_o(U)+\eta_o^2D_o(U)\), with Weyl longitudinal ordering, plus cubic transverse terms with longitudinal degree one and transverse-only terms. All these transverse factors are polynomial. Since \([B_o^w,\Pi]=0\), we have an exact decomposition of \(i[A,\Pi]\) into terms with longitudinal factors \(x\eta_o\) in Weyl order, \(\eta_o^2\), or degree at most one, times bounded finite-rank transverse operators. In fact the commutator of a polynomial transverse operator with a finite projection onto Schwartz vectors is bounded finite rank, by its action on those vectors and the adjoint formula. The pure longitudinal terms commute with \(\Pi\).

Since \(m_\delta/\delta=x^2\kappa_\delta(x)\) with \(\kappa_\delta\) uniformly bounded, a term from the normalized \(m_\delta i[A,\Pi]\) factors as
\[
 W^{-1}\kappa_\delta x^2\,T\, L W^{-1}.
\]
Here \(T\) is a bounded finite-rank transverse operator and \(L\) is one of the stated longitudinal factors. The first factor is bounded, by duality and boundedness of \(x^2W^{-1}\). For \(L=x\eta_o\) or \(\eta_o^2\), the right action \(LW^{-1}v_\delta\) tends to zero by item 2. For longitudinal degree at most one it does so by item 1. This proves that this whole operator in (2) vanishes on \(v_\delta\) in the integrated norm. Its adjoint contribution to the expectation vanishes by conjugation.

For the other commutator term, put
\[
 K_\delta=\delta^{-1} W^{-1}i[A,m_\delta]W^{-1}.
\]
The finite Weyl expansion of a polynomial commutator with a position multiplier has first term \(p_\xi\partial_x m_\delta\), and the further odd derivative term involves the third momentum derivative and \(\partial_x^3m_\delta\). Dividing by \(\delta\) leaves the leading normalized expression from
\[
 2\,\operatorname{Op}^w\!\big(\alpha_\sigma(x)\chi'(\delta x^2)x p_\xi\big).
\]
The derivative of \(\alpha_\sigma\) contributes only a bounded-coefficient polynomial of degree at most three, because \(\chi(\delta x^2)/\delta\) is uniformly bounded with its derivatives on the fixed compact derivative support. Similarly the third derivative of \(\chi(\delta x^2)\) divided by \(\delta\) is uniformly bounded with derivatives, and its polynomial factor has degree at most one. Lower-degree terms of \(A\) give first-order commutator polynomials of degree at most three. These contributions vanish by item 3.

Move \(\alpha_\sigma\chi'\) outside the leading normalized polynomial \(W^{-1}(x p_\xi)^w W^{-1}\). Weyl reorderings create degree at most three terms. The commutation with \(W^{-1}\) is controlled by
\[
 [W^{-1},b]=-W^{-1}[W,b]W^{-1}.
\]
For \(b=\chi'(\delta x^2)\) the coefficients in \([W,b]\) are \(O(\sqrt\delta)\) for the first spatial derivative and \(O(\delta)\) for the second, by the derivative assumptions on \(\chi\). Thus \(W^{-1}[W,b]\) is bounded with norm tending to zero. For the sign factor \(\alpha_\sigma\), the operator \(W^{-1}[W,\alpha_\sigma]\) is compact. In fact \([W,\alpha_\sigma]=a(x)D_x+b_0(x)\) for fixed bounded smooth coefficients with bounded derivatives. Reordering gives \(W^{-1}D_x a+W^{-1}(b_0+i a')\), whose factors \(W^{-1}D_x\) and \(W^{-1}\) are compact by item 1 and adjunction. In the product rule
\[
 W^{-1}[W,\alpha_\sigma b]
 =W^{-1}[W,\alpha_\sigma]b+W^{-1}\alpha_\sigma[W,b],
\]
the first term has a fixed compact left factor and the second tends to zero in operator norm, by the preceding derivative bound after reordering its first derivative past \(\alpha_\sigma\). Transfer the adjoint of the fixed compact factor to the expectation's left test vector. It vanishes in \(L^2_t\) on \(v_\delta\), and also on \(\Pi(t)v_\delta\), since composition with the smooth bounded family \(\Pi(t)\) gives a norm-continuous compact family. The multiplier \(b\) and the remaining normalized quartic factor are uniformly bounded. This justifies the sign-factor commutation in both expectations. The leading normalized polynomial itself satisfies
\[
 \left(W^{-1}(x p_\xi)^w W^{-1}
                        -g_o/w_o^2\right)v_\delta\longrightarrow0
                                                        \quad\text{in }L^2_t,
\]
by item 2. Its principal normalized symbol has exactly that value on both pure outgoing directions, because \(p_\xi=g_o x^3\) there.

In the symmetrized expression with \(\Pi\), commuting that projection through the weights introduces the extra term \([W,\Pi]W^{-1}v_\delta\), which tends to zero in \(L^2_t\) since its first factor is bounded and the inverse weight is compact. The normalized commutator \(K_\delta\) is uniformly bounded by the expansions and polynomial splittings above. We conclude that its symmetrized expectation in (2) equals, up to an error tending to zero after time integration,
\[
 \frac{2g_o}{w_o^2}\int \alpha_\sigma(x)\chi'(\delta x^2)
                      \|(\Pi v_\delta)(t,x,\cdot)\|^2\,dx.
 \tag{3}
\]

The damping part of (2) works in the same normalization. Specifically write \(W^{-1}A'M_\delta W^{-1}=(W^{-1}A'W^{-1})(W M_\delta W^{-1})\). The latter factor is \(M_\delta+[W,M_\delta]W^{-1}\). The projection commutator error is compact-normalized as above. The multiplier commutator has longitudinal degree at most one and bounded coefficients, and its normalized factor tends strongly to zero. The normalized \(W^{-1}A'W^{-1}\) acts on \(v_\delta\) asymptotically by the scalar \(d_o/w_o^2\), again by angular concentration and its norm-square symbol. Thus the damping expectation equals
\[
 -\frac{2d_o}{w_o^2}
       \int \alpha_\sigma(x)\chi(\delta x^2)
                         \|(\Pi v_\delta)(t,x,\cdot)\|^2\,dx
\]
up to a vanishing integrated error.

Equations (2)–(3) yield the exact radial distribution identity
\[
 \int\eta(t)\frac{2g_o(t)\chi'(s)-2d_o(t)\chi(s)}{w_o(t)^2}
                   \,d\Lambda_{\Pi,\sigma}(t,s)=0 .
 \tag{4}
\]
It holds on every subsequential limit and for all compact time tests and such radial profiles. The fixed-position sign transition has vanished in the limit, so the measure here uses its actual spatial sign. The normalization and the estimates involve only finite transverse projectors, with constants allowed to depend on \(\Pi\). Taking compactly supported radial tests in the open half-line, disintegrating by the time marginal and using a countable dense set of these tests gives the scalar radial equation \(\partial_s\nu=-\kappa_o\nu\) at almost every time in that marginal. Domination by (1) excludes mass at its radial endpoints. The only normalized finite positive radial solution is \(\kappa_o e^{-\kappa_o s}ds\). Consequently
\[
 \boxed{\displaystyle
 d\Lambda_{\Pi,\sigma}(t,s)=
       \frac{w_o(t)^2}{2g_o(t)}e^{-\kappa_o(t)s}
                       \,ds\,d\mu_{\Pi,\sigma}(t),}
 \tag{5}
\]
where \(d\mu_{\Pi,\sigma}=2d_o w_o^{-2}d(\pi_t\Lambda_{\Pi,\sigma})\).

A countable diagonal subsequence resolves the limits for all single transverse indices and both ends at once. Orthogonality makes the finite-sum projected measures additive. Domination by the scalar total law yields positive measures
\[
 \sum_{n,\sigma}\mu_{n,\sigma}\le \mu .
 \tag{6}
\]
For every chosen subsequence the remaining positive measure represents mass not captured by any fixed transverse index. No uniqueness assertion about each separate subsequence channel is needed in (5)–(6).

## Dynamic boundary distributions and channel bounds

For root \(j=o,i\), fixed transverse index \(n\), and one end \(\sigma\), take the moving reference from the quantum-channel analysis. Write \(r=|x|\), and let
\[
 \varphi(t,x,U_{\rm pos})=\chi_0(r)e^{iy_jx^2/2}
                 r^{-3/2+i\nu_{j,n}(t)}
                  (\phi_{j,n}(t)+r^{-1}\psi_{j,n,\sigma}(t))
\]
on that end, extended by zero elsewhere. Its compensated residual \(F=(A-i\partial_t)\varphi\) is continuous into the Hilbert space, uniformly on \(I\) for each fixed channel. This is the earlier moving reference with the cubic inverse-radius correction, using the positive or negative derivative \(g_j\) as appropriate. Both roots have a negative transverse quadratic near the first transition, as required for this construction. Define the boundary distribution of the actual real weak state by
\[
 B_{j,n,\sigma}=\langle F,u\rangle-i\partial_t\langle\varphi,u\rangle.
\]

Choose a smooth real cutoff \(b(t,s)\) of compact radial support, equal to one near \(s=0\). Let \(q_\delta=b(t,\delta r^2)\varphi\). It is smooth, longitudinally compact, and Schwartz transversely for each \(\delta\), hence a valid time-dependent scale-domain test. Its identity against the shifted path has the residual \(b F+E_\delta\), where
\[
 E_\delta=[A,b]\varphi+(A(t+i\delta)-A(t))b\varphi-i b_t\varphi .
 \tag{7}
\]
The upper shift follows from the adjoint of the lower-shift generator on the test slot. With \(m_\delta^{\rm test}=(\sqrt\delta W)^{-1}E_\delta\), the distributional boundary value equals the limit of \(-\langle m_\delta^{\rm test},v_\delta\rangle\). Indeed \(q_\delta\to\varphi\) and \(b F\to F\) strongly uniformly on \(I\), then the time-integrated strong limit of \(u_\delta\) identifies the other terms of the test identity.

The normalized vector in (7) has the explicit leading form
\[
 m_\delta^{\rm test}
 =\frac{i\sqrt\delta}{w_j}\,\chi_0(r)e^{iy_jx^2/2}
             r^{1/2+i\nu_{j,n}}
                (d_j b(t,\delta r^2)-2g_j b_s(t,\delta r^2))\phi_{j,n}
                 +o_{{\cal H}}(1).
 \tag{8}
\]
The signs are obtained as follows. The leading commutator of \(A\) and \(b\) is \(-ip_\xi b_x\). On the phase graph \(p_\xi=g_j x^3\), \(b_x=2\delta x b_s\), giving the term \(-2i\delta g_j x^4 b_s\). The upper time shift contributes \(+i\delta d_j x^4 b\). The leading weight on this chirp is \(W=w_j x^2\). These give (8) at either sign of \(x\).

For a norm justification, subtract \(\sqrt\delta W\) applied to the displayed leading vector from (7). On the high tail the remaining transverse norms are bounded by a constant times \(\delta r^{3/2}+\delta^2 r^{5/2}\), confined to \(r\le C\delta^{-1/2}\), plus the lower time-cutoff and compact-support terms. To verify the first bound, expand the polynomial Weyl monomials around the derivative of the quadratic chirp. At fixed channel the leading longitudinal derivative costs a factor \(r\), and differentiation of the logarithmic amplitude or of a polynomial coefficient lowers a power. The inverse-radius correction contributes one fewer power. The mixed transverse polynomial terms have longitudinal degree at most two and the cubic has degree one. The derivatives of \(b(t,\delta r^2)\) have their chain-rule factors \(\delta r,\delta,\ldots\). Thus the commutator's order-\(\delta r^{5/2}\) action is exhausted by its leading term just computed. The Taylor remainder of the upper analytic shift has bounded polynomial coefficients of degree at most four multiplied by \(\delta^2\). The leading term of \(W\) on the normalized test is \(w_j r^2\), and its remaining terms also have lower powers. On a fixed compact radial interval all these errors are \(O(\delta)\). The time-cutoff derivative is supported where \(\delta r^2\) is bounded away from zero, with amplitude \(O(r^{-3/2})\).

The elementary oscillator estimate \(\|\langle x\rangle^2W^{-1}\|\le C\) gives by duality \(\|W^{-1}h\|\le C\|\langle x\rangle^{-2}h\|\). Apply this to the preceding difference and divide by \(\sqrt\delta\). Its leading remainder has squared norm bounded by \(C\delta\int_2^{C\delta^{-1/2}}r^{-1}dr\), which tends to zero. The Taylor remainder gives a bound \(C\delta^3\int_2^{C\delta^{-1/2}}r\,dr\), also tending to zero. The time-cutoff and compact terms tend to zero by the same weighted estimate. All estimates are uniform on \(I\), since \(n\) is fixed. This proves (8) including the full Hilbert-norm error.

For the incoming root use the bounded self-adjoint separator
\[
 L_i(t)=\frac{w_i(t)}{(y_i(t)-y_o(t))^2}
       W^{-1/2}(D_x-y_o(t)x)^2W^{-1/2}.
\]
Its degree-zero principal symbol equals zero at the outgoing directions and one at the incoming directions. It acts strongly to zero on \(v_\delta\) in the time-integrated norm. It acts as the identity up to a vanishing Hilbert error on the leading vector in (8) with \(j=i\). This follows directly from its angular localization, which can also be checked without stationary phase. The normalized test has bounded norm and carries asymptotically all its longitudinal position mass at radii tending to infinity. Its transverse vector is fixed index. The norm of \((D_x-y_i x)\) applied to that vector tends to zero by differentiation of the slowly varying radial amplitude in (8), since its squared integral is bounded by \(C\delta(1+|\log\delta|)\). Fixed low-position mass tends to zero, and the coherent-state measurement of the transverse polynomial moments is uniformly bounded. These properties imply that any positive high-phase angular limit lies on the incoming directions. The same bounded normalized-symbol squared-norm estimate used above proves the stated action of \(L_i\). Transferring \(L_i\) to \(v_\delta\) in the pairing gives
\[
 B_{i,n,\sigma}=0
\]
as a distribution on \(I\).

For the outgoing root the leading vector in (8) lies in \(\Pi_n\) and in the chosen spatial end. Its squared norm converges uniformly in time to
\[
 d_b(t)=\frac1{2w_o^2}\int_0^\infty
                     (d_o b-2g_o b_s)^2\,ds .
\]
Here \(\delta r\,dr=ds/2\). Choose \(b_L(t,s)=e^{-\kappa_o(t)s/2}\zeta(s/L)\) with a fixed smooth compact cutoff \(\zeta\) equal to one near zero. The exponential itself is not literally constant near zero, but it has \(b_L(t,0)=1\), with \(\partial_t b_L=O(s)\). The proof of (7)–(8) still applies to this profile. Its time derivative at low \(s\) gives an even smaller weighted remainder, since it carries the factor \(\delta r^2\). Sending \(L\to\infty\) after the shift gives
\[
 d_{b_L}(t)\longrightarrow
 \frac1{2w_o^2}\int_0^\infty 4d_o^2 e^{-\kappa_o s}\,ds
             =\frac{2d_o g_o}{w_o^2} .
\]
For a selected diagonal subsequence of the mode measures and any nonnegative compact time weight \(\eta\), apply Cauchy–Schwarz to the boundary distribution pairing with test \(\eta h\), with the positive mass weight \(2d_o/w_o^2\) on \(\Pi_n v_\delta\) at that end. By (5) its squared-norm time integral tends to \(\int\eta\,d\mu_{n,\sigma}\). Using the inverse weight on (8), then sending \(L\to\infty\), yields
\[
 |\langle B_{o,n,\sigma},\eta h\rangle|^2
 \le \left(\int\eta |h|^2g_o\,dt\right)
                     \left(\int\eta\,d\mu_{n,\sigma}\right).
\]
Hilbert-space duality on an interior compact time interval identifies the distribution with a square-integrable function. Density in the weighted time Hilbert space then gives the positive-measure inequality
\[
 \boxed{\displaystyle
       \frac{|B_{o,n,\sigma}(t)|^2}{g_o(t)}\,dt
                       \le d\mu_{n,\sigma}(t).}
 \tag{9}
\]
This argument applies to every diagonal subsequence of channel measures. Combining (6) and (9) gives a unique all-channel lower bound, independent of the subsequence, \(\sum_{n,\sigma}|B_{o,n,\sigma}|^2/g_o\,dt\le d\mu\). It permits both a high-transverse-mode remainder and a difference between the fixed-channel trace intensity and its channel measure.

## An actual polynomial test sequence with escaping transverse index

The static high-phase estimates and even the exact scalar radial law cannot by themselves bound the unscaled transverse oscillator number. Here is a concrete sequence using the actual outgoing root and its actual transverse eigenfunctions. The sequence below consists of spatial testing vectors, with no differential evolution assumed.

Write \(\delta=R^{-2}\), choose any \(0<\beta_0<1\), and take \(n_R=\lfloor\log R\rfloor\). Fix one end, say \(x>0\). Let \(\chi_1(x/R^{\beta_0})\) be zero for \(x\le R^{\beta_0}\) and one for \(x\ge2R^{\beta_0}\), with a fixed smooth transition. With \(\nu_{o,n}=O(n+1)\) in the moving reference, set
\[
 u_R(t,x)=\chi_1(x/R^{\beta_0})\,
         x^{-3/2+i\nu_{o,n_R}(t)}e^{iy_o(t)x^2/2}
         e^{-\kappa_o(t)x^2/(2R^2)}\phi_{o,n_R}(t)
\]
on this end and zero elsewhere. Put \(v_R=R^{-1}W u_R\). It has the explicit leading vector
\[
 v_R^0=w_o(t)R^{-1}x^2 u_R .
\]
In fact \(\|v_R-v_R^0\|\to0\) uniformly on \(I\). To see this, conjugate \(W\) by the chirp. Its longitudinal leading term is \(w_o x^2\). Its remaining longitudinal terms involve \(x\partial_x\), \(\partial_x^2\) and constants acting on the slowly varying amplitude. Each derivative of that amplitude is bounded by a power of \(n_R+1\), a factor \(x^{-1}\), and a fixed polynomial in \(x^2/R^2\) times the Gaussian amplitude. Cutoff derivatives have the same bound on their transition. The transverse \(W_1\) acting on the normalized \(n_R\)-th eigenfunction has norm \(O(n_R+1)\), by the smooth linear quadratic diagonalization. After multiplication by \(R^{-1}\) all these remaining terms tend to zero because \(\|u_R\|=O(R^{-\beta_0})\). It follows in particular that
\[
 \|v_R\|^2\longrightarrow \frac{w_o(t)^2}{2\kappa_o(t)}>0 .
\]
The exact position radial law of \(v_R^0\) in \(s=x^2/R^2\) tends to \(w_o^2 e^{-\kappa_o s}ds/2\), since \(R^{-2}x\,dx=ds/2\). Its mass after multiplication by \(2d_o/w_o^2\) is \(g_o(t)\,dt\). Thus it has the same radial profile and normalization as (1), for this nonzero chosen time marginal.

The angular measure of this sequence is supported on the outgoing ray in the limit. For example the transverse coherent-state second moments are \(O(n_R+1)\), while the longitudinal position support lies above \(R^{\beta_0}\). The expectation of \((D_x-y_o x)^2\) on \(v_R^0\) is bounded and in fact tends to zero, by the same amplitude derivative calculation. Coherent-state smoothing adds only bounded covariance terms to these quadratic moments. Its position marginal differs from that of \(v_R^0\) by fixed-width Gaussian convolution, which loses vanishing mass below half the support radius. These estimates and Chebyshev's inequality show that the transverse angle and the normalized outgoing momentum error tend to zero in measure. The position radial law persists under the same convolution because its width in \(x/R\) tends to zero.

The normalized action estimates also hold for this spatial test sequence. After conjugating by \(e^{iy_o x^2/2}\) the pure longitudinal quartic has no \(x^4\) term, and begins \(g_o x^3D_x\) with Weyl ordering. Its other terms have \(x^2D_x^2,xD_x^3,D_x^4\). The transverse coupling begins \(x^2 B_o^w\), and all the other terms have longitudinal degrees at most those stated in the moving channel proof. The ladder formulas bound any fixed transverse polynomial of degree \(d\le4\) on \(\phi_{o,n_R}\) by \(C(n_R+1)^{d/2}\). Differentiating the slowly varying radial factor as above shows
\[
 \|A(t)u_R\|\le C(n_R+1)^4 R,\qquad
 \|\langle x\rangle^{-2}A(t)u_R\|\le C(n_R+1)^4 R^{-\beta_0}.
\]
For the first derivative term \(x^3D_x\) the longitudinal power after taking an amplitude derivative is \(x^2\), and all other terms have at most that power. The Gaussian integrals with \(x^2u_R\) have norm \(O(R)\). The \(x^{-2}\)-weighted version is precisely the preceding \(u_R\) bound with fixed polynomial Gaussian factors. Cutoff derivatives give the same power bounds. In particular \(\delta A u_R\to0\), and
\[
 W^{-1}A W^{-1}v_R=R^{-1}W^{-1}A u_R\longrightarrow0
\]
by the weighted inverse-oscillator estimate used for (8). Low fixed occupation projections of \(v_R\) vanish by its escaping position support and the norm error \(v_R-v_R^0\). These estimates hold uniformly on compact strictly postcritical intervals.

Nevertheless every fixed outgoing transverse projection annihilates \(v_R^0\) once \(n_R\) exceeds its largest index. The norm error tends to zero, so all the fixed-channel measures of \(v_R\) vanish, although its total radial and angular measure has nonzero mass. The same escape holds for projections onto finitely many physical first-oscillator number states. Indeed the transverse basis is related to the physical basis by a fixed-time metaplectic operator, strongly continuous on the compact time interval. Its adjoint images of finitely many fixed basis vectors form compact sets. Pairings with the weak-null Hermite sequence tend uniformly to zero on those sets. It follows that any positive unscaled first-oscillator occupation moment has a diverging lower bound on this test sequence, by first taking an arbitrary high fixed number cutoff and then \(R\to\infty\).

This sequence establishes a precise static obstruction. It satisfies the normalized action, high-phase angular and radial profile bounds, with coefficients of the actual coupled polynomial. Its unweighted Hilbert norm tends to zero. It is not a solution of the shifted evolution with fixed initial data, and it does not satisfy that evolution's energy balance. It cannot in itself exhibit leakage for a real trajectory.

## The dynamic tightness estimate still required

The new mode decomposition gives a concrete sufficient condition for removing the high-index remainder in (6). It is enough to prove, for a dense set of fixed initial vectors and each compact time weight \(\eta\ge0\),
\[
 \lim_{N\to\infty}\limsup_{\delta\downarrow0}
     \int\eta(t)\left\|
           \left(1-\sum_{n=0}^N\Pi_n(t)\right)v_\delta(t)
                  \right\|^2dt=0 .
 \tag{10}
\]
For example a uniform positive transverse occupation moment of order \(s>0\) on that dense initial class implies (10) by spectral truncation. The uniform shifted energy estimate on differences of initial vectors then extends the result to all Hilbert inputs by approximation. To see this, the time-integrated norm of \(v_\delta[\psi-\psi_0]\) is uniformly bounded by \(C\|\psi-\psi_0\|\) from the linear shifted norm identity. The transverse tail projections have norm at most one. Approximate first by one fixed dense-class input, then increase \(N\), and finally send the initial approximation error to zero. Thus the missing leakage control is a fixed-input dynamical estimate, and need not be uniform over every Hilbert input.

A direct energy route would use the positive outgoing transverse number operator from the diagonalization of \(-B_o(t)^w\), as a time-dependent observable on the shifted trajectory. Its leading mixed commutator vanishes because it commutes with \(B_o^w\). The remaining mixed terms in the exact outgoing shear, however, involve \(x\eta_o C_o\) and \(\eta_o^2D_o\), and the cubic involves \(xT_o\). For the untruncated transverse number these commutators are unbounded transverse operators. The angular localization only controls \(\eta_o/\sqrt W\) in the rescaled dissipation norm. It supplies neither a bound for the unscaled longitudinal factor \(x\eta_o\) against an outgoing transverse moment nor a uniform integrated quadratic-action estimate. A dynamic correction preserving the transverse action through escape, or a graph estimate for the genuine maximal dissipative channel domain, is needed to close this energy route.

Even (10) would identify only the sum of the channel measures with the full dissipation measure. Equality of each trace intensity in (9) requires control of its remaining longitudinal overlap and phase, for example a trace completeness estimate in the moving domain. Exceptional-time norm continuity and all-time composition are left to those further dynamic estimates.

## Replay

The companion Python replay reads the exact two-standing coefficient producer, the frozen and moving channel calculations, and the Laurent physical-symbol producer from the coupled critical packet experiment, each checked by SHA-256. It evaluates the representative strict-postcritical point \(X=0.02746\) with the unit analytic time-change scale there. The pure-root derivatives are computed independently from the Laurent physical symbol and the previously computed root motion. The script checks the mixed quadratic's exact oscillator diagonalization numerically at high precision, including absence of transitions from indices 0, 1, 4 and 9 in the mixed quadratic at the outgoing root. Both root flux derivatives and positive time derivatives are checked.

The outgoing slope is approximately \(6.847547930868\), with \(g_o=0.00016209587102258\) and \(d_o=0.041466074522517\) at that scale. Integrating the residual-test norm in (8) gives approximately \(2.3446871894646\times 10^{-8}\), consistent with \(2d_og_o/w_o^2\). The static profile mass ratios for \(R=25600,2560000,256000000\) are approximately \(0.9747538562,0.9997442413,0.9999974421\), at transverse indices 10, 14 and 19. All eventually lie outside any fixed finite set of indices. These checks concern the finite coefficient identities and spatial radial integrals. The limits for actual shifted trajectories follow from the preceding estimates.

Run the script with Python and its mpmath and SciPy dependencies. From the laboratory repository layout it needs no path arguments. In a separate scratch layout supply the four explicit source script paths using the arguments `--two`, `--channels`, `--moving`, and `--critical`.

[Coupled critical packet experiment](https://github.com/the-omega-institute/trureturing-experiments/issues/2525)
