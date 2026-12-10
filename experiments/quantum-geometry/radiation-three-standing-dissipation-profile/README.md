# Outgoing dissipation measure for three-standing radiation

Use the actual planar standing modes \(1,2,3\), their free oscillator, cubic Wick and quartic Wick interactions, and the analytic increasing clock of positive physical drift. On a compact strict postcritical interval sufficiently close to their first mixed threshold, the lower-shift dissipation measure concentrates on the two antipodal lifts of the outgoing mixed characteristic ray. Its compactified radial profile is exponential with rate given by the physical time derivative divided by the outgoing radial velocity. The same argument in reversed time gives concentration at the incoming ray. The result applies to every fixed Hilbert input and precedes any strict boundary trace saturation theorem.

[Three-standing projective and canonical pole geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/75abb35cf88079d51f1781e61679176d7a3ed3c1/experiments/quantum-geometry/radiation-three-standing-projective-flow/README.md)

## Variational convergence and high-phase defect measure

Use fixed physical quadratures \(\zeta\in\mathbb R^6\), Hilbert space \({\cal H}=L^2(\mathbb R^3)\) and \(W=1+{\cal N}\) with \({\cal N}=\sum_{j=1}^3N_j\). The principal symbol of \(W\) is \(w(\zeta)=|\zeta|^2/2\). Its Weyl symbol differs from this \(w\) by \(-1/2\), which has no effect on the homogeneous principal symbols used below. Write \(A(t)=P(t,\zeta)^w\) in the increasing analytic clock after the affine scalar addition, with quartic homogeneous part \(p\). The proved three-standing positive drift gives
\[
 A'(t)\ge cW^2,\qquad B(t)=W^{-1}A(t)W^{-1},\qquad
 cI\le B'(t)\le CI.
\]
The polynomial coefficients are real analytic in the clock, so \(B\) is norm holomorphic near the strict interval. Here derivatives hold the original physical quadratures fixed. For the Hermitian components \(C_\delta,D_\delta\) of \(A(t-i\delta)\), with \(A=C_\delta+iD_\delta\) at that shift, one has
\[
 C_\delta-A=O_{{\cal V}\to{\cal V}^*}(\delta^2),\qquad
 D_\delta=-\delta A'(t)+O_{{\cal V}\to{\cal V}^*}(\delta^3)
            \le -c_1\delta W^2,\quad {\cal V}=D(W).
\]
Testing the unnormalized drift on coherently translated ground states at \(L\zeta\) and dividing by \(L^4\) gives
\(p_t(t,\zeta)\ge c w(\zeta)^2\).
This is the actual derivative of the time-discounted principal polynomial in fixed canonical coordinates.

For fixed source \(s\) and input \(\psi\), set \(u_\delta(t)=U_\delta(t,s)\psi\), the lower-shift variational solution, and \(v_\delta=\sqrt\delta W u_\delta\). The exact norm identity in the oscillator triple gives
\[
 \sup_t\|u_\delta(t)\|\le\|\psi\|,\qquad
 \int\|v_\delta(t)\|^2dt\le C\|\psi\|^2.                            \tag{1}
\]
The real boundary family \(V(t,s)\) is the unique joint weak total-occupation limit. All subsequent time tests have compact support in a strict postcritical interval and strictly after the fixed source; that source may be earlier in the same analytic drift neighborhood.

We recall the fixed-source boundary and normalized-action facts of the [previous two-standing dissipation proof](https://github.com/the-omega-institute/trureturing-experiments/blob/2d98b62954e5729595636b57ffe56a03cb833a3f/experiments/quantum-geometry/radiation-two-standing-dissipation-profile/README.md), whose hypotheses are the finite-band analytic form and the contraction just verified. For precision, bounded vector-valued common-shift holomorphy gives nontangential strong boundary convergence for almost every real translated ordered pair by the Hilbert-valued Hardy boundary property and Fubini. The continuous weak real limit identifies that boundary. The fixed finite source vectors have uniformly bounded generator images on compact shifted intervals, and the source derivative of their shifted propagators gives a uniform Lipschitz source estimate. Density, contraction and approximation by a countable sequence of full-measure sources extend the nontangential assertion to every fixed source and almost every target. Consequently
\[
                       u_\delta\longrightarrow u=V(t,s)\psi
                         \quad\text{in }L^2_t{\cal H}.             \tag{2}
\]
For finite occupation inputs the analytic derivative identity in the common shift \(z\) is
\[
 \partial_z U_z(t,s)\psi=-iA(t+z)U_z(t,s)\psi
                              +iU_z(t,s)A(s+z)\psi .
\]
It follows in scalar pairings from finite-section holomorphic convergence, with the endpoint action initially in the dual scale. The right source term is Hilbert-valued, as is the holomorphic derivative, so the terminal action on this vector has a Hilbert representative. Subtract the strong boundary value in the Cauchy derivative formula on a circle of radius \(\delta/2\) about \(-i\delta\). At almost every target the circle approaches the boundary nontangentially. Dominated convergence using the uniform Cauchy estimate then proves \(\delta A(t-i\delta)u_\delta\to0\) in \(L^2_t{\cal H}\) for finite inputs. To turn this into the normalized statement, split total occupation at \(\lfloor\delta^{-1/2}\rfloor\). The lower part of \(v_\delta\), augmented by four extra levels, tends strongly to zero by (2): at any fixed occupation it has the factor \(\sqrt\delta\), and above that occupation up to the split the weight \(\sqrt\delta W\) is bounded. Each monomial changes total occupation by at most four. On higher outputs of \(B(t-i\delta)\) use
\[
       B(t-i\delta)v_\delta=\sqrt\delta W^{-1}A(t-i\delta)u_\delta ,
\]
where the outer factor is \(O(\delta)\) on those higher outputs. The \(O(\delta)\) bounded operator difference to \(B(t)\) is harmless by (1). By approximating an arbitrary fixed input with finite occupation vectors and using (1) on the difference trajectories, we obtain
\[
                          B(t)v_\delta\longrightarrow0
                              \quad\text{in }L^2_t{\cal H}.        \tag{3}
\]
All these estimates use finitely many weighted shifts with a uniform degree-four growth bound. They therefore retain the full three-oscillator Hilbert space.

The positive measures
\[
             d\mu_\delta=2\langle v_\delta,B'(t)v_\delta\rangle dt
\]
have a unique local weak limit \(\mu\). Indeed the norm identity, the order-\(\delta^3\) error in \(D_\delta\), and (2) identify \(\mu=-\partial_t\|u(t)\|^2\) as a distribution in time; the bound (1) controls its mass.

Put \(L=|\zeta|\), \(\Omega=\zeta/L\in S^5\), and compactify \(Y=\delta L^2\) in \([0,\infty]\). The measure \((2\pi)^{-3}|\langle g_\zeta,v_\delta(t)\rangle|^2d\zeta\,dt\), with normalized physical coherent states \(g_\zeta\), has mass bounded by (1). Push it forward to \((t,Y,\Omega)\) and take a weak measure limit \(\Lambda\) along any subsequence. The mass at each fixed bounded physical phase region tends to zero: its coherent-state operator is trace class, while fixed finite occupation parts of \(v_\delta\) vanish in integrated norm and the full mass is bounded. In particular every uniformly bounded negative-order Shubin Weyl symbol family has expectation tending to zero on \(v_\delta\) in integrated time. To justify this, split at a large physical phase radius. The exterior order-zero seminorms are uniformly small by the negative order. In the bounded interior the smooth symbol family has precompact Hilbert–Schmidt operators, since compactly supported symbols with uniform derivatives are precompact in \(L^2\). Approximate those operators by finite occupation matrices and use the preceding vanishing.

For a uniform order-zero Shubin symbol family, anti-Wick and Weyl expectation against \(v_\delta\) agree asymptotically, since their symbol difference is a uniform order \(-2\) family by Gaussian convolution and cancellation of the first moment. Thus a bounded order-zero symbol whose exterior part is a pullback of a continuous function on the compactification is tested in the limit by \(\Lambda\). The standard global Weyl product estimates give the principal symbol \(p/w^2\) for \(B\) modulo order \(-1\) (the full cubic is included in this remainder), and similarly \(p^2/w^4\) for \(B^2\). From (3) the measure is supported on
\[
                       p(t,\Omega)=0.
\]
The time marginal obeys
\[
 \int a(t)\,d\mu=\int a(t)\,\frac{2p_t(t,\Omega)}{w(\Omega)^2}\,d\Lambda .
                                                                    \tag{4}
\]
These statements include both radial endpoints. They do not require trace or domain completeness of the real boundary dynamics.

## Moving symplectic chart in fixed physical quadratures

On a compact strict interval sufficiently close to the first mixed threshold, use the exact symmetric-pole canonical coordinates of the preceding projective flow result. Denote their real symplectic basis matrix by \(S(t)\), mapping chart coordinates to fixed physical \(\zeta\), and write the chart as \((R,\xi,U)\) with two transverse pairs \(U\). Put \(y=\xi/R,\ Z=U/R\). The frozen canonical polynomial has
\[
 \widetilde p(t,R,\xi,U)=R^4 F(t,y,Z),\qquad
 p(t,\zeta)=\widetilde p(t,S(t)^{-1}\zeta).
\]
The characteristic directions all lie in this chart with \(|R|/|\zeta|\) uniformly separated from zero on a compact strict interval. Both signs of \(R\) occur. The two radial poles are \(y=-r(t),Z=0\) and \(y=r(t),Z=0\), with \(g_o(t)=F_y(t,-r,0)>0>g_i(t)=F_y(t,r,0)\). The earlier proof established the exact factorization of \(F\) in the linear-transverse and zero-transverse blocks, and in particular on \(F=0\),
\[
                         r^2-y^2\asymp |Z|^2,\qquad
 b=-4F+Z\cdot F_Z\le-c_I|Z|^2.
                                                                    \tag{5}
\]
Here \(b\) is the scaled slope derivative. All quantities are smooth on compact strict intervals, including the basis completion. Ordinary physical time \(t\) here is the increasing analytic clock, so the stationary symplectic chart is composed with that analytic clock as a smooth chart. The positive scalar multiplying the physical quartic by the discount does not change its ray locations, and is included in \(F\) and \(g_o,g_i\).

For the measure use the radial chart variable \(x=\delta R^2\) and write \(w_0=w(\zeta)/R^2>0\) on the angular chart. This is a continuous positive angular function even though the chart is not orthogonal. Set
\[
                    d(t,y,Z)=p_t(t,\zeta)/R^4>0.
\]
The derivative is at fixed physical \(\zeta\), and the lower bound \(d\ge c w_0^2\) follows from the drift. This distinction matters in the moving symplectic chart. Explicitly, with \(K=S^{-1}S'\) and \(\xi_{\rm ch}=(R,\xi,U)\),
\[
 p_t(t,S\xi_{\rm ch})
    =\partial_t\widetilde p(t,\xi_{\rm ch})
                -\nabla\widetilde p(t,\xi_{\rm ch})\cdot K\xi_{\rm ch}. \tag{6}
\]
At either pole \(v=(1,y_*,0)\), \(\nabla\widetilde p=(-y_*g,g,0)\), and \(\widetilde p(t,v(t))=0\). Thus
\[
 d_*=-g\,[\,y_*'+(Kv)_\xi-y_*(Kv)_R\,].
\]
This expression is the fixed-physical derivative written in the moving coordinates. If a metaplectic implementation of \(S(t)\) is applied to a state, its real-time connection is a quadratic operator with bounded coefficients on the compact strict interval. Our proof keeps the generator in the fixed physical coordinates and uses only time-dependent symbol tests. Consequently the connection cannot alter the normalized quartic drift and bracket terms. The explicit time derivative of the moving symbol test is handled below.

At any fixed time the chart is exactly canonical. Euler homogeneity therefore gives
\[
                     \{R,p\}=R^3 F_y,\qquad
                     \{y,p\}=R^2 b.
                                                                    \tag{7}
\]
Their signs agree with \(i[P^w,m^w]=\{m,P\}^w+\text{lower}\).

## Normalized observable identity

Choose a smooth angular cutoff \(\alpha(t,\Omega)\) supported in \(R/L\ne0\) and identically one near the entire characteristic lift on the compact time interval. Choose a fixed smooth low-phase cutoff \(\beta(L)\), zero near the origin and one for large \(L\). For a real smooth \(\Phi(t,y)\) and a smooth radial function \(\chi(x)\) with \(\chi(0)=0\), assume \(\chi\) bounded, all fixed \(j\)-th derivatives bounded by \(C_j(1+x)^{-j}\), and \(\chi,\chi',\chi/x\) continuous on the compactified half-line, using \(\chi/x=\chi'(0)\) at zero. Use the symbol test
\[
 m_\delta(t,\zeta)=\beta(L)\alpha(t,\Omega)\chi(\delta R^2)\Phi(t,y).
\]
Extend it by zero outside this angular chart. In fixed physical coordinates the symbols \(m_\delta,\partial_t m_\delta\) are uniformly order zero and \(\delta^{-1}m_\delta\) uniformly order two in the global Shubin calculus. This follows because \(R\) is a smooth linear row in \(\zeta\) and \(y\) a smooth angular ratio on the cutoff support. An angular derivative costs a power of \(L^{-1}\), a derivative of \(\delta R^2\) at most \(C\delta L\), and each bounded weighted radial derivative absorbs the corresponding powers of \(\delta L^2\). The divided estimate uses
\(\chi(x)=O(\min(x,1))\), \(x^j\chi^{(j)}(x)=O(\min(x,1))\) for \(j>0\). A time derivative of the moving \(R^2\) costs only \(O(L^2)\), because the symplectic rows and their time derivatives are bounded on the compact strict interval. Time derivatives of the angular ratios are bounded as angular symbols. In particular both symbols tend to zero on fixed phase compacts with all fixed derivatives. Their order-zero Weyl operators \(M_\delta,\partial_t M_\delta\) tend strongly to zero, by bounded order-zero seminorms and approximation of Schwartz vectors with inverse oscillator weights. They act boundedly on the oscillator triple at fixed strict parameters by the same global composition estimates.

For a variational solution the expectation identity is
\[
 \frac d{dt}\langle u_\delta,M_\delta u_\delta\rangle
   =\langle u_\delta,M'_\delta u_\delta\rangle
       +\langle u_\delta,i[C_\delta,M_\delta]u_\delta\rangle
       +\langle u_\delta,(D_\delta M_\delta+M_\delta D_\delta)u_\delta\rangle .
\]
The form identity follows from the Hilbert triple product rule or from simultaneous finite occupation approximations in \(L^2{\cal V},L^2{\cal V}^*\). Multiply by a compact smooth time test and integrate. The time-distribution term and \(M'_\delta\) term tend to zero by (2), uniform boundedness and strong-zero multipliers. This includes the explicit moving-chart derivatives. The replacements \(C_\delta\to A\) and \(D_\delta\to-\delta A'\) cost respectively \(O(\delta)\) and \(O(\delta^2)\) in integrated form by (1). After conjugating the remaining terms with the two inverse oscillators to act on \(v_\delta\), the principal symbols are
\[
 \delta^{-1}W^{-1} i[A,M_\delta] W^{-1}\ \leadsto\
             \frac{\{m_\delta,p\}}{\delta w^2},\qquad
 -W^{-1}(A'M_\delta+M_\delta A')W^{-1}\ \leadsto\
                        -\frac{2p_t m_\delta}{w^2}.
\]
Their remainders are uniformly of negative order. For the divided commutator use the order-two bound on \(m_\delta/\delta\): the quartic bracket has order four, the cubic bracket order three and the third Moyal terms lower order. The two inverse oscillator factors reduce by four. The damping products use the order-zero bound on \(m_\delta\), so the actual cubic contributes order \(-1\) after normalization. Lower Wick terms are treated by the same estimates. This gives an exact control of the full actual polynomial's lower terms in the limit.

The low-phase cutoff derivatives vanish by the fixed-phase compactness property. The angular cutoff derivatives vanish on the characteristic measure support. Thus the normalized form identity, by (7), gives
\[
 \boxed{\displaystyle
 \int a(t)w_0^{-2}
       \left[2F_y\chi'(x)\Phi+
            \frac{\chi(x)}x b\,\Phi_y-2d\,\chi(x)\Phi\right]d\Lambda=0 .
 }                                                                 \tag{8}
\]
The radial derivative in the first term uses
\(\{\delta R^2,p\}=2\delta R^4 F_y\), and the second term uses \(\{y,p\}=R^2 b\). All normalized terms are continuous at the radial endpoints. The chart on the characteristic compact support permits the radial pushforward by \(x=Y(R/L)^2\). We denote the resulting measure by the same \(\Lambda\).

## Angular concentration on the outgoing pole

The characteristic slope ranges from \(-r(t)\) to \(+r(t)\) by (5), and \(b<0\) off the poles. The set of characteristic angles with \(F_y\ge0\) stays uniformly separated from the incoming pole on the compact strict time interval, since \(g_i<0\) there. Thus on that set \(r-y\ge d_I>0\). The equivalence in (5) now gives
\[
               b\le-c'_I(y+r)\quad\text{where }F_y\ge0 .
\]
Choose a fixed positive integer \(m\) so large that \(m c'_I>2\sup |F_y|\) on the compact characteristic set. Use
\(\Phi=(y+r)^m,\ \chi(x)=x/(1+x)\).
Where \(F_y\ge0\) and \(y>-r\), this gives
\[
       b\Phi_y+2F_y\Phi
                 \le(y+r)^m(-m c'_I+2F_y)<0.
\]
Because \(x\chi'(x)\le\chi(x)\), the commutator portion of (8) is strictly negative at every finite radial value \(x\ge0\) in this region. At zero the limiting ratios are both one. Where \(F_y<0\) and \(y>-r\) the first term is strictly negative at finite \(x\) and the angular term is nonpositive. This includes the incoming pole, where \(b=0\). At \(x=\infty\) the derivative terms vanish, and the damping term is strictly negative for \(y>-r\), since \(d>0\) and \(\chi(\infty)=1\). At the outgoing pole \(\Phi=0,\ b=0\), giving zero there. For nonnegative time tests in (8) the integrand is therefore nonpositive everywhere and strict except at the outgoing pole. Positivity of the measure proves its support consists of the two antipodal physical lifts of that pole. This argument needs only the exact slope sign and the two simple pole signs of the three-standing chart.

## Exact radial profile

Let the two outgoing unit directions in fixed physical coordinates be \(\Omega_\sigma(t)\), \(\sigma=\pm1\), and restrict the measure to each of them. Denote the resulting time-radial marginal by \(\Lambda_\sigma(dt,dx)\). Use a smooth angular filter separating the chosen lift from the other, identically one near it. Its derivative terms vanish on the already established angular supports. Equation (8) with \(\Phi=1\) then gives separately
\[
 \int a(t)w_o(t)^{-2}
              [\,2g_o(t)\chi'(x)-2d_o(t)\chi(x)\,]d\Lambda_\sigma=0 ,
                                                                    \tag{9}
\]
where \(w_o=w_0(t,-r,0)\), \(d_o=d(t,-r,0)>0\). Both are the same on the two lifts, by evenness of the homogeneous quartic and of the physical oscillator symbol.

Take increasing radial tests zero below \(L\), one above \(2L\), and with first derivative bounded by \(C/L\). The damping term in (9) bounds the mass above \(2L\) by \(C_I/L\) times the total time-weighted mass, for any nonnegative compact time test. Send \(L\to\infty\) to exclude mass at the infinite endpoint. To exclude the zero endpoint take smooth tests supported in \([0,a]\) with \(\chi(0)=0\), \(\chi'(0)=1\), uniformly bounded first derivatives and sup norm \(O(a)\). All satisfy the symbol conditions for fixed \(a>0\). Dominated convergence in (9) as \(a\downarrow0\) excludes mass at zero by \(g_o>0\).

Disintegrate the remaining measure by its time marginal on the open radial half-line. Countably many dense smooth compactly supported radial tests in (9), then arbitrary time tests, give for almost every time with respect to this marginal the probability measure equation
\[
                         \partial_x\nu=-\frac{d_o}{g_o}\nu .
\]
Multiplication by the exponential integrating factor gives a measure with zero distributional derivative on the connected open half-line, hence a constant times Lebesgue measure. Normalize to the probability law \(\kappa_o e^{-\kappa_o x}dx\), \(\kappa_o=d_o/g_o>0\). Let \(\mu_\sigma\) be the nonnegative time measure obtained from the time marginal of \(\Lambda_\sigma\) by multiplying by \(2d_o/w_o^2\). From (4),
\(\mu_++\mu_-=\mu\). The complete forward subsequential profile is
\[
 \boxed{\displaystyle
 d\Lambda(t,x,\Omega)=\sum_{\sigma=\pm1}
       \frac{w_o(t)^2}{2g_o(t)}e^{-\kappa_o(t)x}
       \,dx\,d\mu_\sigma(t)\,\delta_{\Omega_\sigma(t)}(d\Omega),
       \qquad \kappa_o=\frac{d_o}{g_o}.
 }
\]
The total time measure \(\mu\) is unique by its distributional norm readout. The two signs need a further trace identification to establish uniqueness of their individual time measures. The formula permits time atoms within the strict interval.

In reversed time use the actual analytic generator \(-A(-t)\); its derivative equals \(A'(-t)\) and has the same positive bound. The characteristic sphere is unchanged, while both angular and radial flow signs reverse. In the reversed canonical chart the outgoing pole is the original incoming pole. Equivalently use the slope \(-y\) in the orientation argument, with the sign-adjusted canonical plane at fixed time. The rate in the original physical labels is \(\kappa_i=d_i/|g_i|\), and the weight coefficient is \(w_i^2/(2|g_i|)\), where \(d_i=p_t/R^4\) and \(w_i=w/R^2\) at the original incoming pole. This proves the exact corresponding reverse lower-shift profile, or upper-adjoint profile in the original time labels.

The argument uses only the actual analytic positive drift, normalized high-phase action and exact strict projective geometry. It establishes characteristic dissipation concentration in the full three-oscillator space. The underlying temporal measure may vanish for some inputs. Identifying it with moving physical boundary traces, and proving strict record saturation and exceptional-time closure, remain subsequent operator-domain questions.

## Replay

The replay verifies the canonical radial factors and exponential normalization by exact rational arithmetic. It reconstructs the actual normalized physical principal quartic and the two mixed poles at \(h=X-X_c=10^{-7},10^{-8},10^{-9}\). It obtains \(d\) in two ways, first by differentiating at a fixed physical point and second by implicit differentiation of the pole equations in a fixed canonical chart. The latter includes the motion of the entire pole direction and hence the connection correction in (6). The diagnostic compares the two values with absolute tolerance \(10^{-60}\) at 85-digit working precision. It also evaluates the slope filter ratio \(2F_y(y+r)/(-b)\) at characteristic points with \(F_y\ge0\). The analytic argument above supplies a global exponent on each strict compact interval.

At \(h=10^{-7}\) the outgoing and reversed incoming exponential rates were approximately \(15.1150\) and \(13.9657\), respectively. At \(h=10^{-9}\) they were approximately \(146.1621\) and \(145.0113\). The largest sampled slope filter ratio was below \(0.889\). The drift, radial speed and normalized exponential mass passed on both pole branches at all three readings.

The script uses mpmath and the fixed source scripts and critical seed. Supply their paths with --two, --three, --endpoint, --flow and --critical-seeds when replaying outside the sibling experiment layout.
