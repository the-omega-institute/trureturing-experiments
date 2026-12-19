# Coupled radiation dissipation concentrates on the pure outgoing rays

Use the actual two-standing scalar modes of wave numbers one and two in the inversion-even marked ADM radiation chart. The Hamiltonian includes the free oscillator, the original cubic Wick term and quartic Wick term at fixed real nonzero interaction coupling. The analytic clock and affine scalar addition of the coupled drift construction give a degree-four Weyl generator with a positive elliptic time derivative. We consider a compact strictly postcritical interval sufficiently close to its first principal transition. The characteristic projective two-sphere has two poles and a strictly decreasing slope off them. For the lower common complex-time shifts we show that the positive rescaled dissipation measure is supported on the two antipodal lifts of the pure outgoing pole, with an explicit exponential radial law. The other directions of the coupled characteristic sphere carry no dissipation measure. This result concerns each fixed initial Hilbert vector and the occupation-limit variational evolution at positive shift.

[Two-mode coefficients and analytic drift](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Projective ray flow](https://github.com/the-omega-institute/trureturing-experiments/issues/2508) · [Single-mode occupation dissipation profile](https://github.com/the-omega-institute/trureturing-experiments/issues/2484)

## Variational setting and strong time-integrated boundary convergence

Let the fixed canonical quadratures be \(Z=(q_1,\xi_1,q_2,\xi_2)\in\mathbb R^4\). The Hilbert space is \(L^2(\mathbb R^2)\) or, by the product Hermite basis, \(\ell^2(\mathbb N_0^2)\). Put \(W=1+N_1+N_2\), exactly the Weyl quantization of \(w(Z)=|Z|^2/2\). Use the antilinear-first inner product and the scale \(\mathcal V=D(W)\subset\mathcal H\subset\mathcal V^*\). Write time as \(t\) in the increasing analytic reparameterization, and let \(A(t)=P(t,Z)^w\) with real polynomial \(P=\sum_{j=0}^4 P_j\) of homogeneous degree \(j\). The principal part is \(p=P_4\). The ordinary time derivative below holds the original quadratures \(Z\) fixed. The analytic positive drift estimate is
\[
 A'(t)\ge cW^2,\qquad B(t)=W^{-1}A(t)W^{-1},\qquad c I\le B'(t)\le C I .
\tag{1}
\]
Coefficients of \(P\) and therefore \(B\) extend holomorphically on a neighborhood of the time interval. It follows that the Hermitian parts of \(A(t-i\delta)\), denoted \(C_\delta,D_\delta\), satisfy
\[
 \|C_\delta-A\|_{\mathcal V\to\mathcal V^*}\le C\delta^2,
 \qquad
 D_\delta=-\delta A'(t)+O_{\mathcal V\to\mathcal V^*}(\delta^3)
              \le -c_1\delta W^2 .
\tag{2}
\]
A coherent state translated to \(LZ\) in phase space tests the degree-four part of (1). Dividing its expectation by \(L^4\) and sending \(L\to\infty\) gives
\[
 p_t(t,Z)\ge c w(Z)^2\quad(Z\in\mathbb R^4).
\tag{3}
\]

Fix a real source \(s\) in the drift interval and \(\psi\in\mathcal H\). The prior complex-shift construction gives contractive variational trajectories \(u_\delta(t)=U_\delta(t,s)\psi\), satisfying \(u'_\delta=-iC_\delta u_\delta+D_\delta u_\delta\) in \(\mathcal V^*\), with \(u_\delta\in L^2_t\mathcal V\cap C_t\mathcal H\) and \(u'_\delta\in L^2_t\mathcal V^*\) at every fixed positive shift. The exact norm identity for the shifted trajectory yields
\[
 v_\delta=\sqrt\delta W u_\delta,\qquad
 \int_s^T\|v_\delta\|^2dt\le C\|\psi\|^2 .
\tag{4}
\]
All time tests below have compact support inside the strict postcritical interval and strictly after the source.

We recall two consequences of common-shift analyticity. First \(u_\delta\to u(t)=V(t,s)\psi\) strongly for almost every \(t\), and hence strongly in \(L^2_t\mathcal H\) on compact forward intervals. Here \(V\) denotes the unique joint weak real occupation limit. To verify the fixed-source assertion, bounded Hilbert-valued holomorphy of \(U_z(t_1,s_1)\psi\) as a function of the common lower shift gives strong nontangential boundary limits for almost every real translation. This is the local Hilbert-valued Hardy property, obtained on a disk from Parseval for the vector Taylor coefficients and the Poisson convergence at Bochner Lebesgue points. The scalar boundary values are the continuous real weak family. Fubini in source and duration gives strong boundary limits on almost every real ordered pair, along the full nontangential approach. Source norm continuity, uniformly on small common lower shifts, follows on finite Hermite inputs from
\[
 \|U_\delta(t,s_1)\phi-U_\delta(t,s_2)\phi\|
 \le |s_1-s_2|\sup_{a\in[s_1,s_2]}\|A(a-i\delta)\phi\|,
 \qquad s_1,s_2\le t.
\]
The finite-band polynomial sends each finite Hermite vector to a bounded finite vector family. Density and contractivity extend equicontinuity to each fixed Hilbert input. Approximate the specified source \(s\) by a countable sequence of full-measure sources. This gives the fixed-source property for almost every target, including nontangential common shifts because the preceding continuity is uniform for the corresponding small real translations. This argument is independent of the number of oscillators.

Second, for a finite Hermite input,
\[
 \delta A(t-i\delta)u_\delta(t)\longrightarrow0
                                  \quad\hbox{in }L^2_t\mathcal H.
\tag{5}
\]
Indeed the holomorphic common-shift derivative is
\[
 \partial_z U_z(t,s)\psi=
 -iA(t+z)U_z(t,s)\psi+iU_z(t,s)A(s+z)\psi ,
\]
where \(U_z(t,s)=U_{-\operatorname{Im}z}(t+\operatorname{Re}z,s+\operatorname{Re}z)\). This identity follows from finite total-occupation approximants by local holomorphic convergence in scalar pairings, initially testing the action against finite Hermite vectors. The right source term is Hilbert-valued, so the dual terminal action is represented by the Hilbert derivative. On the circle of radius \(\delta/2\) about \(-i\delta\) the entire circle tends nontangentially to the real shift zero. Cauchy's derivative formula, subtracting the strong boundary value, gives \(\delta\partial_z U_z(t,s)\psi\to0\) for almost every target. The uniform Cauchy estimate and contractivity allow dominated convergence in time. The additional source term times \(\delta\) vanishes on finite inputs. This proves (5).

The weighted normalized action vanishes:
\[
 B(t)v_\delta\longrightarrow0\quad\hbox{in }L^2_t\mathcal H .
\tag{6}
\]
For finite inputs, split total occupation at \(L_\delta=\lfloor\delta^{-1/2}\rfloor\). The \(v_\delta\) part up to \(L_\delta+4\) tends to zero in time-integrated norm. To see this, first split at a fixed number. There the factor \(\sqrt\delta W\) tends uniformly to zero. Between that number and \(L_\delta+4\), the factor is uniformly bounded, and the strong \(L^2_t\) convergence of \(u_\delta\), followed by increasing the fixed number, controls that part. Each weighted polynomial \(B(t-i\delta)\) shifts total occupation by at most four. Its lower output part is therefore controlled by the vanishing lower input part. On higher outputs use
\(B(t-i\delta)v_\delta=\sqrt\delta W^{-1}A(t-i\delta)u_\delta\)
and \(\|\sqrt\delta W^{-1}\|\le C\delta\) there, together with (5). The operator difference \(B(t)-B(t-i\delta)=O(\delta)\) gives (6). For arbitrary fixed inputs approximate by finite Hermite vectors in (4), noting that the difference of trajectories satisfies the same energy estimate with the difference input. Thus (6) extends to every fixed \(\psi\).

In particular the total dissipation measures
\[
 d\mu_\delta(t)=2\langle v_\delta,B'(t)v_\delta\rangle dt
\tag{7}
\]
are positive and have a unique weak limit on compact time interiors. The norm identity and (2) identify it with \(-\partial_t\|u(t)\|^2\) in distributions by the strong time-integrated convergence. This proves uniqueness of \(\mu\) as a positive locally finite measure without choosing the real pointwise norm at exceptional times. Formula (4) gives uniform total mass on the forward interval.

## Phase-space compactification and symbol estimates

Write \(Z=L\Omega\), \(L=|Z|>0\), \(\Omega\in S^3\), and introduce \(Y=\delta L^2\in[0,\infty]\), with the compactified half-line topology. Let \(g_Z\) be the normalized, coherently translated Gaussian ground state of the two canonical oscillators. Its resolution of the identity uses phase measure \((2\pi)^{-2}dZ\). On a compact time interval the positive measure
\[
 (2\pi)^{-2}|\langle g_Z,v_\delta(t)\rangle|^2dZ\,dt
\tag{8}
\]
is pushed forward to the compact space in \((t,Y,\Omega)\). The angular value at \(Z=0\) can be chosen arbitrarily, since this is a Lebesgue null set. Its mass is exactly \(\|v_\delta\|_{L^2_t\mathcal H}^2\) by the coherent-state resolution. All subsequences have weakly convergent measure subsequences. Denote any limit by \(\Lambda\). At every fixed occupation cutoff the \(v_\delta\) projection tends to zero strongly in \(L^2_t\mathcal H\) by (4) and the factor \(\sqrt\delta\). It follows that the mass in each bounded physical \(Z\)-set tends to zero. Indeed integration there in (8) is expectation of a compact positive anti-Wick operator. For a bounded measurable finite-volume set the operator is an integral of rank-one coherent projections of finite trace. Approximation by finite occupation projections proves the vanishing expectation.

We give the needed uniform symbol calculus explicitly. Write \(\Gamma^m\) for the global Shubin symbols obeying \(|\partial_Z^\alpha a|\le C_\alpha\langle Z\rangle^{m-|\alpha|}\). We use the Weyl composition calculus, its order-zero boundedness, and the inverse-oscillator symbol \(W^{-1}\in\operatorname{Op}^w(\Gamma^{-2})\), with principal symbol \(1/w\) away from the origin and a lower-order remainder. These statements also apply to bounded families of the symbol seminorms. In the standard Weyl normalization the commutator \(i[P^w,m^w]\) has principal symbol \(\{m,P\}\), with \(\{q_j,\xi_k\}=\delta_{jk}\). For example \(i[D,q]=1\). Products of orders \(m,n\) have principal product and a remainder of order \(m+n-2\), and after the first bracket the commutator remainder has order \(m+n-6\). Polynomial factors here make their primary Weyl expansion finite. These are standard properties of the global Weyl calculus. [Shubin calculus and inverse harmonic oscillator](https://arxiv.org/abs/1306.6866)

Any uniformly bounded family in \(\Gamma^{-1}\) yields expectation tending to zero against \(v_\delta\), uniformly after integration against bounded time cutoffs. For this assertion cut the symbols in physical phase at a fixed large radius \(L_0\). Outside \(L_0\), all order-zero seminorms of the truncated symbols are \(O(L_0^{-1})\), giving a uniformly small operator by order-zero boundedness. Inside \(2L_0\) their symbol family is precompact in \(L^2_Z\) by uniform derivative bounds, so the Weyl operators are precompact in Hilbert-Schmidt norm. Their expectations go to zero by the vanishing fixed occupation projections and (4). Let \(L_0\to\infty\). The same argument applies to all more negative orders. It also handles bounded physical phase contributions to any symbol test.

The anti-Wick operator of an order-zero symbol \(a\) is the integral of \(a(Z)|g_Z\rangle\langle g_Z|\) with the phase measure in (8). Its Weyl symbol is \(e^{\Delta_Z/4}a\) in these normalized quadratures. For a bounded family in \(\Gamma^0\), the difference from \(a\) is a bounded family in \(\Gamma^{-2}\). This follows by Gaussian convolution, Taylor expansion through first order with zero first Gaussian moment, and the derivative bounds on the second-order remainder. The part of the convolution beyond \(\langle Z\rangle/2\) is rapidly decreasing by the Gaussian. Thus expectation of a bounded order-zero Weyl family on \(v_\delta\) agrees asymptotically with its anti-Wick integral. If its high-phase symbol is the pullback \(a(t,Y,\Omega)\) of a continuous function on the compactification, its time-integrated expectations converge along the chosen subsequence to \(\int a\,d\Lambda\). This includes time-dependent symbols with uniform seminorms and a fixed low-phase cutoff.

In particular \(B(t)\) has principal symbol \(p(t,Z)/w(Z)^2\) of order zero, with a remainder in \(\Gamma^{-1}\) from the cubic and lower terms and Weyl composition. Its squared action \(B(t)^2\) has principal symbol \(p^2/w^4\), with the same negative-order remainder bound. By (6) we obtain
\[
 \int {p(t,\Omega)^2\over w(\Omega)^4}\,d\Lambda=0 .
\tag{9}
\]
All such identities are local in time. The positive measure is supported on \(p(t,\Omega)=0\), including at either compactified radial endpoint. Also (7) gives the time marginal identity
\[
 \int a(t)\,d\mu(t)
    =\int a(t){2p_t(t,\Omega)\over w(\Omega)^2}\,d\Lambda .
\tag{10}
\]

## Normalized observable identity

On the characteristic sphere use the two-mode amplitude chart at the fixed reading,
\[
 R=A_2,quad U=(A_1,W_1),\quad z=U/R,\quad r=W_2/R,
 \quad p=K R^4G(z,r),\quad
 G=f(r)+z^TM(r)z+f_X(z).
\]
The amplitude chart is invertible and has a common positive Poisson scale \(\gamma\) in both pairs. The coefficient \(K>0\) includes the analytic time-reparameterization factor. All quantities are smooth in \(t\) on the compact strict interval. Its characteristic directions are covered by this chart and \(|R|/L\ge c_I>0\) on their compact lift to \(S^3\). The radial coordinate for the measure on this chart is \(x=\delta R^2=Y(R/L)^2\); this is continuous on the compactified radial half-line on the characteristic support. We retain the corresponding pushforward of \(\Lambda\) to \((t,x,\Omega)\) with the same notation. Put \(a=\gamma K\) and \(w_0=w(Z)/R^2>0\) on the chart. The time drift coefficient is \(d(t,z,r)=p_t(t,Z)/R^4\ge c w_0^2\). In particular \(d\) is computed with the quadratures fixed before taking the derivative, not by differentiating \(G\) at fixed moving amplitude coordinates.

The rescaled classical equations, with Hamilton velocity convention \(\dot m=\{m,p\}\), give
\[
 {\{r,p\}\over aR^2}=b=-4G+z\cdot G_z,
 \qquad \{R,p\}=aR^3G_r .
\tag{11}
\]
They apply to both signs of \(R\). On \(G=0\), \(b=2z^TMz+4f_X(z)\le0\), with equality exactly at the two poles \(z=0,r=r_\pm\). Set \(g_o=f'(r_-)>0>f'(r_+)=g_i\).

Choose a smooth angular cutoff \(\alpha(t,\Omega)\) with support within the chart \(R/L\ne0\), equal to one near the entire lifted characteristic sphere, and a smooth physical-phase cutoff \(\beta(L)\) vanishing near zero and equal to one at high \(L\). Such choices have bounded time and angular derivatives on compact strict intervals. Use any smooth real \(F(t,r)\) on this compact angular support and a smooth real \(\chi(x)\) with \(\chi(0)=0\), bounded, and for each \(j\ge0\) the derivative bounds
\[
 |\chi^{(j)}(x)|\le C_j(1+x)^{-j},\quad x\ge0,qquad
 \chi'(x),\ \chi(x)/x\ \hbox{continuous on }[0,\infty].
\]
We also require \(\chi(x)\) continuous at infinity, as for the tests used below. The quotient at zero is defined by \(\chi'(0)\). The time-dependent observable is \(M_\delta=m_\delta^w\), with
\[
 m_\delta(t,Z)=\beta(L)\alpha(t,\Omega)\chi(\delta R^2)F(t,r).
\tag{12}
\]
Extend it by zero outside the angular support. The symbols \(m_\delta,\partial_t m_\delta\) are uniformly in \(\Gamma^0\), and \(\delta^{-1}m_\delta\) is uniformly in \(\Gamma^2\). Indeed the angular derivatives of \((R/L,r)\) have successive decay \(L^{-1}\), and \(R^2\asymp L^2\) on the support. Each derivative of the radial argument costs at most a factor \(\delta L\), or a second derivative \(O(\delta)\), and the bounded weighted derivatives of \(\chi\) absorb powers of \(\delta L^2\). For the stronger divided bound use \(\chi(x)=O(\min(x,1))\) and \(x^j\chi^{(j)}(x)=O(\min(x,1))\) for \(j\ge1\). The time derivative of the moving quadratic \(R^2\) is \(O(L^2)\); the same radial derivative estimates apply. The fixed cutoffs remove the low-phase singularities. In particular the operators are uniformly bounded on \(\mathcal H\) and on \(\mathcal V\), the latter by composing \(WM_\delta W^{-1}\). Both \(M_\delta\) and its time derivative tend strongly to zero pointwise in time by convergence on Schwartz functions and uniform boundedness. To see convergence on Schwartz functions, split physical phase into a fixed compact region, where all symbol derivatives tend to zero, and the complementary region, acting on a Schwartz vector through an inverse large power of \(W\). Weyl symbols of \(m_\delta W^{-j}\) are uniformly of negative order, and the far-phase part is arbitrarily small by symbol seminorm estimates. The time derivatives obey the same argument.

The variational expectation identity is
\[
 {d\over dt}\langle u_\delta,M_\delta u_\delta\rangle
 =\langle u_\delta,M'_\delta u_\delta\rangle+
 \langle u_\delta,i[C_\delta,M_\delta]u_\delta\rangle+
 \langle u_\delta,(D_\delta M_\delta+M_\delta D_\delta)u_\delta\rangle.
\tag{13}
\]
All form products use the scale and dual actions. This follows by applying the product rule to finite occupation projections of \(u_\delta,u'_\delta\) and then passing in \(L^2_t\mathcal V,L^2_t\mathcal V^*\), using the bounded scale actions of \(M_\delta,M'_\delta\). Multiply by a compact time test and integrate. The left time-distribution term and the \(M'_\delta\) term vanish as the shift tends to zero, by the strong \(L^2_t\mathcal H\) convergence of \(u_\delta\) and the strong-zero bounded multipliers. Replacing \(C_\delta\) by \(A\) costs \(O(\delta^2\int\|Wu_\delta\|^2)=O(\delta)\). Replacing \(D_\delta\) by \(-\delta A'\) costs \(O(\delta^3\int\|Wu_\delta\|^2)=O(\delta^2)\), using (2) and (4).

After expressing the remaining terms on \(v_\delta\), the self-adjoint normalized form operators have the following principal symbols modulo uniformly negative-order families:
\[
 \begin{split}
 \delta^{-1}W^{-1}i[A,M_\delta]W^{-1}
 &\quad\longleftrightarrow\quad
          {\{m_\delta,p\}\over\delta w^2},\\
 -W^{-1}(A'M_\delta+M_\delta A')W^{-1}
 &\quad\longleftrightarrow\quad
          -{2p_t m_\delta\over w^2}.
 \end{split}
\tag{14}
\]
In fact the divided commutator uses the uniform order-two symbol \(m_\delta/\delta\). Its quartic bracket has order four, its cubic bracket order three, hence after multiplication by the two inverse oscillators the latter is a uniform order \(-1\) remainder. All lower-degree brackets and the third Moyal derivative terms have lower orders. The damping products use the uniform order-zero symbol \(m_\delta\); the cubic is again order \(-1\) after normalization. Inverse and composition corrections reduce order. Form continuity allows these symbol identities, initially on Schwartz vectors, to be used in (13). This controls the actual cubic and all Wick-to-Weyl lower terms with the same negative-order argument as above.

On the high-phase characteristic support the angular cutoff is identically one. The cutoff derivative terms in (14) contribute zero against \(\Lambda\) by (9), and the bounded physical-phase cutoff terms vanish by the compactness argument. Formula (11) then gives exactly
\[
 \boxed{\displaystyle
 \int \eta(t)\, w_0^{-2}
 \left[
 a\left(2G_r\chi'(x)F+{\chi(x)\over x}b F_r\right)
       -2d\chi(x)F\right]d\Lambda=0 .
 }\tag{15}
\]
Here \(G_r,b,F,F_r,w_0,d\) are evaluated on the characteristic directions. All terms in the bracket have continuous radial limits at zero and infinity. For the radial derivative note that \(\{x,p\}=2a\delta R^4G_r\). This yields the coefficient \(2aG_r\chi'\) after dividing by \(\delta w^2\). For the slope derivative the same division gives \(a\chi b/(xw_0^2)\). Since the origin and angular transitions are cut off, the pullback symbols used here extend as continuous compactification tests on the global \((Y,\Omega)\) space. In particular \(R/L\) is bounded away from zero throughout their angular support and its boundary neighborhood. This avoids an indeterminate radial limit from directions where \(R=0\).

## Orientation and coupled transverse concentration

On the characteristic sphere \(r_-\le r\le r_+\). Away from the poles, \(f(r)>0\) and \(b<0\). This follows from strict negativity of \(M(r)\) and \(f_X(z)\), since \(f(r)=-z^TM(r)z-f_X(z)\). On the compact slab sufficiently close to the first threshold there are constants \(\kappa_M,C_M>0\) with
\[
 -M(r)\ge\kappa_M1,\qquad \|M_r(r)\|\le C_M,
 \quad f''(r)<0\quad(r_-\le r\le r_+).
\tag{16}
\]
The last inequality follows from the strict local maximum at the critical double root and continuity on the root interval. Therefore, on the characteristic,
\[
 |z|^2\le f/\kappa_M,qquad
 -b=2f-2f_X(z)\ge2f,\qquad
 G_r\le f'(r)+(C_M/\kappa_M)f(r)
       \le {f(r)\over r-r_-}+{C_M\over\kappa_M} f(r)
\tag{17}
\]
for \(r>r_-\). The last step uses concavity and \(f(r_-)=0\). Choose an integer \(m>1+(C_M/\kappa_M)\sup_t(r_+-r_-)\) and use
\(F=(r-r_-)^m\) and \(\chi=x/(1+x)\). Where \(r_-<r<r_+\), (17) implies
\[
 bF_r+2G_r F
 \le-2f(r) (r-r_-)^{m-1}
           \big[m-1-(C_M/\kappa_M)(r-r_-)\big]<0 .
\]
If \(G_r\ge0\), use \(x\chi'\le\chi\) to see that the commutator part of (15) is strictly negative at every finite \(x\ge0\), where the endpoint \(x=0\) uses \(\chi'(0)=\lim\chi/x=1\). If \(G_r<0\), both its terms are nonpositive and at least one strictly negative; at the incoming pole \(b=0\), \(G_r=g_i<0\) and \(F>0\), which gives strict negativity there also. At \(x=\infty\), the damping term is strictly negative whenever \(r>r_-\), since \(d>0\) and \(\chi(\infty)=1\). Every direction except the lifted outgoing pole therefore gives a strictly negative total integrand. At the outgoing pole \(F=0\) and \(b=0\), so the integrand vanishes. Choose nonnegative compact time tests in (15). Positivity of the measure proves that it is supported solely on \(r=r_-,z=0\), on either sign of \(R\). The result excludes all coupled oblique characteristic directions, including the lifted incoming pole. This proof uses strict postcritical separation and the actual coupled slope identity.

## Outgoing radial law

Denote the two antipodal lifts of the outgoing pole by \(\Omega_\sigma(t)\), \(\sigma\in\{-1,1\}\). The smooth chart permits an additional smooth angular filter equal to one near either chosen lift and zero near the other. Its derivative terms vanish on this support. Along either lift \(G_r=g_o>0,b=0\); the constants \(w_0(t)\) and \(d_o(t)=p_t(t,Z)/R^4\) are the same on the two lifts because the principal polynomial is even. Equation (15) with \(F=1\) implies separately for either marginal \(\Lambda_\sigma(dt,dx)\)
\[
 \int\eta(t)\,{1\over w_0(t)^2}
       \big[2a(t)g_o(t)\chi'(x)-2d_o(t)\chi(x)\big]
        \,d\Lambda_\sigma=0 .
\tag{18}
\]
Take smooth increasing cutoff tests zero below \(L\), one above \(2L\), and derivative bounded by \(C/L\). They satisfy the symbol hypotheses for each fixed \(L\). With nonnegative time tests the damping term bounds the measure above \(2L\) by \(C_I/L\) times its full time-weighted mass. Sending \(L\to\infty\) excludes mass at infinity. Next use smooth cutoff tests supported in \([0,\epsilon]\), with \(\chi(0)=0,\chi'(0)=1,\|\chi\|_\infty=O(\epsilon)\) and uniformly bounded first derivatives in this limiting family. For each fixed \(\epsilon\) the symbol hypotheses hold. Dominated convergence in (18), then \(\epsilon\downarrow0\), excludes mass at zero.

On \(0<x<\infty\), disintegrate each finite measure by its time marginal. Apply (18) to a countable dense set of smooth radial compact-support tests, then arbitrary compact time tests. For almost every time with respect to the time marginal, the radial probability law satisfies in distributions \(\partial_x\nu=-\kappa\nu\), where
\[
 \kappa(t)={d_o(t)\over a(t)g_o(t)}>0.
\]
Multiplication by \(e^{\kappa x}\) makes its derivative vanish on the open half-line. The only probability law is \(\nu(dx)=\kappa e^{-\kappa x}dx\). Combining with the time dissipation normalization (10), define the nonnegative measures
\(d\mu_\sigma=2d_o w_0^{-2}d(\pi_t\Lambda_\sigma)\). The exact profile is
\[
 \boxed{\displaystyle
 d\Lambda(t,x,\Omega)=
 \sum_{\sigma=\pm1}{w_0(t)^2\over2a(t) g_o(t)}
        e^{-\kappa(t)x}\, dx\,d\mu_\sigma(t)\,
           \delta_{\Omega_\sigma(t)}(d\Omega),\qquad
 \mu_++\mu_-=\mu .
 }\tag{19}
\]
In particular the summed radial profile and its unique time normalization are the same for every subsequential compactification limit. If the sign-split time measures differ among subsequences, their sum still equals \(\mu\). We make no uniqueness claim for the split in the absence of an additional trace theorem. Formula (19) permits temporal atoms on strict intervals. At a source before the first threshold, the previously proved unitary incoming endpoint also ensures that there is no dissipation up to that endpoint. The analysis here is local on the simple-root postcritical interval.

## Scope and global escape obstruction

The characteristic concentration result holds without a description of a moving maximal operator domain. It also does not require the hard real cutoff paths to converge strongly. A positive measure supported on the pure outgoing ray can have zero mass for a given source. In the actual two-mode problem, the pure first-mode plane is invariant under the frozen homogeneous quartic, because the interaction is block biquadratic. Its homogeneous Hamiltonian is strictly negative elliptic below the first-mode threshold. Every nonzero level in this plane is a compact smooth closed periodic orbit. The integral of \(\{m,p\}\) over this period is zero for any smooth single-valued real test function \(m\). Consequently a strictly positive lower bound for a principal escape commutator throughout an occupation annulus containing such an orbit is impossible. This explains the restriction of (19) to characteristic concentration and leaves full high-total-occupation smoothing, compactness of the coupled real evolution, exceptional-time composition and the size of the forward norm defect for the critical source as separate questions.

## Exact coefficient replay

The accompanying script uses the pinned two-standing coefficients, the single-standing root polynomial and the interval arithmetic replay. At \(X=0.02746\) it verifies strict concavity of \(f\) and certifies uniform negative mixed-matrix and derivative bounds on the rational bracket for both real slopes. In this example the estimate (17) allows \(m=2\). It also checks the radial coefficient and sign identity for the normalized commutator and the probability normalization using the explicit rational pole inequalities. These coefficient tests are finite checks of the hypotheses of the continuum phase-space argument above.
