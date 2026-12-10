# All-target strong limits and exact loss for three-standing radiation

For the actual interacting three-standing radiation polynomial in the first mixed crossing neighborhood, a positive longitudinal current moves the compact-shell estimates to every strictly postcritical forward target. The common lower shifts converge strongly there and on the incoming branch, including its critical endpoint. The real weak Galerkin limit is a jointly strong continuous forward cocycle, and its loss is the sum of the physical outgoing channel fluxes.

[Longitudinal Hardy and strong trace profiles](https://github.com/the-omega-institute/trureturing-experiments/blob/d6bae4df968bd005297559e157d59c520babd6fb/experiments/quantum-geometry/radiation-three-standing-hardy-temporal/README.md)

## Setting

Work in the increasing analytic positive-drift clock. Write \(A(t)\) for the real physical Weyl generator, \(u_\delta^{\rm ph}(t)=U_\delta(t,s)\psi\) for the lower-shift trajectory, and \(v_\delta^{\rm ph}=\sqrt\delta W u_\delta^{\rm ph}\), with \(W=1+N_1+N_2+N_3\). The known real weak limit is \(V(t,s)\), and the shifted weak limit is this same map at each ordered pair. The scalar pairings of the shifts converge uniformly on compact ordered time pairs. In fact the finite analytic pairings' uniform contraction bound, and their two endpoint derivative formulas on finite occupation vectors, give equicontinuity uniformly in the cutoff and small positive shift. Their endpoint limits therefore identify uniform scalar convergence by compactness. The same generator bounds give the strong short-time estimate on each finite input \(\phi\),
\[
 \|U_\delta(t,s)\phi-\phi\|
 \le (t-s)\sup_{s\le a\le t}\|A(a-i\delta)\phi\|.
 \tag{1}
\]
Variation of constants for a constant finite input proves the estimate, with density extending a uniform short-time modulus to every fixed Hilbert input.

Initially fix a strictly postcritical source, data \(\psi\in D(W)\), and a strict compact interval \(I\) containing that source. In the real moving outgoing pole chart used by the longitudinal Hardy estimate, put \(u_\delta=M(t)^*u_\delta^{\rm ph}\), \(v_\delta=M(t)^*v_\delta^{\rm ph}\), \(W_t=M(t)^*WM(t)\), and \(S^w=1+D_x^2+|U|^{2\,w}\). Here \(U\) comprises the two transverse canonical pairs and \(\eta=D_x\). The actual real generator in this frame is \(P^w=M^*AM-iM^*M'\). Its quartic pure longitudinal derivative starts with \(g(x^3\eta)^w\), with uniform \(g>0\) on \(I\). The stationary pole equations eliminate \(x^4\) and \(x^3U\), and the all-odd cubic restriction is zero. We use the estimates
\[
 \sup_{t\in I,\ t\ge s}\|S^w u_\delta(t)\|^2\le C_I\|W\psi\|^2,
 \qquad
 \int_s^{\sup I}\|v_\delta(t)\|^2\,dt\le C_I\|\psi\|^2 .
 \tag{2}
\]
The strong normalized profile convergence gives uniform integrability of \(\|v_\delta(t)\|^2\) on compact strict interiors after the source. The local loss measures converge in \(L^1\) there to
\[
       \rho(t)=\sum_{\boldsymbol n,\sigma}
                    |B_{o,\boldsymbol n,\sigma}(t)|^2/g(t).
 \tag{3}
\]
Indeed their normalized damping acts asymptotically by \(d_o/w_o^2\) in integrated norm, and the exponential weak profile, now established strongly, has squared radial integral \(w_o^2|B|^2/(2d_o g)\). We use this strict-interior result before addressing exceptional targets.

## Positive position current in the moving frame

Choose a smooth function \(0\le m_L(x)\le1\) of \(|x|/L\), nondecreasing in its argument, zero for \(|x|\le L/2\), one for \(|x|\ge4L\), and with derivative in the radial argument at least a fixed positive constant on \(1\le |x|/L\le2\). Then \(x^3m_L'(x)\ge0\) on both ends, and on that shell \(x^3m_L'(x)\ge cL^2\).

The current in the moving frame is \(i[P^w,m_L]\). This identity includes the connection because the moving symbol is time independent and \(P^w\) includes the connection. More explicitly, the physical observable \(M m_L M^*\) has actual derivative plus physical commutator equal, under conjugation by \(M\), to \(i[P^w,m_L]\). The quartic term \(g(x^3\eta)^w\) contributes exactly the positive multiplication \(g x^3m_L'\). Because \(P\) has total degree at most four, every remaining first-bracket monomial has configuration coefficient \(m_L' x^a\) and normal degree at most \(3-a\), with \(a\le2\). For \(a=2\) the normal factor is at most linear, including any \(x^2\eta A_1\) contribution in gauges that retain it. Pointwise \(|m_L' x^2|^2\le C x^3m_L'\) on its support, since \(0\le x m_L'\le C\). Weyl reordering yields multiplication of the first-order letters, their symmetrizations, and bounded terms from differentiating the coefficient. Consequently Cauchy–Schwarz and Young bound its form by any fixed fraction of \(\langle u,g x^3m_L' u\rangle\) plus \(C\|S^w u\|^2\). For \(a=0,1\), the coefficient and its fixed derivatives are uniformly bounded. Distribute the at-most-three normal letters between the two sides of the form with at most two on each side. All resulting forms are bounded in absolute value by \(C\|S^w u\|^2\). The third Moyal term has \(m_L''' \partial_\eta^3 P\) with at most one polynomial letter. Its coefficient, including a possible factor \(x\), is uniformly bounded and gives the same form estimate. There are no higher Moyal terms for this quartic. Thus on the oscillator graph
\[
       i[P^w,m_L]\ \ge\ \tfrac12 g x^3m_L'-C(S^w)^2
       \quad\text{in form sense}.
 \tag{4}
\]

The action of \(m_L\) on \(D(W_t)\) is uniformly bounded, since its commutator with the quadratic weight contains only a bounded first derivative times an oscillator letter and lower bounded terms. The shifted real correction to \(P^w\) is \(O(\delta^2)\) in oscillator form norm. Its contribution to the current is bounded by \(C\delta^2\|W_tu_\delta\|^2\). The shifted damping anticommutator with \(m_L\) is bounded in absolute form by \(C\delta\|W_tu_\delta\|^2\). The known fixed-positive-shift graph regularity justifies these product rules, or one may use projection in the Hilbert triple directly for this bounded multiplier. For \(F_{\delta,L}(t)=\langle u_\delta(t),m_L u_\delta(t)\rangle\), (2) and (4) therefore give
\[
 F'_{\delta,L}(t)\ge
   cL^2\|\mathbf1_{L\le |x|\le 2L}u_\delta(t)\|^2
                   -C_\psi-C\|v_\delta(t)\|^2 .
 \tag{5}
\]
The constants are uniform in \(L\ge1\) and small shifts. The nonnegative shell term controls the average tail even if no time regularity of the normalized profiles is used. Integrating (5) and summing the resulting estimates on dyadic shells gives
\[
             \int_{s}^{\sup I} F_{\delta,L}(t)\,dt
                         \le C_\psi/L^2 .
 \tag{6}
\]

Now restrict \(t\) to a compact strict interior \(I_0\) after \(s\), and take a larger strict interior to its right. Integrate (5), dropping the shell term, to \(t+\ell\) for \(0<\ell<h\) in that larger interior. Average in \(\ell\), use (6), and use uniform integrability of the normalized dissipation on the larger interior. The result is
\[
 \limsup_{\delta\downarrow0}\ \sup_{t\in I_0}F_{\delta,L}(t)
       \le C_\psi/(hL^2)+C_\psi h+C\,\omega(h),\qquad
       \omega(h)\longrightarrow0 .
 \tag{7}
\]
Take \(h\) small, then \(L\) large, to obtain uniform fixed-time longitudinal tail tightness in the vanishing shift limit.

## Strong all-target convergence and composition

By (2), the remaining spatial tails in the transverse positions are bounded by the two oscillator graph norms. Their squared momenta and the squared longitudinal momentum are uniformly bounded after the real metaplectic transform. Smooth position cutoffs in all three configuration variables and Rellich compactness therefore give precompactness of the truncated families at all times in \(I_0\). Strong continuity of the metaplectic transform on the compact time interval preserves precompactness of their physical images. By (7) and the transverse tails, every sequence \(u_{\delta_j}^{\rm ph}(t_j)\) with \(\delta_j\downarrow0\) and \(t_j\in I_0\) has a norm-convergent subsequence. Its limit at a convergent subsequence of times \(t_j\to t\) is \(V(t,s)\psi\), by uniform scalar convergence and weak continuity of \(V\). In particular \(t\mapsto V(t,s)\psi\) is strongly continuous there. To check this, each state in the sequence of times is the strong limit of a sequence of shifted states at that fixed time, so choose a diagonal sequence approximating them within norms tending to zero and use the same compactness. These two assertions imply convergence uniformly in norm on \(I_0\) for the fixed input.

Approximation by \(D(W)\) inputs and contraction extend the result to every fixed input. Include the source by (1). At a fixed earlier source, choose a strictly postcritical intermediate point just before the target interior where the shifts converge strongly for that fixed input. Such points form a set of full measure by the common-shift boundary argument. Exact shifted composition and the just-proved strong convergence from the intermediate point give strong convergence at every strictly later target. The limit agrees with the weak family at that pair. At strictly subcritical pairs and at the incoming critical endpoint the real family is unitary by the incoming theorem, and weak convergence of contractions to a unitary map is strong on each input by norm comparison. At the exact critical source, (1) controls the short-time limit. A precritical source approaches the endpoint in the incoming unitary, and on the right of the endpoint shifted composition through the critical time reduces to the same short-time modulus on that fixed endpoint datum.

The exact shifted cocycle passes to the strong limits at every ordered triple on the first crossing neighborhood. This gives \(V(t,r)V(r,s)=V(t,s)\). Strong continuity for each fixed target and variable source follows by comparing the adjacent source pair via composition and (1). The fixed-source continuity proved above, comparison of these adjacent source pairs, and the uniform short-time estimates on the diagonal give joint strong continuity on compact ordered squares. Moreover convergence of the common shifts is uniform on compact ordered squares on each fixed vector. For this last assertion, take a convergent pair sequence \((t_j,s_j)\to(t,s)\) with \(t>s\). For all large \(j\), \(t_j\) is later than both sources. If \(s_j\le s\), shifted composition gives
\[
 \|U_{\delta_j}(t_j,s_j)\psi-U_{\delta_j}(t_j,s)\psi\|
            \le\|U_{\delta_j}(s,s_j)\psi-\psi\|.
\]
If \(s_j>s\), the corresponding bound is \(\|U_{\delta_j}(s_j,s)\psi-\psi\|\). Both tend to zero by (1) and density, and the same holds for \(V\). The fixed-source target convergence is uniform near any strict target, as just proved. Near the critical endpoint for a fixed source to its left, choose a subcritical intermediate target close to the endpoint. Shifted composition, strong convergence to the unitary at that intermediate target, continuity of the incoming orbit at the endpoint, and (1) applied to a fixed limiting endpoint vector give the uniform limit on both sides. Within the unitary incoming branch, scalar convergence at moving times and continuity of the unitary outputs imply strong convergence of the contractions. For a diagonal limit use (1) directly. These cases verify the uniform assertion.

Finally the shifted norm identity, (3) and strong convergence at the two ends of each strict interior give the exact squared-loss integral there. The uniform short-time bound and the endpoint norm continuity remove any endpoint atoms at the source and the first critical reading. At every ordered strict target \(t\), for a fixed source \(s\) in the neighborhood, the actual result is
\[
 \|\psi\|^2-\|V(t,s)\psi\|^2
 =\int_{\max(s,t_c)}^t \sum_{\boldsymbol n,\sigma}
                    |B_{o,\boldsymbol n,\sigma}(a)|^2/g(a)\,da .
 \tag{8}
\]
For \(s<t_c\) this uses preservation of the norm on the incoming branch through \(t_c\). For \(t\le t_c\) the forward map is unitary. Time reversal applies exactly the same current and compactness proof on strict intervals to the original incoming ray. It yields strong convergence of the adjoints on such strict ordered intervals, with their loss given by the incoming traces. Extension of this adjoint conclusion to a target at the critical reading in reversed time requires a separate critical complement argument.

## Replay

The companion script enumerates the normal degree and multiplier powers of every configuration-current monomial and checks the two-end sign and absorption identity using rational values. It also executes the pinned exact outgoing radial transport comparison to reproduce the norm balance and tail-averaging inequality. The current and compactness argument above uses the actual three-standing form bounds. When the prior experiment is outside the sibling layout, pass its Python script through --comparison.
