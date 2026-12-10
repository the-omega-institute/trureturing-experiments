# Strict norm loss for an actual radiation weak Galerkin trajectory

Consider the actual one-standing-mode quartic of the inversion-even marked ADM radiation model, in its fixed curvature oscillator chart at fixed nonzero real coupling. Work on a compact interval strictly inside the short first postcritical interval where the positive drift estimate holds. The real hard occupation sections have a unique joint weak operator limit. Its lower complex time shifts give a positive dissipation measure, and angular localization and orientation of that measure imply a one-way dynamic boundary distribution. [Complex-shift uniqueness](https://github.com/the-omega-institute/trureturing-experiments/issues/2476) · [Dissipation measure](https://github.com/the-omega-institute/trureturing-experiments/issues/2478) · [Angular localization](https://github.com/the-omega-institute/trureturing-experiments/issues/2481) · [Outgoing radial orientation](https://github.com/the-omega-institute/trureturing-experiments/issues/2484) · [One-way trace](https://github.com/the-omega-institute/trureturing-experiments/issues/2486) · [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2488)

For each strictly postcritical source time \(s\) in this interval we construct a specific nonzero Hilbert-space input whose weak limiting trajectory has strictly smaller norm at every sufficiently close later time. The squared norm loss has a positive linear lower bound to leading order in the time increment. At each such fixed target some finite Hermite input also has strict norm loss. Moreover a fixed finite Hermite input can have positive dissipation and nonzero outgoing trace on a sufficiently short forward interval. The proof comes from the explicit moving outgoing tail, its strongly convergent forced lower-shift approximation, and the preceding sharp trace bound by the dissipation measure.

## Setting

Use the reparameterized real time \(t\) and scalar phase of the complex-shift construction. Fix one parity sector, with physical occupations \(n=2k+\varepsilon\), \(\varepsilon\in\{0,1\}\). Its Hilbert space is \(\ell^2(\mathbb N_0)\), and \(W\) multiplies a coordinate by \(1+2k+\varepsilon\). Work on a compact interval \([s,T]\) within the region of two separated simple unit roots, with some margin in the analytic drift region. The Hamiltonian row has coefficients
\[
 (A(t)u)_k=\sum_l A_l(t,k)u_{k+l},\qquad
 A_l(t,k)=\alpha_l(t)k^2+\beta_l(t)k+O(1)
\]
with finitely many shifts and uniform differentiated expansions, obtained from the actual four Wick occupation factors. Negative indices are absent. Put
\[
 p(t,\theta)=\sum_l\alpha_l(t)e^{il\theta},\qquad
 Q(t,\rho)=\sum_l\beta_l(t)\rho^l .
\]
The two real characteristic angles \(\theta_j(t)\), \(j=o,i\), obey \(p(t,\theta_j(t))=0\), with \(p_\theta(t,\theta_o)>0>p_\theta(t,\theta_i)\). Set \(\rho_j=e^{i\theta_j}\). Partial derivatives of \(p\) are taken with the other coordinate fixed. Along either ray \(p_t>0\), since the normalized form operator \(W^{-1}A(t)W^{-1}\) has positive time derivative and its high-occupation angular symbol is \(p/4\).

Use the earlier dynamic tails
\[
 \nu_j(t)=-\frac{\operatorname{Re}Q(t,\rho_j)+\dot\theta_j}{p_\theta(t,\theta_j)},
 \qquad
 \varphi_j(t,k)=\chi_0(k)e^{ik\theta_j(t)}k^{-1+i\nu_j(t)},\qquad
 R_j(t)=(A(t)-i\partial_t)\varphi_j(t).
\]
The fixed mask \(\chi_0\) vanishes on the first several rows and equals one at large \(k\). The tails and residuals are continuous in the Hilbert norm, with residual bound \(C(1+\log k)/k\). This follows from the cancellation between the spatial coefficient of order \(k\) relative to the tail and the derivative of the moving phase. All these statements concern the reparameterized generator. Its time change multiplies the two leading row coefficients and the angular velocity by the same positive factor, so its logarithmic exponent is the pullback of the original radiation exponent. [Dynamic boundary distributions](https://github.com/the-omega-institute/trureturing-experiments/issues/2463)

Let \(V(t,r)\) be the unique real weak family. It is contractive and jointly weakly continuous, with \(V(r,r)=1\). For a source vector \(f\) at any \(r\in[s,T)\), the trajectory \(w(t)=V(t,r)f\) satisfies the finite-coordinate Schrödinger identities and its dynamic boundary distributions
\[
 B_j[w]=\langle R_j,w\rangle-i\partial_t\langle\varphi_j,w\rangle
\]
on \((r,T)\). We use the Hilbert product antilinear in its first argument. The one-way boundary result gives \(B_i[w]=0\) and the sharp positive measure domination
\[
 \frac{|B_o[w](t)|^2}{p_\theta(t,\theta_o(t))}\,dt
       \ \le\ d\mu_{r,f}(t),
\tag{1}
\]
where \(\mu_{r,f}\) is the lower-shift dissipation measure of this trajectory. Its total mass on \((r,T)\) is at most \(\|f\|^2\). In particular
\[
 \|B_o[V(\cdot,r)f]\|_{L^2((r,T),dt/p_\theta)}
             \le\|f\| .
\tag{2}
\]
Here and below \(p_\theta\) in a time weight denotes its positive outgoing value. Although initially obtained locally away from the source, (2) holds up to either endpoint by monotone convergence of the integrals. Joint weak continuity of the trajectory and strong continuity of the tails guarantee that the scalar pairing with the tail tends to its prescribed initial value as \(t\downarrow r\).

## A manufactured outgoing tail for the complex-shift equation

For the outgoing ray write
\[
 \vartheta(t)=\frac{p_t(t,\theta_o(t))}{p_\theta(t,\theta_o(t))}>0 .
\]
Both numerator and denominator are strictly positive, so \(\vartheta\) is smooth and bounded above and below by positive constants on \([s,T]\). Let
\[
 q_\delta(t,k)=e^{-\vartheta(t)\delta k}\varphi_o(t,k),
 \qquad
 R_\delta(t)=(A(t-i\delta)-i\partial_t)q_\delta(t).
\]
The exponential multiplier is chosen to cancel the leading additional residual of the lower complex shift. We will show
\[
 q_\delta\longrightarrow\varphi_o,qquad
 R_\delta\longrightarrow R_o
          \quad\text{in }C([s,T];\mathcal H).
\tag{3}
\]

To verify the residual estimate put \(\chi(t,x)=e^{-\vartheta(t)x}\), and abbreviate \(e_k=e^{ik\theta_o}k^{i\nu_o}\). The residual difference from \(\chi(t,\delta k)R_o\) is
\[
 [A(t),\chi(t,\delta k)]\varphi_o
 +(A(t-i\delta)-A(t))\chi(t,\delta k)\varphi_o
 -i(\partial_t\chi(t,\delta k))\varphi_o .
\]
On large rows the tail is \(e_k/k\), and its subsequent shift ratio for a bounded shift \(l\) is \(\rho_o^l(1+l/k)^{-1+i\nu_o}\). The spatial commutator term has leading part
\[
 \delta k\partial_x\chi(t,\delta k)e_k
                 \sum_l l\alpha_l\rho_o^l
       =-i\delta k p_\theta\partial_x\chi(t,\delta k)e_k .
\]
The analytic lower coefficient shift equals
\(-i\delta\partial_t\alpha_l(t)k^2+O(\delta k+\delta^2k^2)\).
After multiplication by the tail its leading part is
\(-i\delta k p_t\chi(t,\delta k)e_k\).
Their sum vanishes exactly because \(p_\theta\partial_x\chi+p_t\chi=0\).

The uniform error in each large row is bounded by
\[
 C(\delta+\delta^2 k)e^{-c\delta k}
\]
for some \(c>0\). Indeed the relative tail ratio differs from its limiting phase by \(O(k^{-1})\), the cutoff Taylor remainder is at most \(C\delta^2e^{-c\delta k}\), and the lower-order coefficient contributes the additional \(O(\delta)\) term. Also \(\partial_t\chi=-\dot\vartheta\delta k\chi\), so the last term in the residual difference is bounded by \(C\delta e^{-c\delta k}\). Finitely many initial-mask rows have residual difference \(O(\delta)\), since the bounded shifts and lower complex coefficient differences vary by \(O(\delta)\) there. The sum of the squared large-row bounds is \(O(\delta)\), by comparison of the exponentially weighted sums of \(1\) and \(k^2\) with their integrals. Hence the norm difference from \(\chi R_o\) is \(O(\sqrt\delta)\). The radial multiplier converges strongly to the identity uniformly on compact Hilbert vector families. This proves the residual convergence in (3), and the tail convergence follows in the same manner. The estimates use the actual analytic coefficients and fixed parity normalization.

For each fixed \(\delta>0\) the exponential factor makes \(q_\delta\) square summable with every occupation weight at all times. Its time derivative has this property too, since differentiation of the phase introduces at most a linear factor of \(k\) and differentiation of the logarithmic exponent a logarithmic factor, with bounded coefficients. Thus it belongs to the variational class of the lower-shift equation and satisfies
\[
 i\partial_t q_\delta=A(t-i\delta)q_\delta-R_\delta .
\]
Let \(U_\delta(t,r)\) be the contractive variational evolution at the lower common shift. The resulting Duhamel identity is
\[
 q_\delta(t)=U_\delta(t,s)q_\delta(s)
                    +i\int_s^t U_\delta(t,r)R_\delta(r)\,dr .
\tag{4}
\]
For precision, it can be justified directly by finite occupations. Project the manufactured tail onto \(0,\ldots,K\) and compute its forced equation in that finite space. The extra forcing equals the projected crossing action of its omitted tail. For fixed \(\delta>0\) it tends to zero in \(C([s,T];\mathcal H)\), since it is supported in finitely many terminal rows and is bounded there by a polynomial in \(K\) times the uniform exponential decay. The other forcing and the tail converge in Hilbert norm. The finite variation-of-constants identity then passes to (4) through strong convergence of each shifted propagator at every fixed ordered pair, contraction and dominated convergence. This argument also supplies the strong Hilbert integral without requiring an independent unbounded-generator variation formula.

For the lower-shift limit at real times we know weak convergence \(U_\delta(t,r)f\rightharpoonup V(t,r)f\) for every fixed pair, including exceptional target times, from the analytic scalar boundary result. Use (3), contractivity and dominated convergence of scalar pairings in (4). We get the exact Hilbert-vector identity at every fixed real target
\[
 \boxed{\quad
 \varphi_o(t)
   =V(t,s)\varphi_o(s)+i\int_s^t V(t,r)R_o(r)\,dr .
 \quad}
\tag{5}
\]
The integrand is strongly measurable by joint weak continuity, strong continuity of \(R_o\), and separability of the Hilbert space. Its norm is bounded by \(\|R_o(r)\|\), so the integral exists in Hilbert norm. Passing scalar pairings to (5) determines the vector equality. No composition assertion at an exceptional middle time is used.

## Forced traces and the source-time endpoint

We next bound the outgoing trace of the integral in (5). Write \(R(t)=R_o(t)\), \(w_r(t)=V(t,r)R(r)\) for \(t\ge r\), and
\[
 z(t)=i\int_s^t w_r(t)\,dr .
\]
The finite-coordinate weak equations and joint weak continuity imply \(i\partial_t z=A(t)z-R(t)\) on finite tests. For a test vector of finite support this follows by integration over the ordered triangle and differentiation of its upper endpoint, which uses \(w_t(t)=R(t)\). The remaining derivative is justified by the finite-row bound and continuity. The same argument follows from the integrated weak equations and Fubini without pointwise differentiation in the source variable.

For a forced finite-test solution \(i\partial_t y=A(t)y-R(t)\), define its forced dynamic boundary distribution by
\[
 B_j^{\mathrm{forced}}[y]
     =\langle R_j,y\rangle-\langle\varphi_j,R\rangle
                           -i\partial_t\langle\varphi_j,y\rangle .
\tag{6}
\]
This sign follows from the direct finite test identity with inhomogeneous term \(-R\). In particular it reduces to the previous homogeneous distribution when the inhomogeneous term vanishes.

For each \(r\), set \(a_r(t)=\langle\varphi_o(t),w_r(t)\rangle\), \(d_r(t)=\langle R_o(t),w_r(t)\rangle\), and \(b_r=B_o[w_r]\) for \(t>r\), extended by zero at earlier times. The trace bound (2) gives
\[
 \|b_r\|_{L^2((s,T),dt/p_\theta)}\le\|R(r)\|.
\tag{7}
\]
Here its values at the single time \(r\) are immaterial. The continuous scalar \(a_r\) satisfies \(i a_r'=d_r-b_r\) distributionally on \((r,T)\). Both terms on the right are integrable there by (7), so this pairing is absolutely continuous up to \(r\), with value \(a_r(r)=\langle\varphi_o(r),R(r)\rangle\) by joint weak continuity. For any smooth compactly supported time test \(g\) in \((s,T)\), integration by parts therefore gives
\[
 \int_s^T g(t)b_r(t)dt
  =\int_r^T\big(g(t)d_r(t)+i g'(t)a_r(t)\big)dt
                    +i g(r)\langle\varphi_o(r),R(r)\rangle .
\tag{8}
\]
The last term is the source-time boundary term and is essential for the forced trace calculation.

All expressions on the right are measurable in \(r\), by the stated weak and strong continuities. The smooth time tests are dense in the dual Hilbert space associated to the weighted \(L^2\) norm in (7), since the weight is smooth, positive and bounded above and below on the compact interval. Thus (8), (7), and separability identify \(r\mapsto b_r\) as a strongly measurable vector-valued map into weighted \(L^2\). It is Bochner integrable by (7) and boundedness of \(R\).

Using linearity in the second Hilbert slot, the pairing of the integral trajectory is \(\langle\varphi_o(t),z(t)\rangle=i\int_s^t a_r(t)dr\). Inserting this and the expression for \(\langle R_o,z\rangle\) in (6), and integrating against a compact time test, we obtain
\[
 B_o^{\mathrm{forced}}[z]=i\int_s^T b_r\,dr
                         \quad\hbox{in distributions on }(s,T).
\tag{9}
\]
For example, multiplying (8) by \(i\) and integrating in \(r\) produces the contribution \(-\int_s^T g(r)\langle\varphi_o(r),R(r)\rangle dr\) from its endpoint term. This is exactly the subtraction in (6). The remaining two terms are the pairings from the definition of \(z\), exchanged by Fubini. Thus (9) includes the correct endpoint contribution. The integral on its right is a weighted \(L^2\) function. Minkowski's integral inequality gives
\[
 \|B_o^{\mathrm{forced}}[z]\|_{L^2((s,T),dt/p_\theta)}
               \le\int_s^T\|R_o(r)\|dr .
\tag{10}
\]

## The forced trace of the manufactured tail

The explicit tail \(\varphi_o\) itself satisfies \(i\partial_t\varphi_o=A(t)\varphi_o-R_o\) coordinatewise. For every finite occupation test it satisfies the corresponding weak equation. Its forced outgoing boundary distribution equals
\[
 B_o^{\mathrm{forced}}[\varphi_o]=i p_\theta(t,\theta_o(t)).
\tag{11}
\]
We verify the factor and sign from the finite shell identity. Take a smooth radial cutoff \(\zeta(k/L)\) equal to one near zero and zero above two, and test the forced equation against \(\zeta(k/L)\varphi_o\). Subtract the corresponding truncated terms of (6). The boundary contribution to the derivative identity is the pairing of \([A,\zeta(k/L)]\varphi_o\) against \(\varphi_o\). Its leading row on the shell is
\[
 -i p_\theta(t,\theta_o)\zeta'(k/L)(k/L)e_k .
\]
This follows by the fixed-shift Taylor expansion and the angular derivative identity \(\sum_l l\alpha_l\rho_o^l=-ip_\theta\). The row remainder is \(O(L^{-1})\) uniformly over \(O(L)\) rows and hence tends to zero in Hilbert norm. The pairing with \(\varphi_o=e_k/k\) on that shell equals
\[
 \frac{i p_\theta}{L}\sum_k\zeta'(k/L)
                   \longrightarrow -i p_\theta,
\]
using the antilinear first slot and \(\int_0^\infty\zeta'(x)dx=-1\). The limit of the forced trace is the negative of this missing-action pairing, proving (11). Equivalently this is the dynamic demodulated shell reconstruction on the unit-amplitude outgoing tail. The truncated pairing and residual terms converge uniformly in time by the compact vector families. Thus (11) holds distributionally even though the separate spatial and time derivatives of the uncut tail can fail to be Hilbert-space vectors.

## A positive norm deficit for the explicit source

Take the source \(\psi=\varphi_o(s)\), a nonzero square-summable tail. Identity (5) writes the forced tail as the sum of the homogeneous trajectory \(u(t)=V(t,s)\psi\) and the integral trajectory \(z(t)\) with the same forcing \(-R_o\). The trace (6) is additive under this decomposition, so (11) gives \(i p_\theta=B_o[u]+B_o^{\mathrm{forced}}[z]\). By (10) we conclude on every forward interval \([s,s+h]\subseteq[s,T]\)
\[
 \|B_o[u]\|_{L^2((s,s+h),dt/p_\theta)}
 \ \ge\
 \left(\int_s^{s+h}p_\theta(r,\theta_o(r))dr\right)^{1/2}
                  -\int_s^{s+h}\|R_o(r)\|dr .
\tag{12}
\]
On the chosen compact strictly postcritical interval put \(p_*=\min p_\theta(t,\theta_o(t))>0\) and \(R_*=\sup\|R_o(t)\|<\infty\). The right side of (12) is at least \(\sqrt{p_*h}-R_*h\), which is strictly positive for all sufficiently small \(h>0\).

Let \(N(t)\) be the nonincreasing right-continuous representative of the squared trajectory norm from the dissipation-measure result. Its value at the source is \(\|\psi\|^2\), there is no source atom, and
\[
 \|V(t,s)\psi\|^2\le N(t)
   =\|\psi\|^2-\mu_{s,\psi}((s,t])
\]
for interior targets. We may always choose such targets with margin in the drift neighborhood. Use (1) and (12) to get the pointwise lower bound
\[
 \boxed{\quad
 \|\varphi_o(s)\|^2-\|V(s+h,s)\varphi_o(s)\|^2
 \ \ge\
 \left(\sqrt{p_*h}-R_*h\right)_+^2 .
 \quad}
\tag{13}
\]
Here \(x_+=\max(x,0)\). In particular, if \(R_*\sqrt h\le\sqrt{p_*}/2\), the deficit is at least \(p_*h/4>0\). The sharper coefficient in (12), using the actual time integral of \(p_\theta\), yields a lower bound whose quotient by \(h\) has lower limit at least \(p_\theta(s,\theta_o(s))\). The conclusion is a fixed-target norm statement and does not require equality of the pointwise norm with its representative at exceptional times. It also proves positive dissipation measure on every such sufficiently short interval. The homogeneous output has nonzero outgoing dynamic trace there.

## Exact initial rate of norm loss

The bound is sharp to leading order for this particular tail source. Indeed, joint weak continuity and contractivity imply
\[
 \sup_{s\le r\le s+h}\|V(s+h,r)R_o(r)-R_o(s)\|\longrightarrow0 .
\]
For the fixed vector \(R_o(s)\), the squared difference is bounded above by
\(2\|R_o(s)\|^2-2\operatorname{Re}\langle R_o(s),V(s+h,r)R_o(s)\rangle\).
The matrix element tends uniformly to \(\|R_o(s)\|^2\) on this shrinking time triangle by joint weak continuity and the identity on the diagonal. Replacing \(R_o(s)\) by \(R_o(r)\) in the propagated term changes the norm bound by a quantity tending uniformly to zero, by strong continuity of \(R_o\). Thus (5) gives in Hilbert norm
\[
 V(s+h,s)\varphi_o(s)=\varphi_o(s+h)-ihR_o(s)+o(h).
\]
The squared norm of \(\varphi_o(t)\) is constant because its time-dependent phase has unit modulus. Applying (6) and (11) with \(y=\varphi_o\) and \(R=R_o\) therefore yields
\[
 \langle R_o(s),\varphi_o(s)\rangle
   -\langle\varphi_o(s),R_o(s)\rangle=i p_\theta(s,\theta_o(s)).
\]
This distributional identity is pointwise by continuity of both scalar pairings and the angular derivative. Expanding the squared norm and using strong continuity of the tail proves
\[
 \lim_{h\downarrow0}\frac{\|\varphi_o(s)\|^2-
               \|V(s+h,s)\varphi_o(s)\|^2}{h}
          =p_\theta(s,\theta_o(s)).
\tag{14}
\]
The measure lower bound from (12) with the actual integral of \(p_\theta\), and the upper bound of its cumulative mass by the pointwise norm deficit, also give
\[
 \lim_{h\downarrow0}\frac{\mu_{s,\varphi_o(s)}((s,s+h])}{h}
                   =p_\theta(s,\theta_o(s)).
\]
Both limits hold without an assumption of composition at every intermediate time.

## Consequences for finite-support sources

For a fixed such target time, \(V(s+h,s)\) is a bounded contraction, and (13) exhibits an input with strict inequality of squared norms. The quadratic functional \(f\mapsto\|f\|^2-\|V(s+h,s)f\|^2\) is continuous. Finite Hermite vectors are dense, so some finite-support input also has strict deficit at this target.

In addition, the bounded linear map
\[
 f\longmapsto B_o[V(\cdot,s)f]
             \quad\text{into }L^2((s,s+h),dt/p_\theta)
\]
has norm at most one by (2). Its value at \(\varphi_o(s)\) has strictly positive norm by (12). Density gives a single finite-support input whose trace norm on this fixed interval is nonzero. By (1) its positive dissipation measure has nonzero mass there, so it has strict norm deficit at the final target. This density conclusion on a fixed interval does not supply one finite-support initial vector with a positive lower bound at all arbitrarily small forward times. The finite-support Gevrey bound from the earlier study applies to each such fixed vector. The tail in (13) has infinite occupation support, so the linear short-time lower bound for that explicit input is consistent with the finite-support Gevrey estimates.

Returning to the original conformal time removes a scalar phase of modulus one and changes time by a smooth increasing map. Strict norm loss is preserved, as is a positive linear lower bound up to the positive local time-change factor. The constructed source can be placed at any strictly postcritical time of the short drift region. Reachability of such an infinite tail from arbitrary incoming precritical data is a separate problem.

## Reversed propagation and the crossing

The reversed time coordinate \(x=-t\) has generator \(\widetilde A(x)=-A(-x)\). Its normalized form satisfies \(\widetilde B'(x)=B'(-x)\ge c\,1\). The finite reversed propagator is the adjoint of the original forward propagator. Its lower common shift is the adjoint of the original forward lower common shift, since Schwarz adjoint symmetry converts the upper shift in the reversed direction to the lower shift in the original direction. Hence the same variational, weak-limit and dissipation arguments apply to the reversed analytic family on the crossing interval. Its principal angular symbol is \(-p(-x,\theta)\). Consequently its outgoing root is the original incoming root, and the logarithmic exponent of a dynamic tail is unchanged by reversal, since the angular velocity, principal angular derivative and first subleading row all reverse sign.

Applying (13) and (14) to the reversed family yields strict backward norm loss for the original incoming tail at any fixed strictly postcritical source \(t\), with exact initial squared-loss rate \(|p_\theta(t,\theta_i(t))|\). The backward positive dissipation measure is nonzero on every sufficiently short interval from that source in the reversed time direction. This same measure construction on the larger crossing interval has a nonincreasing representative of the reversed norm, with the actual squared norm bounded above by that representative at each fixed target. Its positive accumulated loss thus persists at every earlier target through the critical time \(t_c\), including \(t_c\) itself. In particular
\[
 \|V(t_c,t)\varphi_i(t)\|<\|\varphi_i(t)\|.
\]
It follows from \(V(t_c,t)=V(t,t_c)^*\) that \(V(t,t_c)\) is not a coisometry. For any earlier source on the incoming unitary interval, the known strong finite propagation through the incoming endpoint gives the factorization \(V(t,s)=V(t,t_c)U(t_c,s)\), with \(U(t_c,s)\) unitary. Hence these forward maps also fail to be coisometries. The existence of a strictly contracting forward input from the critical or a precritical source remains a separate question.

## Replay

Run the accompanying Python probe with the pinned dynamic-boundary coefficient script. The optional argument selects that script. The calculation evaluates the analytic lower-shift coefficients, outgoing root, logarithmic phase, exponential damping factor and its moving time derivative at a strictly postcritical time in the drift region, using both parity sectors. For two fixed scaled radial positions the uncorrected lower-shift residual stays nonzero while the manufactured correction reduces it. At the smallest tested shift the relative corrected residual is below $3\times10^{-8}$. This tests the local cancellation used in (3). The Duhamel identity and strict norm deficit follow from the analytical estimates and one-way trace bound.
