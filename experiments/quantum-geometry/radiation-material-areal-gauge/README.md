# A global material areal clock for the planar radiation development

The local periodic marked Einstein–Euler development of the negative planar radiation trace has a global material areal time coordinate on a sufficiently short interval. Its leaves are uniformly spacelike and Lipschitz, with a positively bounded lapse. The corresponding smooth canonical gauge has an algebraic scalar constraint with a unique trace root whenever the area differential has its strict future timelike margin.

## Small-time density bounds on the whole material circle

Use the plane-symmetric conformal development with metric
\[
 g=e^{2\alpha}(-dt^2+dx^2)+e^{2\beta}(dy^2+dz^2).
\]
The transverse anisotropy is initially zero and remains zero. In its first-order wave equation, the two null derivative variables have a homogeneous bounded linear source, so integration along the two null directions and Gronwall give zero first derivatives. Put \(G=\alpha+2\beta\) and use the densitized current \(D=e^G n(1-v^2)^{-1/2}\), where \(n\) is the proper particle density. The coordinate \(Z\) starts at \(Z(0,x)=x\) with winding one, and
\[
                     Z_x=D/D_0,\qquad Z_t=-vD/D_0                 \tag{1}
\]
almost everywhere. Here \(D_0>0\) is the constant initial coordinate particle density. The marked construction gives a fixed compact physical range, uniform spatial BV and a continuous \(L^1\) initial trace on a short time interval. Its approximate homogeneous solvers use any fixed Courant ratio \(\lambda=\Delta t/\Delta x\in(0,1)\). [Marked conformal development](https://github.com/the-omega-institute/trureturing-experiments/blob/ccf55f39c340d243c8e70eab6ec5a6aab7d620ff/experiments/quantum-geometry/radiation-planar-marked-development/README.md)

We first show
\[
                \limsup_{T\downarrow0}
                \operatorname*{ess\,sup}_{0<t<T,\ x\in\mathbb S^1}
                   D(t,x)/D_0\ \le1 .                            \tag{2}
\]
On the initial marked slice let \(w=r-y_{\rm tr}\) denote the momentum primitive, with \(y_{\rm tr}\) the positive trace magnitude and \(r\) the smooth prescribed primitive. The exact trace constraint gives \(|w'|\) as a continuous function of position, since its square is the inverse of the continuous nonnegative pressure gap. On any connected component where this magnitude is nonzero, the viscosity lower test forbids local minima of \(w\). Thus there is at most one sign change of \(w'\), from positive to negative. At contacts the magnitude vanishes continuously. The initial signed velocity is a negative positive-factor multiple of \(w'\), with the multiplying factor a continuous function of its squared magnitude and the metric. Consequently every nonzero jump of \(v\) goes from \(-v_*\) to \(+v_*\), where \(0<v_*<1\). Since the initial volume, \(D_0\) and specific entropy are constant, these two states have the same proper energy and mark. At every jump, the local curved double-rarefaction comparison applies after spatial translation to that point. It gives \(D-\bar D=o(1)\) essentially uniformly on a shrinking spacetime box, where the flat comparison has \(\bar D\le D_0\) throughout. This argument allows any of the separating jumps, including those without reflection symmetry of the prescribed profile. [Signed trace regularity and initial area](https://github.com/the-omega-institute/trureturing-experiments/blob/ed47be01883cd577a6efa45a071cc2b530aff907/experiments/quantum-geometry/radiation-planar-areal-development/README.md) · [Curved rarefaction comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/b58aeb207841ce6f1c8f7e3efab95a11b25e850e/experiments/quantum-geometry/radiation-curved-volume-clock-obstruction/README.md)

All other points have agreeing one-sided traces of the acoustic and mark variables. The full initial first-order state, including metric characteristic coordinates, has agreeing one-sided traces at these points. To control their neighborhoods, use the positive directed wave cost from the construction of the weak local volume clock. It consists of a sufficiently large multiple of the shock and contact functional, the two telescoping acoustic invariant increments, and the ordinary variation of the linear metric wave coordinates. It bounds the variation through each homogeneous fan and the difference of its endpoints, is additive across a subdivided fan and has the directed triangle inequality. If \(\Phi_h\) denotes the source kick, its update satisfies
\[
 {\cal C}(\Phi_h U_L,\Phi_h U_R)\le(1+Ch){\cal C}(U_L,U_R).
\]
Here \(U\) is the first-order state in acoustic, entropy and metric coordinates. This estimate is uniform on the compact ranges, by the Lipschitz dependence of the pair cost on differences and the \(Ch\) bound on differences of the source increments.

Write \({\cal L}_{I}(U)\) for the variation using this directed cost restricted to any spatial interval \(I\) in the periodic lift. For homogeneous time \(h\), speeds of magnitude at most one imply that the output variation on \(I\) is bounded by the input cost on its enlargement by \(h\). Ordered resampling is bounded by the cost on the interval enlarged by a further \(2\Delta x\), by the triangle inequality. The source kick gives the multiplicative factor above. Iterating to time \(t\) and allowing an additional \(O(\Delta x)\) for the initial sample and the final partial row gives a bound by the initial cost within distance \((1+2/\lambda)t+O(\Delta x)\) of \(I\), times \(e^{Ct+O(h)}\). Pair cost on the compact state range is bounded by a constant times the ordinary endpoint difference, and bounds that difference from below. Passing to the weak limit by lower semicontinuity of ordinary spatial variation gives, for almost every \(t\),
\[
 \operatorname{TV}_I U(t)\le C e^{Ct}
      \operatorname{TV}_{I^{\sigma t}} U(0)
 \qquad(\sigma>1+2/\lambda),                                     \tag{3}
\]
with a slightly enlarged open interval to avoid endpoint traces. [Positive wave cost and path transport](https://github.com/the-omega-institute/trureturing-experiments/blob/6ad1c5b8ee4c8eec0f2243c660b8af219a77a10c/experiments/quantum-geometry/radiation-curved-weak-volume-clock/README.md)

At a point of agreeing one-sided traces, the initial variation on shrinking intervals tends to zero because its variation measure has no atom there. Given any error bound, choose a small fixed interval about the point, then restrict to sufficiently short time so the enlarged interval in (3) still has small initial variation. The \(L^1\) initial trace identifies the approximate level on that interval, by bounding the spatial mean difference from the initial state. Its spatial variation bounds the essential deviation from that mean. Continuity of the current as a function of the primitive state on the compact range gives \(D\le D_0\) plus the prescribed error on a smaller fixed interval up to a positive time. This also works at contacts where the velocity becomes zero.

For each error tolerance every point of the initial circle now has an open spatial neighborhood with an essential density upper bound valid for sufficiently short positive time. Finitely many of these neighborhoods cover the circle, so the minimum of their positive times establishes (2). No uniform rate across an arbitrary number of small jumps is required for this finite-cover argument.

## A global material area coordinate

Let \(J=e^{2\beta}\) be the area density of the symmetry orbits with their fixed transverse coordinate periods. For a fixed reference area \(J_*>0\), put \(A(t,x)=\log(J(t,x)/J_*)\) and \(A_0(x)=A(0,x)\). The initial metric has smooth spatial profile, and the first conformal metric derivatives are Lipschitz because the trace magnitude is Lipschitz. The initial timelike area theorem gives
\[
                      A_t(0,x)-|A_x(0,x)|\ge c_0>0              \tag{4}
\]
on the full compact circle. The first derivatives \(A_t\pm A_x=2(\beta_t\pm\beta_x)\) propagate with their constant null speeds and bounded algebraic sources. Integration along these straight characteristics and the Lipschitz initial traces gives uniform essential errors of size \(O(t)\) from the initial null derivatives at the same \(x\).

Define the area reading relative to the initial area at the same material label by
\[
                        C(t,x)=A(t,x)-A_0(Z(t,x)).
\]
It is a Lipschitz function with \(C(0,x)=0\), well-defined periodically. The current relation (1) and the uniform current bound give \(Z(t,x)-x=O(t)\) on the periodic lift. Write \(m=D/D_0>0\). A calculation using (1), \(A_x(0,x)=A_0'(x)\), and the continuity of \(A_0'\) now gives
\[
 \begin{aligned}
 C_t\pm C_x&= A_t\pm A_x+(v\mp1)m A_0'(Z)\\
            &= A_t(0,x)+A_x(0,x)[vm\pm(1-m)]+o(1).
 \end{aligned}                                                     \tag{5}
\]
The error here is uniform in essential supremum as the positive time interval shrinks. For \(0<m\le1\), \(|vm\pm(1-m)|\le1\) because \(|v|\le1\). For \(1<m\le1+\varepsilon\), the bound is \(1+2\varepsilon\). Thus (2), (4) and (5) prove
\[
                         C_t\ge |C_x|+c_0/2                       \tag{6}
\]
almost everywhere on a sufficiently short whole periodic strip.

Along each fixed Eulerian position the function \(C\) is strictly increasing in \(t\) with slope bounded above and below by positive constants. The same bounds hold at all positions by continuity and integration for almost every position followed by approximation. Choose a common positive range of readings \(s=C(t,x)\), and write its inverse \(t=f(s,x)\). The inverse is Lipschitz with \(f_s\) bounded above and below by positive constants. Equation (6) gives \(|f_x|\le p_0<1\) almost everywhere. These formulas follow from differentiation of the bi-Lipschitz coordinate change. In particular the conformal leaves are uniformly spacelike for almost every \(s\), and the same spatial Lipschitz constant applies to every leaf by continuity.

On these leaves the derivative of the material label with respect to \(x\) is \(m(1-v f_x)\) almost everywhere in \((s,x)\), bounded above and below by positive constants. For almost every \(s\) this gives two-sided spatial difference bounds by integration, which extend to all \(s\) by continuity. Therefore \((s,x)\mapsto(s,Z(f(s,x),x))\) is also bi-Lipschitz with winding one. The physical lapse associated with \(s\) is
\[
                      N=e^\alpha f_s/\sqrt{1-f_x^2}
\]
almost everywhere, by the determinant of the longitudinal metric. It is bounded above and below by positive constants. In the resulting material coordinates the exact area reading is prescribed as
\[
                          A(s,Z)=A_0(Z)+s .                        \tag{7}
\]
This is an instantaneous scalar condition relative to the original marked material profile. It uses the orbit area of the fixed symmetry and the conserved material labels.

## Algebraic trace reduction for regular material data

Work now in the regular smooth planar canonical phase space for the isentropic fixed-rest-law action, after spatial material reduction. Here the material coefficient \(C_{\rm mat}>0\) is fixed across the smooth canonical trajectories in this section. The planar spatial metric and diagonal gravitational momentum can be written as
\[
 \gamma_{ij}=V_*^{2/3}
            \operatorname{diag}(e^{Q+2u},e^{Q-u},e^{Q-u}),\qquad
 \pi^i{}_j=\tfrac T3\delta^i_j+\tfrac p6\operatorname{diag}(2,-1,-1).
\]
Here \(V_*>0\) is a fixed coordinate volume density, \(Q=(2/3)\log(V/V_*)\), \(V=\sqrt{\det\gamma}\), \(T\) is the trace of the mixed momentum density, and \(u,p\) are the planar shape and its canonical momentum. The area reference is \(J_*=V_*^{2/3}\). Let \(A=Q-u\) and \(W=T+p\). The spatial material labels are fixed. The surviving canonical one-form is precisely
\[
                      \int T\,\delta A+ W\,\delta u .
\]
Thus \((A,T)\) and \((u,W)\) are canonical pairs. [Material spatial reduction](https://github.com/the-omega-institute/trureturing-experiments/blob/1f0c4854b34faeb06d7c77d5894233c4d3f4c3a6/experiments/quantum-geometry/material-spatial-gauge/README.md)

The original gravitational kinetic scalar row \((p^2-T^2)/(3M^2V)\) now equals \((W^2-2WT)/(3M^2V)\). The longitudinal gravitational momentum constraint for the mixed density is
\[
     C_x=-2(\pi^x{}_x)'+\sum_i\pi^i{}_i(\log\gamma_{ii})'
         =-\tfrac23W'+T A'+W u',                                 \tag{8}
\]
where primes denote material spatial derivatives. The covariant differentiation of a density cancels the volume connection term, leaving precisely this expression including the derivative of \(Q\) in the trace contribution. The curvature can also be written directly in these variables. With longitudinal proper derivative \(\partial_\ell=\gamma_{xx}^{-1/2}\partial_Z\) and transverse metric coefficient \(V_*^{2/3}e^A\), the warped metric curvature is
\[
 \begin{aligned}
 R&=-2\partial_\ell^2 A-\tfrac32(\partial_\ell A)^2\\
  &=\gamma_{xx}^{-1}\big[-2A''+(3u'-A'/2)A'\big].                \tag{9}
 \end{aligned}
\]
Indeed the transverse warp radius is proportional to \(e^{A/2}\), giving \(-4(e^{A/2})_{\ell\ell}/e^{A/2}-2((e^{A/2})_\ell/e^{A/2})^2\). This gives the first line, and substitution of \(\gamma_{xx}=V_*^{2/3}e^{A+3u}\) gives the second. After prescribing \(A\), the curvature uses only first derivatives of the retained shape. [ADM scalar normalization](https://github.com/the-omega-institute/trureturing-experiments/blob/3c5167241d8781eb5fc4d76409361b7f7b03894c/experiments/quantum-geometry/marked-radiation-quartic-jet/README.md)

For the fixed-coefficient radiation action in the regular isentropic chart, let \(m_0=C_{\rm mat}D_0^{4/3}V^{-1/3}>0\). At fixed configuration the material normal energy as a function of signed orthonormal momentum \(j=C_x/\sqrt{\gamma_{xx}}\) is
\[
 {\cal E}(j)=m_0(1+v^2/3)(1-v^2)^{-1/3},\qquad
 j=\tfrac43 m_0 v(1-v^2)^{-1/3}.
\]
The second relation is strictly increasing from \(-\infty\) to \(+\infty\) over \(-1<v<1\). Differentiation of both formulas gives \({\cal E}'(j)=v\). This uses the signed *physical* velocity; the label velocity has opposite sign. Define the coefficients
\[
 b=-\frac{2W}{3M^2V},\qquad c=\frac{A'}{\sqrt{\gamma_{xx}}},
 \qquad d=\frac{-2W'/3+Wu'}{\sqrt{\gamma_{xx}}},
 \qquad k=\frac{W^2}{3M^2V}-\frac{M^2V}2 R .
\]
The exact scalar constraint is a pointwise algebraic equation
\[
                      F(T)=bT+k+{\cal E}(d+cT)=0 .                \tag{10}
\]
Its derivative with respect to \(T\), at fixed other data, is \(F'(T)=b+cv\). The ADM normal derivative of \(A\) is \(K^y{}_y+K^z{}_z=b\), while its unit longitudinal derivative is \(c\). Hence the strict future timelike margin of the area differential is precisely \(b>|c|\).

Under this condition the derivative of (10) is bounded between \(b-|c|>0\) and \(b+|c|\) for every real \(T\). The function is strictly increasing, tends to opposite infinities at the two ends of the real line, and has a unique root \(T=\Psi(A,u,W)\) depending on the indicated spatial jets and positive parameters. Its magnitude is bounded by \(|F(0)|/(b-|c|)\). The root is smooth in these jets in the strict branch by the ordinary implicit function theorem. When \(c=0\) it is explicitly \(-[k+{\cal E}(d)]/b\). There is no trace derivative in the momentum row (8).

For smooth periodic data in this open chart the affine constraints \(G[f]=\int f(T-\Psi)\) Poisson commute strongly. To verify this, on their graph choose the lapse \(N_f=f/F'(T)\) for a fixed smooth test \(f\). Holding this lapse fixed, differentiation of (10) on the graph expresses \(dH[N_f]=dG[f]\) by the implicit equation. The first-class reduced scalar bracket after spatial material elimination gives zero for two such differentials on the graph. The affine bracket \(\{G[f],G[g]\}\) is independent of \(T\) since \(\Psi\) has no dependence on it, so this vanishing extends to the product chart. Also \(\{A(x),G[f]\}=f(x)\). This is the graph proof with a multiplication lapse operator. [Strong canonical graph argument](https://github.com/the-omega-institute/trureturing-experiments/blob/6d720514e0f52f34198b4125dd5cf05a3826d0a6/experiments/quantum-geometry/canonical-trace-graph/README.md)

For a prescribed smooth periodic \(A(s,Z)=a(s,Z)\) with \(a_s>0\), the gauge-preserving lapse on the regular graph is
\[
                          N=\frac{a_s}{b+cv}.
\]
Together with the physical-fluid compensating shift this maintains fixed labels. The pullback of the canonical action gives the true Hamiltonian acting on \((u,W)\),
\[
                   H_{\rm true}(s,u,W)
                       =-\int a_s(s,Z)\Psi(a(s,\cdot),u,W)\,dZ .  \tag{11}
\]
The lapse choice and equality of differentials identify its Hamilton equations with the spatially reduced scalar equations along regular trajectories staying in this chart. In particular for (7) one uses \(a_s=1\), holding \(A_0\) fixed as part of the prescribed gauge. For a given regular slice with any positive entropy-dependent local coefficient \(C_{\rm mat}(Z)\) held fixed, the same pointwise monotone root formula (10) applies with \(m_0(Z)=C_{\rm mat}(Z)D_0^{4/3}V(Z)^{-1/3}\). The canonical bracket and flow here are those of the smooth fixed-rest-law action above.

The weak development above has the conserved particle current and may have increasing entropy behind shocks. Its material coordinate transformation is bi-Lipschitz. The pulled longitudinal metric can have weaker spatial regularity than Lipschitz because it contains the Jacobian of the coordinate map. With fixed smooth \(A(s,Z)\), formula (9) gives a bounded curvature for positive longitudinal metric in \(W^{1,\infty}\). For BV longitudinal metric the derivative term can instead be a measure, and its products require a weak constraint interpretation. A pointwise algebraic root applies when the scalar and momentum coefficients are ordinary functions in (10). A weak canonical Hamilton evolution across arbitrary shocks would additionally have to recover these coefficients and their products and incorporate the entropy-dependent rest law. The clock construction (7) follows directly in the weak spacetime, independently of that unresolved Hamiltonian evolution.

## Replay

The standard-library script pins the seven predecessor arguments and verifies the key algebraic identities. It checks the sign bound in (5), the canonical transformation and momentum row at finite jets, the warped curvature and exact constitutive derivative, and the monotone trace root and lapse equality in the strict timelike branch.

~~~sh
python3 -B ch39-radiation-material-areal-gauge.py
~~~
