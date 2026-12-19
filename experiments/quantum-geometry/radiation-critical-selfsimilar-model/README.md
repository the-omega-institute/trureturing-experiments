# A critical-source escape reference in a selfsimilar quantum comparison model

The first coupled radiation threshold has a single degenerate longitudinal quartic direction. In a smoothly rotating stationary chart the leading two longitudinal terms near the critical reading are \(\kappa t x^4-a x^2\xi^2\), with \(a,\kappa>0\) and with \(t=0\) at the threshold. The true coupled polynomial has additional coefficients and transverse degrees of freedom. We study here the exact quantum comparison model with only these two homogeneous terms and an explicit half-line boundary condition. [Coupled projective Morse geometry](https://github.com/the-omega-institute/trureturing-experiments/issues/2506)

The time-dependent comparison expression on \(L^2((1,\infty),dx)\) is
\[
 H(t)=\kappa t x^4-a\operatorname{Op}^w(x^2\xi^2),\qquad
 \xi=D_x=-i\partial_x .
 \tag{1}
\]
At \(x=1\) take the Dirichlet condition. At infinity we select the real weak evolution of Dirichlet walls \(x=L\) by analytic lower common time shifts. We construct an explicit initial Hilbert vector at \(t=0\) with a strictly positive forward squared-norm loss rate. The construction uses a selfsimilar eikonal with a continuous Hilbert amplitude at the critical source and a dissipative regularization transported along its actual outgoing rays.

## The selfsimilar outgoing eikonal

Set \(c=16a/9\), \(\eta=t x^{4/3}\), and seek \(S(t,x)=x^{4/3}F(\eta)\), with \(F(0)=-u_0\) for any fixed \(u_0>0\). The Hamilton-Jacobi equation for (1) is
\[
 \partial_t S+\kappa t x^4-a x^2(\partial_x S)^2=0 .
\]
It reduces exactly to
\[
 F'+\kappa\eta-c(F+\eta F')^2=0 .
 \tag{2}
\]
Write \(u=-F\) and \(k=-(F+\eta F')=u+\eta u'\). Select the positive solution
\[
 c\eta k^2+k=u+\kappa\eta^2,\qquad
 u'=\kappa\eta-c k^2,
 \quad
 k=\frac{2(u+\kappa\eta^2)}
          {1+\sqrt{1+4c\eta(u+\kappa\eta^2)}} .
 \tag{3}
\]
This formula is regular at \(\eta=0\), where \(k(0)=u_0\). It gives the analytic local solution of the scalar ordinary differential equation. The derivative also equals \((k-u)/\eta\) for \(\eta>0\). At \(u=0,\eta>0\), this derivative is positive. Thus a solution starting strictly positive remains positive. On compact positive \(\eta\)-intervals the growth of \(k\) in \(u\) is bounded by \(C(1+u)\), so there is no finite-time blow-up. For \(\eta\ge1\), compare with a large barrier \(u=C_0\sqrt\eta\). On this barrier
\[
 k^2\le(\kappa/c)\eta+(C_0/c)\eta^{-1/2}\le C_0^2\eta
\]
when \(C_0\) is sufficiently large. Hence \(u'\le0\) at the barrier, while the barrier derivative is positive. Taking \(C_0\ge u(1)\) proves \(u=O(\sqrt\eta)\). These arguments give a unique smooth positive global solution of (3).

Let \(A_0=\sqrt{\kappa/c}\). The explicit root in (3) gives
\[
 k=A_0\sqrt\eta-\frac1{2c\eta}
       +\frac{u}{2\sqrt{\kappa c}\,\eta^{3/2}}+O(\eta^{-5/2}).
\]
First, integrating \((\eta u)'=k=A_0\sqrt\eta+O(\eta^{-1})\) gives \(u=(2/3)A_0\sqrt\eta+O(\log\eta/\eta)\). Substitution into the expansion yields
\[
 \begin{split}
 k&=A_0\sqrt\eta-\frac1{6c\eta}
                    +O(\log\eta/\eta^{5/2}),\\
 u&=\tfrac23 A_0\sqrt\eta-\frac{\log\eta}{6c\eta}
             +\frac{C_*}{\eta}+O(\log\eta/\eta^{5/2})
 \end{split}
 \tag{4}
\]
for a real constant \(C_*\). The last error follows by integrating the first error through infinity after subtracting its two displayed leading terms. At fixed \(t>0\), the phase therefore has the precise large-\(x\) expansion
\[
 S(t,x)=-\tfrac12\sqrt{\kappa/a}\sqrt t\,x^2
          +\frac{\log x}{8at}+C(t)+O_t(x^{-2}\log x).
 \tag{5}
\]
In particular the logarithmic coefficient equals \(-1/(4p_{yy}t)\) for \(p(t,y)=\kappa t-a y^2\), since \(p_{yy}=-2a\). It agrees with the divergent dynamic simple-root coefficient as the repeated direction opens. At \(t=0\), the phase is instead the regular real expression \(-u_0 x^{4/3}\).

The longitudinal Hamilton velocity along this phase is
\[
 v=-2a x^2 S_x=x^{7/3}V(\eta),\qquad V(\eta)=\tfrac{8a}{3}k(\eta)>0 .
 \tag{6}
\]
For later estimates, differentiation of (3) gives \(k'=(3\kappa\eta-2c k^2)/(1+2c\eta k)\). Together with (4), this gives \(k'=A_0/(2\sqrt\eta)+O(\eta^{-2})\) at infinity. Differentiating this rational identity once gives \(k''=O(\eta^{-3/2})\). Consequently \(V\) is bounded above and below by positive multiples of \(\sqrt{1+\eta}\), and its first two derivatives are bounded by \(C(1+\eta)^{1/2-j}\) for derivative order \(j=1,2\).

## Transport amplitude and critical flux

Choose the real positive transport amplitude
\[
 A(t,x)=x^{-7/6}G(\eta),\qquad G(0)=1 .
\]
The half-density transport equation \(A_t+v A_x+v_x A/2=0\) becomes
\[
 \frac{G'}{G}=-\frac{(2/3)\eta V'}{1+(4/3)\eta V}.
 \tag{7}
\]
Indeed \(v_x=x^{4/3}((7/3)V+(4/3)\eta V')\), and the terms proportional to \(V G\) cancel exactly for the exponent \(7/6\). The right side in (7) is smooth on the whole half-line. At infinity it is \(-1/(4\eta)+O(\eta^{-5/2})\), by (4) and the derivative bound just proved. Therefore
\[
 G(\eta)\sim G_\infty\eta^{-1/4},\qquad G_\infty>0.
\]
The explicit expression as the exponential of the integral in (7) gives this strict positive constant. Equation (7) and its differentiated identity give bounded ratios \(\eta^j G^{(j)}/G\) for \(j=1,2\), and \(G\) is bounded above and below by positive multiples of \((1+\eta)^{-1/4}\).

The outgoing squared-amplitude current is
\[
 v A^2=V(\eta) G(\eta)^2.
\]
It is bounded for all \(\eta\ge0\). For each \(t>0\), its limit as \(x\to\infty\) is the same strictly positive constant
\[
 J_\infty=\tfrac{8a}{3}A_0 G_\infty^2>0 .
 \tag{8}
\]
At \(t=0\) its value is \(V(0)\). The current limit used below is (8) for positive \(t\).

Let \(\chi(x)\) be a fixed smooth real cutoff that vanishes in a neighborhood of 1 and equals one for \(x\ge2\). The reference \(w(t,x)=\chi A e^{iS}\) is strongly continuous into \(L^2\) on \([0,T]\). Indeed \(A\le C x^{-7/6}\) and the phase is real, so the pointwise continuity and a common integrable square give the claim. Its combined differential residual \(R=(H-i\partial_t)w\), computed first locally, is also strongly continuous into \(L^2\). To see this, use the exact Weyl differential expression
\[
 \operatorname{Op}^w(x^2\xi^2)=-x^2\partial_x^2-2x\partial_x-\tfrac12 .
\]
For real \(S\) and any amplitude \(B\), its combined action is
\[
 e^{-iS}(H-i\partial_t)(e^{iS}B)
 = (S_t+\kappa t x^4-a x^2 S_x^2)B
 -i(B_t+v B_x+\tfrac12 v_x B)
 +a(x^2 B_{xx}+2x B_x+\tfrac12 B).
 \tag{9}
\]
The first term vanishes by (2). In the second term only the cutoff \(v\chi' A\) survives. The last term is \(O(x^{-7/6})\) on the tail by the derivative bounds for \(G\). All cutoff terms are bounded on a fixed compact interval. This proves the claimed residual continuity by dominated convergence.

## Transported dissipative regularization

For a positive lower time shift the comparison differential expression is
\[
 H_\delta(t)=H(t)-i\kappa\delta x^4 .
\]
A naive complex time continuation of the eikonal would be insufficient at \(t=0\), since its imaginary part near the real axis there can have the growth sign. Instead the imaginary potential is incorporated into the outgoing transport.

Put \(L(\eta)=1+(4/3)\eta V(\eta)\) and
\[
 j(\eta)=\int_0^\eta \frac{V(u)}{L(u)}\,du,\qquad
 d(\eta)=e^{-(8/3)j(\eta)}
 \left[1+\kappa\int_0^\eta\frac{e^{(8/3)j(u)}}{L(u)}\,du\right],
 \qquad D(t,x)=x^{8/3}d(\eta).
 \tag{10}
\]
The formulas follow directly from the classical characteristic relation \(d\log x/d\eta=V/L\). In particular \(x e^{-j(\eta)}\) is the positive initial coordinate of the outgoing ray. Differentiating (10) gives
\[
 Ld'+\tfrac83 Vd=\kappa,\qquad
 D_t+vD_x=\kappa x^4,\qquad D(0,x)=x^{8/3}.
 \tag{11}
\]
The function \(d\) is positive. Since \(j'=(3/(4\eta))(1+O(\eta^{-3/2}))\) for large \(\eta\), we have \(j=(3/4)\log\eta+C_j+O(\eta^{-3/2})\). Consequently the integral in (10) grows as a positive constant times \(\eta^{3/2}\). More explicitly
\[
 d(\eta)\sim \frac{\kappa}{2(8a/3)A_0}\eta^{-1/2}.
\]
The constant follows by substituting \(e^{(8/3)j}\sim C\eta^2\) and \(L\sim(4/3)(8a/3)A_0\eta^{3/2}\) into the positive integral. The identity for \(d'\) in (11) gives \(d'=O(\eta^{-3/2})\). Its differentiated identity, using the derivative bounds for \(V\) and \(L\), gives \(d''=O(\eta^{-5/2})\). Smoothness and positivity on compact intervals now give
\[
 d\asymp(1+\eta)^{-1/2},\qquad
 |\eta d'|+|\eta^2d''|\le Cd .
\]
For \(0\le t\le T\) these imply \(D\ge c_T x^2\) on \(x\ge1\), along with \(|xD_x|+|x^2D_{xx}|\le C D\).

Define \(w_\delta=\chi A e^{-\delta D} e^{iS}\). Its amplitude without the cutoff satisfies
\[
 (A e^{-\delta D})_t+v(A e^{-\delta D})_x
       +\tfrac12 v_x A e^{-\delta D}
         =-\kappa\delta x^4 A e^{-\delta D}.
\]
This cancels the imaginary potential in (9) for \(H_\delta\). Differentiating the damping spatially contributes only a bounded multiple of \((1+\delta D+(\delta D)^2)e^{-\delta D}A\) to the norm of the last term of (9). That is bounded by \(C A\), uniformly in small positive shifts. The cutoff terms remain uniformly bounded. Pointwise convergence of the functions and their differentiated expressions is uniform on compact \(x\)-intervals in \(t\in[0,T]\). The common integrable square bound for the tails proves
\[
 w_\delta\longrightarrow w,\qquad
 R_\delta=(H_\delta-i\partial_t)w_\delta\longrightarrow R
                      \quad\text{in }C([0,T];L^2).
 \tag{12}
\]
For each fixed \(\delta>0\) the Gaussian damping from \(D\ge c_Tx^2\) makes the path and its time derivative regular and rapidly decreasing in the longitudinal variable. This gives the required common-domain and form regularity in the propagation construction below. There is no uniform derivative claim as \(\delta\downarrow0\) for the separate action or time derivative. Equation (12) concerns their combined residual.

## Contractive shifted evolution and real Dirichlet-wall limit

We verify the operator facts needed to give (12) a dynamical interpretation. The unitary logarithmic change \(z=\log x\), \((Tf)(z)=e^{z/2} f(e^z)\), carries (1) to the half-line \(z>0\) with Dirichlet condition at zero. It gives
\[
 T H_\delta(t)T^{-1}=-a D_z^2+\kappa(t-i\delta)e^{4z}+a/4 .
 \tag{13}
\]
For instance \(-x^2\partial_x^2-2x\partial_x-1/2\) becomes \(D_z^2-1/4\). Put \(Q(z)=e^{4z}\).

For each fixed \(\delta>0\), the expression in (13) is closed on the common domain
\[
 \mathcal D=\{f\in H^2(0,\infty): f(0)=0,\ Qf\in L^2\}.
\]
Here and below Sobolev spaces use the logarithmic coordinate. Its graph norm is uniformly equivalent, on compact real \(t\)-intervals with \(\delta\) fixed, to \(\|f\|+\|D_z^2 f\|+\|Qf\|\). The upper bound is immediate. For the lower bound first take a smooth compactly supported function on the closed half-line with \(f(0)=0\). Let \(X_1=\|D_z^2 f\|,\ X_2=\|Qf\|\). The squared norm of the principal two terms of (13) is bounded below by
\[
 a^2 X_1^2+\kappa^2(t^2+\delta^2)X_2^2
       -2a\kappa |t| X_1 X_2
       -2a\kappa\delta\,|\operatorname{Im}\langle D_z^2 f,Qf\rangle| .
\]
The first three terms form a uniformly positive quadratic bound at fixed \(\delta>0\) for \(t\) in a compact set. Integration by parts, with the boundary term zero, gives
\[
 \operatorname{Re}\langle D_z^2 f,Qf\rangle
 =\|\sqrt Q f'\|^2-8\|\sqrt Q f\|^2,\qquad
 |\operatorname{Im}\langle D_z^2 f,Qf\rangle|
 \le4\|\sqrt Q f'\|\,\|\sqrt Q f\|.
\]
Since \(\|\sqrt Q f\|^2\le X_2\|f\|\), the second bound is at most \(C\sqrt{X_1X_2+8X_2\|f\|}\sqrt{X_2\|f\|}\). Young's inequality bounds it above by any fixed small multiple of \(X_1^2+X_2^2\) plus a constant multiple of \(\|f\|^2\). The bounded constant term of (13) is absorbed into the latter. This proves the graph estimate. Smooth compactly supported Dirichlet functions on the closed half-line are dense in \(\mathcal D\) by spatial cutoff followed by the usual \(H^2\) approximation preserving the Dirichlet trace. Thus the estimate extends to \(\mathcal D\).

The operator \(-i H_\delta(t)\) is dissipative because its real expectation is \(-\kappa\delta\|\sqrt Q f\|^2\). To prove maximal dissipativity consider the form of \(\ell+i H_\delta(t)\) on \(H^1_0(0,\infty)\cap D(\sqrt Q)\). Choose a small fixed angle \(\vartheta>0\) such that \(\delta\cos\vartheta-|t|\sin\vartheta>0\) uniformly on the chosen compact time range. After multiplication of the form by \(e^{i\vartheta}\), the real kinetic coefficient is \(a\sin\vartheta>0\), the potential coefficient is \(\kappa(\delta\cos\vartheta-t\sin\vartheta)>0\), and the scalar real coefficient is strictly positive for large \(\ell>0\). The rotated form is coercive and continuous in the indicated form norm. Lax–Milgram gives a weak resolvent solution for every Hilbert-space right side. It belongs locally to \(H^2\) by the differential equation and has the Dirichlet trace. Applying the graph estimate to a large compact spatial cutoff of this solution proves global membership in \(\mathcal D\). Indeed the commutator with the cutoff involves only its bounded derivatives and the form-controlled \(f',f\) from the kinetic part. The potential commutes with this cutoff. The graph estimate gives uniform bounds for \(D_z^2\) and \(Q\) applied to the cutoffs, and hence the claimed global bounds upon sending the cutoff to infinity. This proves surjectivity of \(\ell+iH_\delta(t)\) on \(\mathcal D\). Thus the closed dissipative operator is maximal dissipative.

The maps from this common graph domain to the Hilbert space are continuously differentiable in \(t\). By the common-domain evolution theorem for stable generator families this gives the contraction evolution \(U_\delta(t,s)\), preserving the domain and graph continuity of its domain trajectories on every compact time interval. The construction applies on a real neighborhood of \([0,T]\), including negative real times for the common-shift argument. All common-domain bounds here are uniform in real \(t\) on that interval at fixed positive \(\delta\).

For a wall at \(z=L_0\) use the usual pair of Dirichlet conditions on \((0,L_0)\), and extend its evolution by the identity on the complementary Hilbert space. These generators have bounded time-dependent potential there, in addition to a fixed self-adjoint Dirichlet kinetic term. The real wall evolutions are unitary. Their lower complex common-time shifts are contractive, and their scalar common-shift matrix elements are holomorphic, by the norm-convergent bounded-perturbation Dyson expansion about the fixed kinetic evolution.

At each fixed positive shift the wall evolution tends strongly to \(U_\delta(t,s)\). For input in \(\mathcal D\), take its graph-continuous infinite-half-line shifted orbit and multiply by a smooth spatial cutoff equal to one on a growing interval and zero near the wall. Its original initial vector is approximated in norm and the commutator residual is bounded by the tails of \(f',f\). Those tails vanish uniformly on the compact graph image of the orbit. The potential commutes with the cutoff. The wall variation-of-constants estimate and contractivity therefore give strong convergence on \(\mathcal D\), and density gives it on all inputs.

For real walls, fixed compactly supported smooth Dirichlet tests have uniformly bounded target and source equation matrix elements. Scalar Arzelà–Ascoli on countably many dense tests and density then give joint weak subsequential limits on compact time squares. Each is a contractive family with continuous scalar matrix elements and value one at the diagonal. Such a limit is unique. For a fixed pair \(s<t\) and two tests, let \(F_{L_0}(z)\) denote its wall scalar common-shift function for generator \(H(r+z)\). It is bounded in a small lower half-disk by the product of the test norms. Its lower interior limit is the unique shifted propagator established above. For a smooth real test function \(g\) compactly supported in the diameter,
\[
 \left|\int g(y)(F_{L_0}(y-i\delta)-F_{L_0}(y))\,dy\right|
 \le \delta\|\phi\|\|\psi\|\,\|g'\|_{L^1}.
\]
This follows by integrating the Cauchy–Riemann identity and moving the real derivative onto \(g\). Send the wall to infinity along any real weak subsequence and then the shift to zero. Any two limits have equal continuous scalar functions on the diameter by equality of their distributions. This proves uniqueness of the real family \(V(t,s)\) at every pair. The lower half-disk interior scalar limit also has this continuous real boundary value. To see pointwise convergence, use harmonic representation of the real and imaginary parts on a smaller lower half-disk for the bounded wall functions. Bounded convergence applies to its arc, which lies in the domain of the unique lower limit, and to its real diameter for the continuous weak family. At a real interior point the harmonic measures of the arc and the diameter complement of any fixed neighborhood tend to zero, so the harmonic representation converges to the continuous diameter value. Hence
\[
 U_\delta(t,s)\psi\rightharpoonup V(t,s)\psi
\]
at every fixed ordered pair, including source \(s=0\). The small real time margin around the interval legitimizes using interior real diameter points there.

## Forced Duhamel identity and exact initial critical loss

The path \(w_\delta\) in (12), after logarithmic change, belongs to the common graph domain and has Hilbert time derivative for each fixed \(\delta>0\). Its residual is (12). Variation of constants therefore gives, in the original \(x\)-space,
\[
 w_\delta(t)=U_\delta(t,0)w_\delta(0)
                  +i\int_0^t U_\delta(t,r)R_\delta(r)\,dr .
\]
Use (12), the pointwise weak boundary limit and contractivity in scalar integrals. This yields the exact Hilbert-vector identity
\[
 w(t)=V(t,0)w(0)+i\int_0^t V(t,r)R(r)\,dr .
 \tag{14}
\]
The latter integral is a Hilbert-valued Bochner integral by weak continuity on fixed inputs, strong continuity of \(R\), separability and boundedness. At \(t\downarrow0\),
\[
 V(t,0)w(0)=w(t)-it R(0)+o(t)
 \tag{15}
\]
in Hilbert norm. Indeed joint weak continuity at the diagonal and contractivity imply that \(V(t,r)\zeta\to\zeta\) in norm uniformly for \(0\le r\le t\) for every fixed vector \(\zeta\). Apply this with \(R(0)\) and use continuity of \(R\) for the moving term.

The right norm derivative of the reference is obtained from its exact transport equation. On a finite longitudinal interval,
\(\partial_t(A^2)+\partial_x(vA^2)=0\). Integrate this identity with the cutoff weight \(\chi^2\) and send the upper spatial endpoint to infinity after integrating time. The current is bounded uniformly by the estimates after (7). At every positive time its boundary limit is \(J_\infty\) by (8). The value at time zero is immaterial for the time integral. Thus
\[
 \|w(t)\|^2-\|w(0)\|^2
   =-t J_\infty+\int_0^t\int_1^\infty
                         (\chi^2)' v A^2\,dx\,dr .
\]
The inner integral is continuous at zero and has compact spatial support. It follows that the right derivative equals
\(-J_\infty+\int(\chi^2)'v(0,x)A(0,x)^2\,dx\).

In the real residual (9) of \(\chi A e^{iS}\), the only imaginary coefficient after removing the phase is \(-iv\chi' A\), since the other two transport terms cancel by (7). The final term of (9) is real. With inner products antilinear in the first argument this gives
\[
 2\operatorname{Im}\langle w(0),R(0)\rangle
       =-\int_1^\infty(\chi^2)'v(0,x)A(0,x)^2\,dx.
\]
Together with (15) this proves the exact positive critical-source loss
\[
 \boxed{\displaystyle
 \lim_{t\downarrow0}
    \frac{\|w(0)\|^2-\|V(t,0)w(0)\|^2}{t}
       =J_\infty>0 .}
 \tag{16}
\]
For each sufficiently short positive target there is also a smooth compactly supported initial vector with strict loss, by approximation of \(w(0)\) in Hilbert norm and the continuity of the contraction norm defect. This result concerns the real weak limit of the specified Dirichlet wall family, selected by the lower complex common-time shift.

## Relation to the coupled radiation polynomial

The distinguished scaling in this model is \(t x^{4/3}\) finite and longitudinal momentum of size \(x^{1/3}\) in the critical stationary chart. The two terms in (1) are then of size \(x^{8/3}\). This gives the critical quadratic-longitudinal balance before the outgoing simple-root chirp is valid at large positive \(\eta\). The precise logarithmic coefficient (5) matches the leading dynamic pole coefficient.

The full frozen-and-moving two-mode radiation polynomial contains cubic and quartic powers of longitudinal momentum, the mixed transverse quadratics, the time-dependent stationary connection, and lower terms. At bounded transverse variables, \(x\xi^3\) and the mixed \(x^2 B(U)\) terms scale as \(x^2\) in the critical balance, while \(\xi^4\) scales as \(x^{4/3}\). The next Taylor term \(t^2x^4\) also scales as \(x^{4/3}\). The actual cubic \(x T(U)\) has order \(x\) at bounded transverse amplitudes. These powers are lower than \(x^{8/3}\), but multiplication by the comparison reference of size \(x^{-7/6}\) does not give square-integrable residuals at those orders. For a fixed positive \(t\) and \(x\to\infty\), the true outgoing slope also includes higher parameter corrections. Substitution of the leading comparison phase at that slope generally leaves uncanceled quartic terms. Thus a coupled critical-source construction requires an eikonal and higher transport corrections adapted to the actual polynomial and a uniform residual analysis. Equations (1)–(16) establish strict critical-source loss for the specified comparison model.

## Replay

The accompanying Python/SciPy script evaluates the scalar profiles at \(a=\kappa=u_0=1\). It integrates (3), (7), and (10) in \(\log(1+\eta)\) up to \(\eta=10^5\), avoiding the subtractive form of the quadratic root. The result checks the logarithmic coefficient \(\eta(k-A_0\sqrt\eta)\to-1/(6c)=-0.09375\), the positive flux plateau (8), and the damping asymptotic \(d(\eta)\sqrt\eta\to1/4\). It also checks \(G^2 L=e^{4j/3}\), which follows by differentiating both sides using (7) and (10).

An independent numerical evaluation of the critical reference norm derivative uses \(\eta=t x^{4/3}\) in its radial integral. In fact
\[
 \lim_{t\downarrow0}\frac{\|w(t)\|^2-\|w(0)\|^2}{t}
 =\frac34\int_0^\infty\frac{G(\eta)^2-1}{\eta^2}\,d\eta .
\]
Near zero the integrand is bounded because \(G'(0)=0\), and it is integrable at infinity by the decay of \(G\). Differentiation of \(J=VG^2\) gives \((G^2)'=-(4/3)\eta J'\); thus integration by parts also identifies this integral with \(J(0)-J_\infty\). In the replay it is approximately \(0.5239704\), with \(J(0)=8/3\) and \(J_\infty\approx2.1426962\). It further checks the local eikonal, transport and damping equations at the critical source and several positive-time samples, including the differentiated damped amplitude and cutoff terms. The resulting equation discrepancies are below \(5\times10^{-14}\) in their respective relative normalizations. The analytic operator and residual arguments establish (16), while these numerical checks evaluate the comparison coefficients for a representative choice of the positive parameters.
