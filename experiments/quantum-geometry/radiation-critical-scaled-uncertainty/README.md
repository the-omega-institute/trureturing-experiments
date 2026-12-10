# Critical saddle exclusion at bounded normalized transverse action

The previous regular-flow and earlier-escape results for the actual two-standing radiation polynomial constrain compact longitudinal phase-space mass, at normalized transverse action \(j=\sqrt h\,\omega_0(2n+1)\), to the stable surface of an augmented classical saddle. We eliminate that remaining compact mass by a uniform logarithmic quantum uncertainty estimate. The transverse action in the augmented limiting dynamics decays with logarithmic time. We construct exact time-dependent comparison graph observables including this action, compensate the actual first-subleading scalar term, and transfer their localized expectation to the growing transverse channel window by the full metaplectic correction. The result is pointwise vanishing of the detected critical entrance norm on every compact longitudinal region separated from the zero-position line and every bounded normalized-action interval.

[Actual coupled polynomial and drift](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Critical record complement](https://github.com/the-omega-institute/trureturing-experiments/issues/2553) · [Actual finite-band and compact regular exclusion](https://github.com/the-omega-institute/trureturing-experiments/issues/2571) · [Actual compensated escaping packet calculation](https://github.com/the-omega-institute/trureturing-experiments/blob/4f9e213020c59d34301d5b2dfe41389a808a84f5/experiments/quantum-geometry/radiation-coupled-critical-packets/README.md)

## The local leading action and the scalar transformed row

Let a unit critical complementary record direction produce the homogeneous entrance trajectory \(u(c+h)\), with norm tending to one at \(h\downarrow0\). Work in the fixed critical shear and write \(h=e^{-\sigma}\), \(\epsilon=\sqrt h\). On each longitudinal end use the logarithmic scaled coordinate and unitary half-density
\[
 |x|=h^{-3/4}e^{q+q_*},\qquad
 w_\sigma(q)=|x|^{1/2}u(c+h,x),\qquad
 \pi=hD_q,\quad e^{4q_*}=\frac{3}{32a\kappa}.
\]
The reflected canonical convention is used on the negative end. The local diagonal leading scalar symbol at transverse index \(n\) is
\[
 p_{0,j}(\sigma,q,\pi)
 =a\pi^2-\tfrac34\pi-\kappa e^{4(q+q_*)}
                       +j_n(\sigma)e^{2(q+q_*)},
 \qquad j_n(\sigma)=\epsilon\omega_0(2n+1). \tag{1}
\]
Here \(a,\kappa>0\) and \(\omega_0>0\) are the actual fixed critical longitudinal quadratic, opening derivative and mixed transverse frequency. The connection \(-3\pi/4\) is from the moving logarithmic coordinate. The explicit Heisenberg derivative of \(\pi\) is \(-\pi\). Thus \(v=2a\pi-3/4\) obeys the leading equations
\[
 q'=v,\quad
 v'=-v+F(q)-d j_n(\sigma)e^{2q},\qquad
 F(q)=\tfrac34(e^{4q}-1),\quad d=4a e^{2q_*},\quad j_n'=-j_n/2 .\tag{2}
\]
The stable set for these augmented leading equations was classified in the normalized-action result.

Fix a sufficiently small \(J_0>0\) below. At a reference \(\sigma_0\) select a finite but growing window of physical oscillator indices \(0\le n\le N_0\), satisfying \(j_{N_0}(\sigma_0)\le J_0\). For all \(\sigma\ge\sigma_0\), these actions decrease. Use larger finite physical index windows with separations proportional to \(1/\epsilon_0\), where \(\epsilon_0=e^{-\sigma_0/2}\). Their largest index is \(K\le C/\epsilon_0\), with normalized actions at \(\sigma_0\) at most a fixed multiple of \(J_0\) within the enlarged small-action region. The actual normalized-action metaplectic proof applies uniformly on compact \((q,\pi)\) neighborhoods whose \(X=e^{q+q_*}\) stays separated from zero.

We specify its use with a varying \(h\). The actual transverse quadratic divided by \(\epsilon X^2\) differs from the definite \(K_0\) by \(O(\epsilon)\) smoothly, including the actual cubic term of order \(\epsilon^{3/2}X^{-1}\). Its near-identity symplectic diagonalization and full unitary \(U_\epsilon\) have parameter derivatives \(O(\epsilon)\) at the classical coefficient level, acting on the quantum growing window with uniform operator bounds. The compressed quadratic exponential estimates remain arbitrary-power small in the current \(\epsilon\), uniformly for \(\sigma\ge\sigma_0\). Indeed a fixed index margin proportional to \(1/\epsilon_0\) requires at least \(m_0\) factors of the fixed-band quadratic, with \(m_0\) proportional to \(1/\epsilon_0\). The tail power-series bound has terms \((C\epsilon/\epsilon_0)^m/m!\) for \(m\ge m_0\). For every fixed \(L\), extract \((\epsilon/\epsilon_0)^L\) and use the factorial tail in \(\epsilon_0\); this bounds the error by \(C_L\epsilon^L\), including after every required fixed differentiated order and graph weight. Larger fixed powers in the factorial argument absorb the finite \(K\)-dependent oscillator coefficients.

The longitudinal first Weyl connection and the polar correction of the normalized-action proof are valid with \(\partial_\sigma-\pi\partial_\pi\) used when differentiating a time-dependent Weyl symbol: this is exactly the derivative of \(\operatorname{Op}_{h(\sigma)}^w\) after changing the Fourier integration variable to unscaled momentum. The adiabatic intertwiner \(J_h\) is the full metaplectic Weyl map with its order-\(h\) polar correction and the order-\(\epsilon\) off-diagonal first connection correction. On the compact local tube and the safe channel windows it satisfies
\[
 \begin{split}
 (P_h^{\rm log}J_h-J_h E_h^w-ih\partial_\sigma J_h)\Lambda
                   &=O(h\epsilon),\\
 J_h^*J_h=1+O(h),\qquad J_hJ_h^*&=1+O(h) .
 \end{split}\tag{3}
\]
The localization \(\Lambda\) here and below is any smooth compact longitudinal cutoff in that tube, and the second line is understood there on the safe windows. All constants are uniform over the chosen \(\sigma_0,N_0\) for sufficiently large \(\sigma_0\). The operator estimate follows by the same direct diagonal gap cancellation, since the time derivative of the order-\(\epsilon\) correction also has order \(\epsilon\). The first diagonal row \(E_h\) includes the full transformed quartic of order \(h\) in these growing windows and the real diagonal Weyl and time connections, all bounded after division by \(h\).

More explicitly, the real scalar effective symbol in (3) has the local expansion
\[
 E_{h,n}=p_{0,j}+\epsilon p_1(q,\pi,j_n)
                              +{\cal E}_{n,h}(q,\pi),\qquad
 {\cal E}_{n,h}=O(\epsilon^{3/2}) .\tag{4}
\]
All fixed-order derivatives including \(\sigma\) have the same uniform bounds. Indeed the definite instantaneous mixed frequency expands as
\(\omega_\epsilon=\omega_0+\epsilon\omega_1(q,\pi)+O(\epsilon^{3/2})\), from its slope argument of order \(\epsilon\) and the cubic coefficient at order \(\epsilon^{3/2}\). Its contribution is \(j_n e^{2(q+q_*)}\omega_\epsilon/\omega_0\). The pure scalar longitudinal polynomial has its expansion through order \(\epsilon\) as in the fixed-index local calculation. Thus \(p_1\) is the combination of that scalar coefficient and \(j_n e^{2(q+q_*)}\omega_1/\omega_0\). The first Weyl and time connection corrections have order \(h=\epsilon^2\) uniformly on the growing windows and are included in \({\cal E}_{n,h}\). Changing to the logarithmic coordinate has only the displayed leading connection and further Weyl terms of at least order \(h\). This proves (4) for the actual polynomial, including its different cubic frequency order.

## Time-dependent bounded-slope graph observables

Choose smooth \(\widetilde F\) on the real line equal to \(F\) near zero, linear outside a bounded interval, with \(|\widetilde F'-3|\le\delta/2\), where \(\delta>0\) is a sufficiently small fixed constant. This is obtained by cutting off \(F'-3\) in a small interval about zero and integrating. Replace \(e^{2q}\) in the last force term of (2) by a bounded smooth function \(g(q)\) equal to it on the same neighborhood. Choose \(J_0\) sufficiently small so \(|d j g'|\le\delta/2\) on the enlarged allowed actions. For each fixed reference window \(n\le N_0\), extend \(j_n(\sigma)\) smoothly to the past of \(\sigma_0\) as a bounded function with uniform derivatives. For example take \(j_n(\sigma_0)e^{-f(\sigma-\sigma_0)/2}\), with \(f(s)=s\) near and above zero and constant for \(s\le-1\), interpolated smoothly in between. Its values stay at most a fixed multiple of \(J_0\). For \(\sigma\ge\sigma_0\) it agrees with the actual action.

The global modified force is
\[
 {\cal F}(\sigma,q)=\widetilde F(q)-d j_n(\sigma)g(q),\qquad
 R(\sigma,q)={\cal F}(\sigma,q)-3q.
\]
Its \(q\)-Lipschitz constant for \(R\) is at most \(\delta\); all higher \(q\) derivatives, the intercept and all positive time derivatives are bounded. We construct the two smooth invariant graphs for the time-dependent system \(q'=v,\ v'=-v+{\cal F}(\sigma,q)\) by an integral contraction. Set
\[
 \lambda_\pm=\frac{-1\pm\sqrt{13}}2,\quad b=\lambda_+-\lambda_-=\sqrt{13},
 \quad X_s=v-\lambda_-q,\quad Y_s=v-\lambda_+q .
\]
Then \(q=(X_s-Y_s)/b\) and
\[
 X_s'=\lambda_+X_s+R,\qquad Y_s'=\lambda_-Y_s+R.
\]
For a specified initial \(Y_s(0)=y\) at any time \(\sigma\), the unique bounded future solution solves on \(s\ge0\)
\[
 X_s(s)=-\int_s^\infty e^{\lambda_+(s-v)}
        R\big(\sigma+v,(X_s(v)-Y_s(v))/b\big)\,dv ,
\]
\[
 Y_s(s)=e^{\lambda_-s}y+\int_0^s e^{\lambda_-(s-v)}
        R\big(\sigma+v,(X_s(v)-Y_s(v))/b\big)\,dv .
\]
In the maximum sup norm of the two bounded trajectories the mapping is Lipschitz with constant at most
\(k=(2\delta/b)\max(\lambda_+^{-1},|\lambda_-|^{-1})<1\).
It maps bounded functions to bounded functions, since \(R\) grows at most linearly. Banach's theorem gives the graph \(X_s(0)=\Phi_-(\sigma,y)\). For the bounded past solution on \(s\le0\), fix \(X_s(0)=x\), use
\[
 X_s(s)=e^{\lambda_+s}x+\int_0^s e^{\lambda_+(s-v)}R(\sigma+v,q(v))\,dv,\qquad
 Y_s(s)=\int_{-\infty}^s e^{\lambda_-(s-v)}R(\sigma+v,q(v))\,dv .
\]
The same contraction gives \(Y_s(0)=\Phi_+(\sigma,x)\). These formulas are the exact bounded-solution graphs of the modified system. Their invariance follows by uniqueness of the bounded future or past solution after a finite evolution along the corresponding graph.

Differentiating the fixed-point equations in the initial scalar coordinate and the initial time gives derivatives governed by the same contraction bound. In particular \(\|\partial_y(X_s,Y_s)\|_\infty\le1/(1-k)\) in the first case and the analogous bound holds for \(\partial_x\) in the second. The differentiated graph slopes \(|\partial_y\Phi_-|\), \(|\partial_x\Phi_+|\) are therefore at most \(k/(1-k)\). Their higher derivatives are bounded inductively: the highest derivative is multiplied by the same Lipschitz coefficient, while the sources are finite products of previously bounded derivatives and bounded higher derivatives of \(R\). The time derivatives use the relative-time representations above and the uniformly bounded derivatives of the extended forcing, including its explicit time variable. This also gives the continuous dependence and smoothness of the fixed points, by difference quotients and the uniform contraction. Constants are independent of the reference window and its time.

Since \(q=(\Phi_-(y)-y)/b\) is a globally monotone invertible coordinate with derivative separated from zero, the first graph is \(v=s_-(\sigma,q)\). The second is likewise \(v=s_+(\sigma,q)\) using \(q=(x-\Phi_+(x))/b\). For sufficiently small \(\delta\), their \(q\) slopes differ uniformly by less than \(0.05\) from \(\lambda_-,\lambda_+\), respectively. All positive-order mixed derivatives in time and position are bounded as just proved. Both graph intercepts are bounded and their growth in \(q\) is at most linear. The stable graph intercept is in fact \(O(j_n(\sigma))\) for \(\sigma\ge\sigma_0\): the future forcing intercept is bounded by \(Cj_n(\sigma)\) and the zero-coordinate integral contraction gives this estimate, first at \(y=0\), then solving \(\Phi_-(y)=y\) using its small slope. The graphs satisfy the exact time-dependent equations
\[
 \partial_\sigma s+s\partial_qs=-s+{\cal F}(\sigma,q). \tag{5}
\]
Set \(a_X=-1-\partial_qs_-\), \(a_Y=-1-\partial_qs_+\). The uniform slope bounds give \(2\inf a_X+1>3.4\), \(-2\sup a_Y-1>3.4\), and the positive lower bound on \(\partial_qs_+-\partial_qs_-\).

The stable graph agrees with the actual augmented critical stable surface throughout a fixed matching interval \([-q_0,q_0]\) centered at zero, for all sufficiently small actions. Here \(q_0>0\) is chosen inside the interval where the modified force and \(g\) agree with their actual counterparts. Shrink the enlarged upper action bound to ensure both
\[
 d j e^{2q_0}<\tfrac12F(q_0),\qquad
 |s_-(\sigma,0)|<\tfrac12 q_0\,\inf(-\partial_qs_-)
\]
uniformly over the allowed actions and future times. The second condition is possible by the \(O(j_n(\sigma))\) intercept bound just proved. Hence the modified stable graph points strictly inward at both ends of the matching interval, and \(j_n\) decreases. Its future graph trajectory stays in this interval and also solves the actual force equation there. It has bounded \(q,v\), and the decaying action force makes it converge to the saddle by the bounded-future energy argument of the actual leading classification. Thus it belongs to the actual critical-arrival stable surface.

Conversely suppose an actual critical-arrival trajectory starts in \([-q_0,q_0]\) with one of these actions. At a first exit through \(-q_0\) its velocity is nonpositive, including a possible tangent contact. The force there and at every \(q<0\) is strictly negative, so it enters the lower outward regular region, contradicting critical arrival. At a first exit through \(q_0\) its velocity is nonnegative. For every later time and every \(q\ge q_0\) the force stays strictly positive, since \(F(q)e^{-2q}=(3/4)(e^{2q}-e^{-2q})\) is strictly increasing and the action decreases. Even if the exit has zero velocity, its instantaneous acceleration is positive. The trajectory therefore moves outward, eventually enters the far positive outward region, and escapes before criticality. This too contradicts critical arrival. Consequently the actual critical-arrival future stays in the matching interval, with bounded \(v\) by its damped equation and bounded forcing. It is a bounded future solution of the modified system, hence belongs to its unique future-bounded graph by the integral contraction. The two graphs therefore coincide throughout the matching interval, including the smaller cutoff transitions. Their stable graph on the future half-line depends smoothly only on the current action \(j_n(\sigma)\), because its entire future action is \(j_n(\sigma)e^{-s/2}\).

## Uniform subleading compensation and logarithmic derivative

Choose a scalar comparison potential of at most quadratic growth on the real \(q\)-line giving the modified force above, so that
\[
 -2a\,\partial_q V(\sigma,q)-\tfrac34={\cal F}(\sigma,q).
\]
Choose its scalar constant to agree with the local \(p_{0,j}\) potential in (1). Its derivatives of order two and above are uniformly bounded. Extend \(p_1\) and the local remainder \({\cal E}_{n,h}\) in (4) smoothly with fixed compact longitudinal cutoffs, equal to one on a smaller saddle chart. At \(\sigma\ge\sigma_0\) use the exact extended effective scalar row, and extend \(p_1\)'s bounded time dependence to earlier times by the specified extended action. The leading first-order graph variables are \(Z_X=v-s_-(\sigma,q)\) and \(Z_Y=v-s_+(\sigma,q)\). Equation (5) gives the exact leading operator identity \({\cal D}_0 Z=\{a_Z,Z\}_+/2\), where \({\cal D}\) includes the explicit derivative of \(\pi=hD_q\). The purely quadratic kinetic means its derivative on scalar multiplication is the exact symmetrized first derivative, including the time-dependent graph itself.

Define \(R_Z(\sigma,q,\pi)=\{Z,p_1\}\), with \(\{q,p_1\}=\partial_\pi p_1\), and \(\pi_s=(s+3/4)/(2a)\). For each graph solve the scalar compensation equation
\[
 (\partial_\sigma+s\partial_q)f_Z-(a_Z+1/2)f_Z
                       =-R_Z(\sigma,q,\pi_s). \tag{6}
\]
Use the future integral along the stable \(q\)-graph flow, weighted by the exponential of the negative integral of \(a_X+1/2\); use the negative past integral for the unstable graph with the opposite time direction and weight from \(a_Y+1/2<0\). Exactly as in the fixed-channel proof the bounded integrals solve (6), now with the explicit time dependence. The graph flows have uniformly contracting \(q\) derivatives in these respective directions, from their uniform slope signs. Differentiation of the integral using the damped scalar variational equations gives bounded \(f_Z\) and all fixed derivatives. For time derivatives, pass to the relative-time integration variable and use the bounded time derivatives of the graph fields and forcing. These constants are uniform for our growing index windows. The bounded source in (6) is compact in \(q\) and smooth, with uniform derivatives, since \(p_1\) is a compact extension and the graph derivatives are bounded.

Put \(Z_h=Z^w+\epsilon f_Z(\sigma,q)\). Its leading order-\(\epsilon\) defect after compensation factors through \(Z\): it is
\[
 R_Z(\sigma,q,\pi)-R_Z(\sigma,q,\pi_s)+(\partial_qf_Z)(v-s).
\]
The divided difference of \(R_Z\) and the bounded multiplication derivative give a smooth bounded factor \(r_Z(\sigma,q,\pi)\) with all required fixed derivative bounds. Weyl symmetrizing this factor with \(Z_h\) gives a second-order \(h^2\) error for the product, since the first terms cancel. The Poisson bracket of compact \(p_1\) with linear-momentum-plus-multiplication \(Z\), after division by \(h\), likewise has a bounded \(O(h^2)\) commutator remainder. The replacement of \(Z\) by \(Z_h\) in the order-\(\epsilon\) row adds a bounded \(O(\epsilon^2)\) term. The compact effective scalar remainder in (4) supplies a bounded derivative error \(O(\epsilon^{3/2})\). Thus for the full chosen scalar comparison,
\[
 {\cal D} Z_h=\tfrac12\{a_Z+\epsilon r_Z^w,Z_h\}_++E_{Z,h},
              \qquad \|E_{Z,h}\|\le C\epsilon^{3/2}. \tag{7}
\]
The constants and differentiated estimates are uniform in the reference window. The \(Z_h\) are self-adjoint scalar gauge momenta, and the coefficient in the anticommutator has the bounds of \(a_Z\) up to \(O(\epsilon)\). Its double commutator with \(Z_h\) is bounded \(O(h^2)\) by the bounded derivative Weyl calculus. The corrections are first computed on Schwartz functions at positive \(h\); the scalar comparison potential is quadratic-growth and its compact perturbations preserve the common graph moments on finite \(\sigma\) intervals. As before the kernel of each gauge resolvent preserves Schwartz at fixed \(h\).

For fixed constants \(\alpha>0,R>0\), define the bounded operator
\[
 {\cal F}_h(Z_h)=\int_{\alpha h}^{R^2}
                                    [s^{-1}-(Z_h^2+s)^{-1}]\,ds .
\]
Its bound is \(0\le{\cal F}_h\le L_{\max}=\log(R^2/(\alpha h))\). Its resolvent derivative is evaluated from (7). The error in differentiating its square is \(O(h^2)\) from the double commutator, and the term \(\{Z_h,E_{Z,h}\}_+\). The latter gives integrated error at most
\[
 C\epsilon^{3/2}\int_{\alpha h}^{R^2}s^{-3/2}\,ds
                     =O(\sqrt\epsilon),\qquad h=\epsilon^2 .
\]
This uses \(\|(Z_h^2+s)^{-1}\|\le s^{-1}\) and \(\|Z_h(Z_h^2+s)^{-1}\|\le(2\sqrt s)^{-1}\). The explicit lower endpoint derivative contributes \(Z_h^2/(Z_h^2+\alpha h)\). Thus the two inequalities are those of the fixed-channel logarithmic estimate, with uniformly bounded error \(O(h^{1/4})\) instead of \(O(\sqrt h)\): the \(X\) lower derivative contains \((2\inf a_X+1)Z_{X,h}^2/(Z_{X,h}^2+\alpha h)\), the negative of the \(Y\) upper derivative contains \((-2\sup a_Y-1)Z_{Y,h}^2/(Z_{Y,h}^2+\alpha h)\), and their other terms are bounded multiples of the two ratios with denominators \(Z_h^2+R^2\).

The two gauge momenta satisfy the same uniform uncertainty inequality
\[
 \frac{Z_{X,h}^2}{Z_{X,h}^2+\alpha h}
     +\frac{Z_{Y,h}^2}{Z_{Y,h}^2+\alpha h}\ge\tfrac9{10}.
\]
Indeed their gauge phase difference has second derivative bounded away from zero in unscaled units, from the uniform graph slope separation and bounded \(\epsilon f_Z\) derivatives. The same one-dimensional monotone phase integral estimate bounds the overlap of the momentum projections on \([-L\sqrt{\alpha h},L\sqrt{\alpha h}]\) by \(C L\sqrt\alpha\). The projection sum bound then gives the displayed inequality by choosing \(L\) large, then \(\alpha\) small. All constants can be fixed simultaneously over the growing channels.

Set the positive observable \(L_{n,h}={\cal F}_h(Z_{X,h})-{\cal F}_h(Z_{Y,h})+L_{\max}\). It is bounded above by \(2\sigma+C\). Its derivative has lower bound \(1+3.4(0.9)\) minus a fixed multiple of the two large-coordinate ratios and \(O(h^{1/4})\). This compensation is uniform as \(n\) grows, because the leading action has been included exactly in (1) and (5).

## Local uncertainty in the full growing channel window

Choose the real product symbol \(\lambda(q,\pi)=\chi(q)\eta(\pi)\), between zero and one, with \(\chi\) even and nonincreasing for positive \(q\), supported in the matching force interval and equal to one near zero. The momentum cutoff \(\eta\) is one on a neighborhood of all the local stable graph momenta over this support for \(j\le 2J_0\); here and below choose the enlarged actions small enough for the preceding uniform graph arguments. Its support is compact. Shrinking \(J_0\) ensures that on the \(q\)-transitions the stable graph has the inward sign uniformly, since these transitions are separated from zero and the stable intercept is \(O(j)\). The Weyl cutoff \(\Lambda\) has compact smooth position guards on both sides equal to one near the symbol support. The cutoffs can be chosen to equal one on common small saddle neighborhoods for these actions.

The comparison derivative \(B_{n,h}={\cal D}\Lambda\) has real leading symbol \(b_j\) from the vector field (2) including explicit \(-\pi\partial_\pi\). The compact derivative remainder is \(O(\epsilon)\) uniformly. There is a smooth partition of its leading symbol into a good part \(b_{j,\rm good}\) and bad part \(b_{j,\rm bad}\), with \(\lambda b_{j,\rm good}\ge0\) and the bad part in a fixed compact support away from the union of actual stable curves at all these small actions. On the \(q\)-transitions a fixed neighborhood of the stable graph has inward velocity and good sign; where \(\chi'=0,\eta=1\) the derivative vanishes identically. The momentum transitions are separated from the stable graph by a fixed margin. These facts and sufficiently small \(J_0\) give a common smooth splitting and uniform bounds for all \(j\) in the enlarged interval.

On \(\Lambda\)-localized comparison vectors, the two large-coordinate ratios are bounded by arbitrarily small multiples of the localized squared norm, up to arbitrary-power small errors, by choosing fixed large \(R\). This is the compact first-order momentum bound \(Z_h\Lambda=(\widetilde Z_h)^w\Lambda+O(h^L)\) for a bounded symbol agreeing on the cutoff support. The constants for the graphs and corrections there are uniform. With loss at most \(0.3\) and large enough \(\sigma_0\), the logarithmic derivative on these vectors is bounded below by \(7/2\) times their localized squared norm, up to negligible errors, since \(1+3.4(0.9)-0.3>7/2\).

Transfer the finite diagonal channel observables \(\Lambda L_{n,h}\Lambda\) to the actual Hilbert space by the jointly constructed metaplectic intertwiner \(J_h\) in (3). Use the physical guards in both longitudinal end charts, and the fixed finite interior input window \(\Pi_{N_0}\) over \(\sigma\ge\sigma_0\). Denote its dressed scalar coordinate vector by \(z_\sigma=\Pi_{N_0}J_h^*w_\sigma\). The diagonal logarithm matrices \(L_h\) have uniform norm at most \(2\sigma+C\). The previous high-action regular and earlier-escape exclusions imply
\[
 \|\operatorname{diag}(b_{j_n,\rm bad}^w)z_\sigma\|
                           \le C h^{1/4}. \tag{8}
\]
To see why this estimate is uniform in the entire window, its compact bad supports are disjoint from the stable surface for the slightly enlarged action interval. Cover the combined longitudinal and action support by finitely many product regions contained in the regular or earlier-escape sets, and use the uniform operator estimates there. Their finite smooth action partition acts by the fixed diagonal normalized index. The dressed map \(J_h^*\) is microlocally bounded and preserves any fixed longitudinal support margin by its uniform symbol estimates. It preserves fixed normalized-action margins up to arbitrary-power small tails by the relative-index metaplectic estimates and the finite-band corrections. Thus one can insert the corresponding enlarged physical longitudinal/action cutoff before \(J_h^*\), with an arbitrary-power error, and apply the actual high-action exclusion to the physical entrance. This argument uses operator estimates on the full action projectors, so introduces no factor for the number of channels.

The good cutoff contribution has the same bounded commutator proof as in the fixed-channel local uncertainty. For every fixed smooth compact scalar operator \(B\), \([Z_h,B]=O(h)\) uniformly. The resolvent integral gives \([L_{n,h},B]=O(\sqrt h)\), since \(\int_{\alpha h}^{R^2} h s^{-3/2}ds=O(\sqrt h)\). For the positive square root the integral identity for \(L^{1/2}\) gives \(\|[L_{n,h}^{1/2},B]\|=O(h^{1/4})\), by splitting the integral bound at the commutator norm. These estimates also hold for the diagonal collections of \(B\) here, by taking the supremum over the channel, with their uniform derivatives. Therefore the good cross term differs from the positive-square-root-conjugated anticommutator \(L_h^{1/2}(\Lambda B_{\rm good}+B_{\rm good}\Lambda)L_h^{1/2}\) by \(O(h^{1/4}(1+\sigma))\). Its middle operator has principal nonnegative scalar symbol in every channel, so its lower bound is \(-Ch\) uniformly, by the compact Weyl positivity estimate. The bad cross term is bounded on the actual dressed trajectory by \(Ch^{1/4}(1+\sigma)\), using (8) directly and the logarithm norm. The derivative remainder \(O(\epsilon)\) and the intertwining error (3), after division by \(h\), give \(O(\epsilon(1+\sigma))\), again in full matrix operator norm.

Return to physical variables for the expectation derivative. For each fixed reference \(\sigma_0,N_0\), the observable \(J_h\Pi_{N_0}\Lambda L_h\Lambda\Pi_{N_0}J_h^*\) has a finite transverse range (use the safe compressed window) and guarded smooth compact longitudinal kernel at every finite strict time interval. Its physical time derivative has a Schwartz kernel as in the fixed-channel argument, by the scalar gauge Fourier-resolvent representation between smoothing guards. Multiplying by any fixed power of the physical oscillator on both sides gives continuous Hilbert–Schmidt families on compact strict intervals. Finite physical Hermite projections therefore approximate the observable and its derivative in the operator norms of both polynomial actions, using the bounded \(A(t)W^{-2},W^{-2}A(t)\). The weak finite-coordinate equation of the actual entrance gives the expectation derivative by integration. The comparison construction does not require a time-dependent maximal-domain assumption for that path.

Sum the two reflected end observables, whose physical supports are disjoint. Write their expectation as \({\cal M}(\sigma)\) and their dressed localized mass as
\[
 a_{N_0}(\sigma)=
        \sum_\pm \|\Lambda_\pm\Pi_{N_0}J_{h,\pm}^* w_{\sigma,\pm}\|^2.
\]
The derivative proof and positivity give, with constants independent of the reference window,
\[
 0\le{\cal M}\le(2\sigma+C)a_{N_0},\qquad
 {\cal M}'\ge\tfrac72a_{N_0}
                     -C(1+\sigma)e^{-\sigma/4}.
\]
The dressed maps and cutoffs have uniformly bounded norms, so \(a_{N_0}\) is bounded and \({\cal M}=O(\sigma)\). The integrating factor \((2\sigma+C)^{-7/4}\), applied exactly as in the fixed-channel uncertainty proof, tends to zero when multiplied by \({\cal M}\). Integrate its derivative lower bound to infinity to obtain \({\cal M}(\sigma)\le C(1+\sigma)e^{-\sigma/4}\). Then integrate the original mass inequality to infinity. We conclude
\[
 \boxed{\displaystyle
 \int_{\sigma_0}^\infty a_{N_0}(\sigma)\,d\sigma
                \le C(1+\sigma_0)e^{-\sigma_0/4},
 \qquad j_{N_0}(\sigma_0)\le J_0 .}\tag{9}
\]
The constants are uniform as the reference grows and \(N_0\) is of order \(e^{\sigma_0/2}\). Keeping the same physical index window for each future integration is important. Its normalized action decreases along that future, which is why the modified force, the connection estimates and the compression margins all remain uniform. The local mass in this proof is in the actual metaplectically dressed channels. No claim that their near-identity symplectic transformations converge to identity in quantum operator norm on this growing window is used.

## Pointwise exclusion on any bounded action and compact nonzero position support

Let \(\chi\) be any smooth compact longitudinal cutoff with support separated from \(X=0\), and \(I\subset[0,\infty)\) a compact normalized-action interval. Put
\[
 A_h=\chi^w\otimes\Pi_{I,\epsilon},\qquad
 m_h=\|A_h\mathcal D_hu(c+h)\|^2,\qquad
 g_h=\mathcal D_h^{-1}A_h^*A_h\mathcal D_hu(c+h),
 \qquad \epsilon=\sqrt h .
\]
Then \(\|g_h\|\le C\sqrt{m_h}\). The high-action regular and earlier-escape estimates localize \(g_h\), with norm error \(O(h^{1/4})\), to any prescribed fixed neighborhood of the compact stable subset of the combined longitudinal and normalized-action support. To make this precise, choose a smooth partition in all three combined variables, represented in action by the fixed diagonal \(j_{n,\epsilon}\), and longitudinally by Weyl cutoffs. The pieces in the complement of the chosen stable neighborhood are in compact regular or earlier-escape regions with open margins. Apply the two uniform estimates to these finitely many pieces. Symbolic composition errors from the longitudinal products can be made arbitrary-order, and the diagonal action cutoffs introduce no longitudinal derivative losses. This is the same support localization as for fixed channels, now uniform in the normalized-action cutoff.

The leading flow on the augmented stable set approaches the saddle uniformly on every compact stable subset. Here is a direct verification of its uniformity. For all initial data in such a compact set \(J\) is uniformly bounded and decreases exponentially. The stable trajectories cannot enter the lower outward region \(q<0,v\le0\) or the upper outward region \(q>q_+,v\ge0\) for a common sufficiently large \(q_+\), by the leading classification. Thus \(q,v\) remain uniformly bounded: \(q\) cannot cross beyond these boundaries in an outward direction, and \(v\) satisfies a damped equation with bounded forcing on the resulting compact \(q,J\) range. If convergence to zero were not uniform, shift contrary trajectories in logarithmic time to their offending times tending to infinity. The uniform boundedness and differential equations give a subsequential entire bounded trajectory of the limiting \(J=0\) system, on every finite positive and negative shifted interval, with a nonzero central value. Such an entire bounded trajectory of \(q'=v,v'=-v+F(q)\) must vanish. Its energy \(v^2/2-\int_0^q F\) decreases by precisely \(-v^2\). Boundedness implies \(v\to0\) at both time ends, by bounded derivatives and the integrated square bound. The equation then forces \(q\to0\) at both ends. The two energy limits are equal, so the integrated square is zero and the trajectory is constant zero. This contradiction proves the required uniform stable convergence.

Choose a fixed \(\Delta>0\) so large that the leading log flow maps every point of the compact stable subset into the interiors of the saddle cutoffs used above for all durations \(d\in[\Delta,\Delta+1]\). Also take \(\Delta\) large enough that the entire slightly enlarged initial action window, multiplied by \(e^{-\Delta/2}\), lies well inside \(J_0\). A sufficiently small fixed neighborhood of that compact stable subset has the same finite-time properties, by uniform ODE dependence. The flow segment stays compact in the nonzero-position chart for these fixed durations. Let \(N_0(h)\) include the enlarged initial index window, with the fixed normalized-action margin, so that at reference \(-\log h+\Delta\) one has \(j_{N_0(h)}\le J_0\).

For \(h'=he^{-d}\), let \(R_{h,d}=V(c+h,c+h')^*\). On the localized physical test \(g_h\), the compact high-action diagonal propagation with the full metaplectic correction approximates this reversed contraction over that fixed finite segment and localizes the terminal scalar channels to the propagated tube, up to \(O(\epsilon)\) uniformly. This is the compact proof of (3) on a finite reversed interval with \(h\) fixed, including its uniform scalar flow localization. At the terminal coordinate change to \(h'\), \(X'=e^{-3d/4}X\), \(P'=e^{-d/4}P\), and hence \(\epsilon'P'/X'=\epsilon P/X\), \((\epsilon')^{3/2}/X'=\epsilon^{3/2}/X\). The actual underlying instantaneous transverse quadratic is the same at that physical time in the two charts, up to its common positive scalar factor. In particular we may use the same explicit positive symplectic normalization for the leading metaplectic map. Its polar and off-diagonal connection corrections on the two compact tubes differ by at most \(O(\epsilon)\) in norm since both are of that size, with uniform bounds. The fixed point transformation from scaled longitudinal coordinates to the logarithmic chart has the ordinary local Weyl expansion, also with uniform symbol derivatives on these compact tubes. The normalized action there is reduced by \(e^{-d/2}\), so the terminal channel indices lie inside the fixed physical window \(N_0(h)\) of (9). Thus the physical guarded operator
\[
 {\cal B}_{h'}=
   \sum_\pm J_{h',\pm}\Pi_{N_0(h)}\,\Lambda_\pm\,
                         \Pi_{N_0(h)}J_{h',\pm}^*
\]
in its corresponding end charts acts on \(R_{h,d} g_h\) as identity up to \(O(h^{1/4})\) in norm, uniformly in \(d\in[\Delta,\Delta+1]\). This uses the local scalar cutoff and the near-unitarity (3) of the full dressed maps on their safe windows, together with contractivity on the original \(O(h^{1/4})\) omitted stable-neighborhood tail. The notation for \({\cal B}_{h'}\) includes return to the physical Hilbert coordinate. It is self-adjoint, and
\(\|{\cal B}_{h'}u(c+h')\|\le C\sqrt{a_{N_0(h)}(-\log h')}\) by the uniform dressed operator norm.

The overlap identity on the actual entrance is exact:
\[
 m_h=\langle g_h,u(c+h)\rangle
            =\langle R_{h,d}g_h,u(c+h')\rangle .
\]
It follows from the homogeneous forward evolution, without approximating the unlocalized mass of the entrance. Insert the self-adjoint \({\cal B}_{h'}\), use its identity error on the transported test and \(\|g_h\|\le C\sqrt{m_h}\). Then
\[
 m_h\le C\sqrt{m_h}\sqrt{a_{N_0(h)}(\sigma+d)}+C h^{1/4}
       \le\tfrac12 m_h+C'a_{N_0(h)}(\sigma+d)+C h^{1/4},
       \qquad \sigma=-\log h.
\]
Integrate in \(d\) over \([\Delta,\Delta+1]\) and apply (9) at the reference \(\sigma+\Delta\). Its uniform constants are crucial because \(N_0(h)\) grows as \(h\downarrow0\). We obtain
\[
 \boxed{\displaystyle
 \|(\chi^w\otimes\Pi_{I,\sqrt h})\mathcal D_h u(c+h)\|^2
          \le C_{\chi,I}(1+|\log h|)\,h^{1/4}. }\tag{10}
\]
Thus even normalized-action windows reaching transverse occupation of order \(h^{-1/2}\) have no compact critical-scale entrance mass away from the zero-position line. The uncontrolled scales include mass concentrating at \(X=0\) with bounded \(P,j\), unbounded scaled longitudinal coordinates, and unbounded \(j\). Excluding those possibilities for fixed physical complementary directions would settle whether the critical record complement vanishes.

## Replay

The companion replay checks the exact leading action-dependent saddle equations, the uniform integral-contraction and slope constants, and the corrected derivative orders in (7)–(10). It computes representative actual first-subleading frequency and scalar coefficients from the pinned critical symbol producer. A two-sided bounded-solution integral diagnostic illustrates the graph slopes and their time-dependent action intercepts for the compact-modified force. The uniform operator result (10) follows from the proof above.
