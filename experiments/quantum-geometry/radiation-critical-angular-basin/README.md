# High-radius exclusion throughout the leading outgoing angular basin

The actual moving outgoing-cone estimate can be extended to a compact exhaustion of the whole leading angular attraction basin. The radial cutoff now uses a smooth remaining escape time, which permits trajectories whose longitudinal position initially decreases before turning outward. The leading angular system is explicitly integrable, including its hyperbolic separatrix. The resulting actual quantum estimate is uniform over arbitrarily large longitudinal radii and does not impose a bound on the transverse occupation index.

[Actual two-standing coefficients](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Compensated actual critical outgoing packets](https://github.com/the-omega-institute/trureturing-experiments/blob/4f9e213020c59d34301d5b2dfe41389a808a84f5/experiments/quantum-geometry/radiation-coupled-critical-packets/README.md) · [Forward crossing and trace balance](https://github.com/the-omega-institute/trureturing-experiments/blob/61ad7893830954b3711822307831d559ea0ae9bc/experiments/quantum-geometry/radiation-coupled-all-target-closure/README.md) · [Critical record complement](https://github.com/the-omega-institute/trureturing-experiments/issues/2553)

## Exact angular attraction basin of the leading model

We use the actual fixed critical canonical shear, the increasing reverse local time \(\tau=(c+h-t)/\hbar\), and the same physical radius scaling as in the direct moving outgoing-cone construction:
\[
 \epsilon=\sqrt h,\quad R\ge L_*h^{-3/4},\quad
 \lambda=(\epsilon^2R^2)^{-1},\quad \hbar=\epsilon\lambda,\quad
 \omega=\lambda/\epsilon\le L_*^{-2}.
\]
Here \(x=RX,\ \eta=\epsilon RP,\ U=Q/\sqrt\lambda\) and the two semiclassical parameters are \(\hbar,\lambda\). The full exact reversed scaled generator in \(i\hbar\partial_\tau\) has principal quartic
\[
 H_4=X^4\big[f_{\epsilon,\omega}(\tau,Y)+Z^TB(\tau,\epsilon Y)Z
                                  +\epsilon^2 E_4(\tau,Z)\big],
 \quad Y=P/X,\quad Z=Q/X .
\]
On all fixed bounded angular sets \(f_{\epsilon,\omega}=aY^2-\kappa(1-\omega\tau)+O(\epsilon)\) with \(a,\kappa>0\) and the corresponding fixed derivative bounds. The normalized transverse matrix \(B\) is positive definite with all positive-order \(Y\) derivatives \(O(\epsilon)\). These are the same actual coefficient estimates used in the direct outgoing-cone proof. The leading model for the following angular classification is \(f_0=aY^2-\kappa\) and the limiting definite transverse quadratic \(B_0\).

Write
\[
 \rho_0=\sqrt{\kappa/a},\quad c_0=\sqrt{a\kappa},\quad
 y=Y/\rho_0,\quad j=Z^TB_0Z/\kappa,\quad \ell=X^{-2}.
\]
Then \(j\ge0\). The exact angular equations of the leading model, in dimensionless angular time \(d\sigma=c_0X^2d\tau\), are
\[
 y'=4(1-y^2)-2j,\qquad j'=-4yj,\qquad
 \ell'=-4y\ell.                                                       \tag{1}
\]
A prime denotes \(d/d\sigma\). For the angular reduction the potentially fast transverse rotation cancels from \(j'\); the transverse radius decreases as \(X\) increases. This is the same quadratic-rotation cancellation as in the actual cone proof.

Define
\[
 \Delta=y+1-\tfrac12 j.
\]
An exact calculation gives
\[
 \Delta'=4(1-y)\Delta.                                                \tag{2}
\]
The equilibria in the physical half-plane \(j\ge0\) are \((1,0)\), \((-1,0)\), and \((0,2)\). The stable manifold of the saddle \((0,2)\) is the affine line \(\Delta=0\) in that half-plane with \(j>0\). More precisely on \(\Delta=0\), (1) implies
\(j'=2j(2-j)\), so every point of that line with \(j>0\) tends to the saddle. The \(j=0\) point is \((-1,0)\). The eigenvalues at the saddle are \(4,-4\), since the Jacobian is \(\bigl(\begin{smallmatrix}0&-2\\-8&0\end{smallmatrix}\bigr)\), and at the attracting point they are \(-8,-4\).

For \(\Delta>0\) put
\[
 r=1/\Delta,\qquad v=j/\Delta,\qquad u=r-\tfrac12-\tfrac12 v .
\]
The inverse is \(\Delta=1/r\), \(j=v/r\), \(y=(1+v/2)/r-1\), and \(r=u+1/2+v/2\). In these coordinates (1)–(2) give the exact linear relations
\[
 v'=-4v,\qquad u'=-8u,\qquad r'=-8r+4+2v .                            \tag{3}
\]
Let \(q=e^{-4\sigma}\). Their solution is
\[
 v(\sigma)=v(0)q,\quad u(\sigma)=u(0)q^2,\quad
 r(\sigma)=\tfrac12+\tfrac12 v(0)q+u(0)q^2
          =\tfrac12(1-q^2)+\tfrac12 v(0)q(1-q)+r(0)q^2 .
\]
The last expression is positive for \(0\le q\le1\) whenever \(r(0)>0\) and \(v(0)\ge0\). Hence there is a global angular solution with \(y\to1,\ j\to0\). By (2), no initial point with \(\Delta\le0\) can approach \((1,0)\). Therefore
\[
 \boxed{\mathcal B=\{(y,j): j\ge0,\quad y+1-j/2>0\}}                  \tag{4}
\]
is exactly the attraction basin of the positive root in the physical leading angular half-plane. This includes initially reverse-inward points \(-1<y<0,\ 0\le j<2(y+1)\). For such a point the radial position initially decreases, but the angular solution eventually crosses \(y=0\) and approaches \(y=1\). Their finite position during that turn causes no singularity in (1).

Equation (2) also gives the radial scale explicitly:
\[
 \ell(\sigma)=\ell(0)\frac{r(0)}{r(\sigma)}e^{-4\sigma}.
\]
Indeed \(\Delta'/\Delta=4(1-y)\), and combine this with \(\ell'/\ell=-4y\). Thus \(\ell(\sigma)\to0\) and the physical local time to escape is finite for every point of (4). The smooth remaining time factor \(T\) is
\[
 T(y,j)
 = \frac{r}{4c_0}\int_0^1
  \frac{dq}{\tfrac12(1-q^2)+\tfrac12 vq(1-q)+r q^2},\qquad
             \tau_{\rm esc}=\ell T .                                \tag{5}
\]
Its integrand denominator is bounded below on every compact subset of \(\mathcal B\), since \(r>0,v\ge0\). It remains positive on a sufficiently small open neighborhood in \((y,j)\), including across \(j=0\). Thus \(T\) is smooth with bounded derivatives on each such compact neighborhood and strictly positive. This formula includes the initially inward portion of the basin; it integrates through the turning point.

Let \(G=(4(1-y^2)-2j,-4yj)\) denote the dimensionless angular field. The exact escape-time differential identity is
\[
              c_0(GT-4y T)=-1 .                                     \tag{6}
\]
For a direct verification, write \(p(q)=1/2+(v/2)q+u q^2\). By (3),
\(G p=-4 q p'\) and \(G r=-4(1-y)r\). Therefore
\[
 (G-4y)(r/p)=-4r\,\frac{d}{dq}(q/p).
\]
Integrate from \(0\) to \(1\), using \(p(1)=r\), in (5). This proves (6), also at \(j=0\). It is the escape time itself which decreases along the leading Hamiltonian even when \(\ell\) is initially increasing.

## An explicit compact exhaustion and its actual differential sign

For every fixed compact set \(K_{\rm ang}\subset\mathcal B\), choose constants
\[
 0<r_a<r_b<1/4,\qquad 0<J_a<J_b
\]
such that \(r\ge r_b\) and \(u^2+v^2\le J_a\) on \(K_{\rm ang}\). Define an angular cutoff
\[
 a_{\rm ang}(y,j)=\alpha(u^2+v^2)\,\zeta(r),
\]
where \(\alpha\) is a smooth nonincreasing cutoff equal to one on \([0,J_a]\) and zero on \([J_b,\infty)\), and \(\zeta\) is a smooth nondecreasing cutoff equal to zero on \((-\infty,r_a]\) and one on \([r_b,\infty)\). Each cutoff has values in \([0,1]\). Extend the product by zero when \(\Delta\le0\). This defines a compactly supported smooth angular symbol on the physical half-plane, with a smooth extension in a neighborhood thereof. To check its support, \(u,v\) are bounded where the product or either active derivative is supported. Hence \(r=u+1/2+v/2\) is bounded and \(r\ge r_a>0\) there. The inverse gives bounded \(y,j\) and \(\Delta\) separated from zero. The extension across \(\Delta=0\) is smooth by that separation. The domain for \(T\) can be extended to a slightly larger compact angular support with the same lower denominator bound in (5); extend \(T\) smoothly as a positive function off this neighborhood when multiplying by the angular cutoff.

By (3) the leading derivatives on the two angular transitions have strict signs:
\[
 G(u^2+v^2)=-16u^2-8v^2\le -8J_a
                        \quad\text{if }J_a\le u^2+v^2\le J_b,
\]
\[
 G r=-8r+4+2v\ge 4-8r_b>2
                        \quad\text{if }r_a\le r\le r_b,\quad j\ge0 .
\]
Thus \(G a_{\rm ang}\ge0\) throughout the physical half-plane. Increasing \(J_a,J_b\) and decreasing \(r_a,r_b\) exhausts (4) by compact angular subsets. In particular all fixed compact pieces of its initially inward region are included.

Return to the actual polynomial. In the actual angular variables now define
\[
 y=Y/\rho_0,\qquad j=Z^TB(\tau,\epsilon Y)Z/\kappa ,
\]
using the actual time and slope dependent \(B\). Use the same functions \(\Delta,r,v,u,a_{\rm ang}, T\) of these two scalar variables. On the support and active transitions of \(a_{\rm ang}\), \(y,j\) are bounded by the above inverse formulas. The actual \(B\) is positive definite on that bounded \(Y\) window for sufficiently small \(\epsilon\), so \(j\ge0\) there and \(|Z|\) is bounded as well. This ensures that even if the polynomial matrix \(B\) at unbounded \(Y\) is not positive, the defined cutoff has no extraneous angular support there. The derivative bounds for all coefficient ratios are uniform on this fixed compact angular neighborhood.

Let \(D_\tau=\partial_\tau+\{\,\cdot\,,H\}_\epsilon\), with longitudinal Poisson factor one and transverse factor \(1/\epsilon\). The actual homogeneous identities give, on every such fixed compact angle and sufficiently large positive \(X\),
\[
 \begin{split}
 \frac{D_\tau y}{c_0 X^2}
       &=4(1-y^2)-2j+O_K(\epsilon+\omega\tau+X^{-1}),\\
 \frac{D_\tau j}{c_0 X^2}
       &=-4yj+O_K(\epsilon+\omega\tau+X^{-1}),\\
 D_\tau\ell&=-4c_0y+O_K(\epsilon+\omega\tau+X^{-1}).
 \end{split}                                                        \tag{7}
\]
We detail the uniformity. For the principal \(X^4F\),
\(\dot Y=X^2(-4f_{\epsilon,\omega}-2I_B)\),
\(\dot Z=X^2(\epsilon^{-1}\mathsf J F_Z-F_Y Z)\) and
\(\dot\ell=-2F_Y\), where \(I_B=Z^TBZ\). The first follows from the exact Euler cancellation of the pure transverse quartic. In the derivative of \(I_B\) the leading fast term \(2(BZ)^T\mathsf J(2BZ)\) vanishes identically. The mixed slope derivative \(I_{B,Y}\) and the remaining fast term from \(\epsilon^2 E_4\) produce \(O_K(\epsilon X^2)\). Since \(F_Y=2aY+O_K(\epsilon+\omega\tau)\), this proves the principal part of (7), along with the bounded explicit derivative of \(B\) divided by \(X^2\). The actual lower mixed cubic coefficient \(\epsilon\sqrt\lambda XQ^2\) gives at most \(O_K(\sqrt\lambda X)\) in the transverse angular derivative before division by \(X^2\). The other lower monomials \(\lambda X^2,\epsilon\lambda^{3/2} X,\hbar^2,\epsilon^2\lambda Q^2\) give \(O_K(1)\) or smaller. In \(\dot\ell\) all lower terms have their extra inverse-radius powers. All estimates hold with every fixed angular derivative on the compact support, because the same algebraic cancellations are identities before differentiation. Fixed phase derivatives obey the corresponding homogeneous decay powers of \(X\). In particular the estimates in (7) apply through \(y=0\); no simple-root division is made.

For the time-to-escape variable \(\ell T(y,j)\), apply (6)–(7):
\[
 D_\tau(\ell T)
       =-4c_0 y T+c_0 GT
                 +O_K(\epsilon+\omega\tau+X^{-1})
       =-1+O_K(\epsilon+\omega\tau+X^{-1}).                           \tag{8}
\]
The positive factor \(T\) and its derivatives are uniformly bounded on the compact chart, and are bounded below there. Choose \(X\) sufficiently large, \(\tau\) sufficiently short and \(\epsilon\) sufficiently small, depending only on the chosen compact exhaustion piece. Equations (7) and the strict transition margins above then give \(D_\tau(u^2+v^2)<0\) on the active \(\alpha\) transition and \(D_\tau r>0\) on the active \(\zeta\) transition, and (8) gives \(D_\tau(\ell T)<-1/2\) on the entire angular support. These choices are uniform over \(R\ge L_* h^{-3/4}\), since \(\omega\le L_*^{-2}\).

Fix \(v_*\in(0,1/2)\) and choose a sufficiently small \(\ell_{\max}>0\). Take a smooth nonincreasing scalar cutoff \(a_{\rm rad}\) supported below \(\ell_{\max}\), with value one in a smaller interval containing zero. The larger symbol
\[
 \beta(\tau,X,P,Q)
      =a_{\rm rad}(\ell T(y,j)+v_*\tau)\,a_{\rm ang}(y,j),\qquad
 b=\beta^2                                                        \tag{9}
\]
is smooth and zero off the positive-position angular chart, including \(X\le0\). In fact its support has \(X^{-2}\le\ell_{\max}/\min T\), so choose \(\ell_{\max}\) to ensure the position threshold of (7)–(8). All its angular derivatives are supported in the compact neighborhood just discussed. Decrease \(\ell_{\max}\) so that the terminal local time \(\tau_1=\ell_{\max}/v_*\) is within the previous short-time bounds and \(\omega\tau_1<1/2\). All three scalar cutoff factors in (9) now have nonnegative \(D_\tau\) derivative on their active transitions, after multiplying by the other retained factors. In particular
\[
       D_\tau b\ge0\quad\text{pointwise},\qquad
                       \beta(\tau_1)\equiv0 .                      \tag{10}
\]
This is a moving cutoff around the compact exhausted portion of the basin, including an arbitrarily large initial radius tail. The use of the actual angular variables \(j=I_B/\kappa\) includes the exact fast transverse rotation cancellation. The cutoff derivative in (10) is controlled even where the reversed instantaneous radial velocity is inward.

## Actual quantum exclusion without transverse index restriction

We give the operator consequence of (10), using the same shifted dual form argument as the previous direct outgoing-cone proof. The symbol \(b\) is uniformly of order zero and supported in an angularly bounded cone with \(X\) above a fixed threshold. Its fixed phase derivatives of order \(k\) are \(O(X^{-k})\). The nonnegative symbol \(D_\tau b\) has order two, with fixed derivatives of order \(k\) bounded by \(C_KX^{2-k}\). This follows from (7)–(8) and the underlying exact cancellations, after applying the smooth cutoffs on the compact chart. In particular its second and all higher fixed derivatives are uniformly bounded. Taylor expansion against the centered coherent-state Gaussian of the two semiclassical parameters \(\hbar,\lambda\) gives the order-zero operator difference \(O(\hbar+\lambda)\) between the Weyl and anti-Wick quantizations of \(D_\tau b\). Indeed its symbol differences have uniform sup bounds \(C_\alpha(\hbar+\lambda)\) after any fixed derivative of order \(|\alpha|\), by the bounded derivatives of order \(|\alpha|+2\); the bounded-derivative Weyl estimate is uniform under the separate semiclassical dilations. The anti-Wick form is positive. The exact polynomial Weyl commutator divided by \(\hbar\) has only the leading Poisson derivative and terms with three derivatives on each factor. The latter have coefficients bounded by \(\lambda^3/\hbar=\lambda^2/\epsilon=O(\epsilon)\) and order-minus-two symbols with uniform derivatives, since the full scaled polynomial coefficients are uniformly bounded. Hence
\[
       \partial_\tau b^w+\frac i\hbar[H^w,b^w]\ge -C_K\epsilon .
                                                                         \tag{11}
\]
Here and below the right side denotes a scalar multiple of the identity form. For reading this form as a norm, the coherent-state isometry \(T_{\rm coh}\) gives
\(\|T_{\rm coh}^*M_\beta T_{\rm coh}v\|^2
 \le\langle v,T_{\rm coh}^*M_{\beta^2}T_{\rm coh}v\rangle\).
The same uniform anti-Wick comparison for the bounded symbols \(\beta,\beta^2\) yields
\[
             \|\beta^w v\|^2\le
                  \langle v,b^w v\rangle+C_K\epsilon\|v\|^2 .       \tag{12}
\]

Use a lower imaginary time shift \(-i\hbar\delta\) at each fixed \(h,R\). Write the shifted scaled generator as \(C_\delta-i\hbar\delta D_\delta\), with \(D_\delta\) having the positive elliptic principal symbol from the actual positive analytic drift. Let the shifted reverse propagator be \(U_\delta(\tau,s)\). For a terminal datum \(\psi\), let \(w_\delta(\tau)=U_\delta(\tau_1,\tau)^*\psi\). In increasing \(\tau\) the adjoint equation is \(i\hbar\partial_\tau w_\delta=(C_\delta+i\hbar\delta D_\delta)w_\delta\), by differentiating in the source time argument before taking the adjoint. Thus \(\|w_\delta\|\le\|\psi\|\), and
\[
 2\delta\int_0^{\tau_1}\langle w_\delta,D_\delta w_\delta\rangle
                                                          \le\|\psi\|^2 .
\]
For the fixed scaling parameters this controls
\(\delta\int\|{\cal W}w_\delta\|^2\le C_{h,R}\|\psi\|^2\), where \({\cal W}\) is a positive elliptic order-two oscillator weight. By Cauchy--Schwarz,
\(\delta\int\langle w_\delta,({\cal W}+1)w_\delta\rangle
       =O_{h,R}(\sqrt\delta)\|\psi\|^2\).

The damping term in the derivative of the \(b^w\) form has plus sign. Its leading symbol is \(2d_\delta b\ge0\) at high phase, where \(d_\delta\) is the full real damping symbol. The Weyl anticommutator remainder has order zero. At fixed parameters the anti-Wick comparison for the leading product symbol loses only an order-two form, by the centered Gaussian Taylor bound with second derivatives of order two. Thus
\[
 D_\delta b^w+b^wD_\delta\ge -C_{h,R}({\cal W}+1).
\]
The real shift correction satisfies \(C_\delta-H^w=O_{h,R}(\delta^2)\) in polynomial coefficients, and its commutator with \(b^w\) divided by \(\hbar\) contributes \(O_{h,R}(\delta^2)({\cal W}+1)\) in form magnitude. The latter bounds are at fixed \(h,R\); their integrated lower losses tend to zero by the indicated weighted norm estimate for \(w_\delta\).

The form energy derivative is therefore bounded below by
\(-C_K\epsilon\|\psi\|^2\) plus those vanishing integrated losses. Its precise identity is
\[
 \frac d{d\tau}\langle w_\delta,b^w w_\delta\rangle
 =\langle w_\delta,(\partial_\tau b^w+(i/\hbar)[C_\delta,b^w])
                                                     w_\delta\rangle
 +\delta\langle w_\delta,(D_\delta b^w+b^wD_\delta)w_\delta\rangle .
\]
It is valid in the oscillator triple, because the shifted dual solution lies in \(L^2(D({\cal W}))\) and its time derivative in the dual scale, while the uniformly order-zero observable and its derivative act boundedly on both scales at fixed parameters. The chain rule follows by the Hilbert triple differentiation identity or approximation by finite oscillator projections in these two scale norms. Integrate to \(\tau_1\) with \(b^w(\tau_1)=0\) from (10), then apply (12):
\[
             \limsup_{\delta\downarrow0}\|\beta^w(0)w_\delta(0)\|
                                      \le C_K\sqrt\epsilon\|\psi\| .
\]
Taking the actual weak boundary of the shifted adjoint evolution at these fixed parameters is justified by the already established real weak propagator across the strict neighborhood. In the physical chart the reverse shifted evolution has real boundary \(V(c+h,t_1)^*\), with \(t_1=c+h-\hbar\tau_1>c\). The sign is due to reversed time and the adjoint common shift, as in the direct outgoing-cone argument. Use weak lower semicontinuity and selfadjointness of \(\beta^w(0)\) to get
\(\|V(c+h,t_1)^* B_{h,R,K}\|\le C_K\sqrt\epsilon\), where \(B_{h,R,K}={\cal T}_{h,R}^{-1}\beta^w(0){\cal T}_{h,R}\) is the physical Weyl cutoff and \({\cal T}_{h,R}\) is its unitary scaling.

Finally the strict-time propagation formula for the critical bulk compression is
\(Q_c(c+h)=V(c+h,t_1)Q_c(t_1)V(c+h,t_1)^*\) with \(0\le Q_c(t_1)\le1\). Thus
\[
 \boxed{\displaystyle
 \sup_{R\ge L_*h^{-3/4}}
     \|Q_c(c+h)^{1/2}B_{h,R,K}\|\le C_K h^{1/4}.}                    \tag{13}
\]
The symbol of this cutoff is equal to one on the chosen compact angular subset of (4) at all sufficiently large longitudinal radii \(X\). Its transverse condition is only angular, so it includes arbitrarily large physical transverse action at growing radius. This extends the quantum exclusion over the entire compact exhaustion of the leading escaping region, including its initially inward trajectories which turn outward. The conclusion is a uniform quantum estimate for the actual time-dependent polynomial. It uses the explicit leading flow to construct strictly signed actual observables. The constants and radial threshold depend on the chosen compact angular portion, and the theorem does not include the separatrix itself or other angular regions below it. The reflected position chart follows by fixed canonical reflection.

## Replay

The replay checks the leading affine separatrix, exact transformed differential system and integrand identity (6) with rational arithmetic. It then constructs the actual scaled angular vector field directly from all pinned polynomial coefficients, including the cubic and lower rows, in the fixed shear. The transverse coordinates are rescaled in each actual coefficient sample so that their quadratic readout gives the chosen \(j\). The explicit time derivative of the actual mixed matrix is included in \(D_\tau j\). Escape-time integrals and their first derivatives are evaluated in high precision for the chosen angles.

Run the script with the pinned coefficient sources, using the corresponding sibling experiment directories or explicit source paths for isolated replay.

```sh
python ch39-radiation-critical-angular-basin.py \
  --annular ../radiation-critical-high-radius-escape/ch39-radiation-critical-high-radius-escape.py \
  --two ../radiation-two-standing-drift/ch39-radiation-two-standing-drift.py \
  --critical ../radiation-coupled-critical-packets/ch39-radiation-coupled-critical-packets.py
```

The annular coefficient producer is pinned at SHA-256 `7cf7e266bfaf4e2f979c6ef0e33738a236261592a3f0ddac1d33d91487fbc4b7`. All exact rational identities passed. In the actual coefficient replay, with \(\epsilon=0.001,0.00025\), \(\omega=10^{-2},10^{-6}\), \(r_a=0.1,r_b=0.2,J_a=1,J_b=4\), and local time \(0\) to \(0.004\), the active escape-time derivatives \(D_\tau(\ell T)\) lay in \((-1.13877,-1.00088)\). The greatest active derivative of \(u^2+v^2\) divided by \(c_0X^2\) was less than \(-24.64758\). The least active derivative of \(r\) divided by \(c_0X^2\) exceeded \(2.67469\). Two initially inward leading states turned outward in the explicit solution, and there were 64 actual active inward radial samples with \(D_\tau\ell>0\). All sampled moving-observable derivatives were nonnegative, with zero terminal cutoffs. These finite diagnostics illustrate the strict sign margins proved analytically.
