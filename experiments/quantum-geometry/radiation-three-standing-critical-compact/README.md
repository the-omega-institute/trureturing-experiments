# Compact critical entrance exclusion for three standing radiation modes

The critical-scale normal form for the actual \(1,2,3\) standing radiation Hamiltonian reduces bounded transverse actions to two oscillator indices. The sum of their normalized actions determines the leading longitudinal flow. Away from zero longitudinal position, every compact critical-scale test eliminates the possible complementary entrance vector. The proof covers longitudinal rays that reach the critical reading at finite position, rays escaping to infinity at a strict reading, and the stable surface of the critical saddle.

[Critical two-transverse normal form](https://github.com/the-omega-institute/trureturing-experiments/blob/029f57212fd314b8e523053d345752daae253667/experiments/quantum-geometry/radiation-three-standing-critical-normal-form/README.md) · [Strict driven record maps](https://github.com/the-omega-institute/trureturing-experiments/blob/c17ba8bc169539076acf11f654d8313f43db620c/experiments/quantum-geometry/radiation-three-standing-driven-records/README.md)

Use the fixed critical symplectic frame, the fixed transverse displacement, and the positive analytic drift from the three-mode results. The two-mode angular and logarithmic estimates are used below with their quantitative hypotheses. [Actual three-standing critical geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/dab1edcd24c9244edcf59c6c8d5d2a1feecf3411/experiments/quantum-geometry/radiation-three-standing-critical-geometry/README.md) · [Actual analytic drift](https://github.com/the-omega-institute/trureturing-experiments/blob/13cbbc50762629f0e28fa39dcd942c5c588d0fee/experiments/quantum-geometry/radiation-three-standing-positive-drift/README.md) · [Two-mode angular basin](https://github.com/the-omega-institute/trureturing-experiments/blob/eb25e9547b5217aa9cff6bf40c30d74564923dd5/experiments/quantum-geometry/radiation-critical-angular-basin/README.md) · [Two-mode logarithmic uncertainty](https://github.com/the-omega-institute/trureturing-experiments/blob/c4c5fa2912c3833f15b8eee0dfe4c4c9948214bb/experiments/quantum-geometry/radiation-critical-scaled-uncertainty/README.md). The dynamical input is the weak real boundary of the contractive complex shifts at the critical source and the strict driven record evolution. Write \(V(b,a)\) for the forward bulk map and \(Q_c(b)\) for the bulk compression of the orthogonal complement of the critical forward record isometry. The proof uses its strict-time identity and bound
\[
  Q_c(b)=V(b,a)Q_c(a)V(b,a)^*,\qquad
 0\le Q_c(b)\le 1-V(b,c)V(b,c)^*,\qquad c<a<b.                 \tag{1}
\]
Indeed the strict unitary record evolution transports the complement, and the outgoing record before \(a\) remains a separate component. Orthogonality to the bulk-source column at \(c\) gives the second inequality. A transported complementary vector has homogeneous bulk component \(u(b)=V(b,a)u(a)\), with uniformly bounded norm and
\[
 |u(b)\rangle\langle u(b)|\le \|k\|^2 Q_c(b)
\]
if its complementary record norm is \(\|k\|\).

Let \(h=b-c>0\), \(\epsilon=\sqrt h\), \(x=h^{-3/4}X\), \(\eta=h^{-1/4}P\), and \(Q=\sqrt\epsilon\,U\), with \(U\) the fixed physical transverse phase-space letters after displacement. The unitary longitudinal dilation and physical chart map is denoted by \(\mathcal D_h\). The notation \(Q\) denotes the scaled transverse symbols with Weyl parameter \(\epsilon\), without changing the transverse Hilbert representation. Let \(\Pi_{J,\epsilon}\) project onto the fixed transverse Hermite modes with normalized action
\[
 j_n=j_{1,n}+j_{2,n},\qquad
 j_{i,n}=\epsilon\omega_i(2n_i+1),\qquad j_n\le J .
\]
Here \(\omega_i\) are the two positive frequencies of the definite quotient quadratic. For every real \(\chi\in C^\infty_c(\{(X,P):X\ne0\})\), the result is
\[
 \|(\chi^w\otimes\Pi_{J,\epsilon})\mathcal D_h u(c+h)\|^2
    \le C_{\chi,J}\|k\|^2(1+|\log h|)h^{1/8}.                  \tag{2}
\]
The estimate includes transverse occupation of order \(h^{-1/2}\). The final section also gives exclusion for every fixed isotropic oscillator cutoff of order \(1/h\). Global control of the complementary vector additionally requires anisotropic estimates on the regions outside these windows.

## Leading ray classification and finite tubes

In increasing reverse time \(r=(c+h-t)/h\) the longitudinal comparison symbol from the three-mode normal form is
\[
 p_{j,r}(X,P)=aX^2P^2-\kappa(1-r)X^4+jX^2,\qquad a,\kappa>0.   \tag{3}
\]
Its energy changes by \(+\kappa X^4\). A bounded \(X\) trajectory beginning off \(X=0\) has bounded \(XP\), and its equation \((\log |X|)'=2a XP\) gives a positive lower bound for \(|X|\) on a finite interval. It therefore extends in that interval. If the trajectory escapes at \(r_*<1\), its energy lower bound gives \(a(P/X)^2\ge \kappa(1-r)-O(X^{-2})\) at large radius. Once it reaches sufficiently large radius on the outward side, it stays outward, since the slope cannot vanish there. With \(Y=P/X\) and \(\ell=X^{-2}\), the exact equations are
\[
 \ell_r=-4aY,\qquad r_\ell=-1/(4aY),\qquad
 \ell(Y^2)_\ell=2Y^2-2\kappa(1-r)/a+j\ell/a.                   \tag{4}
\]
Integration of the last equation using \(r_\ell=O(1)\) gives \(Y=\sqrt{\kappa(1-r)/a}+O(\ell)\). The estimates apply on either longitudinal end using the fixed canonical reflection of \(x,\eta\).

For an orbit defined for \(r<1\), let \(\tau=1-r\), \(\sigma=-\log\tau\), \(q=\log|X|-3\sigma/4-q_*\), \(v=2a\tau XP-3/4\), and \(e^{4q_*}=3/(32a\kappa)\). Then
\[
 q'=v,\qquad v'=-v+\tfrac34(e^{4q}-1)
                    -4ae^{2q_*}J(\sigma)e^{2q},\qquad
 J'=-J/2,\quad J=j e^{-\sigma/2}.                             \tag{5}
\]
The strict lower sector \(q<0,\ v\le0\) is forward invariant. Its trajectories have \(q\to-\infty\) and \(v\to-3/4\), since a finite negative limit for \(q\) would give an eventual strictly negative force. Subsequently \(q\le C-\sigma/2\), so the driving term in the equation for \(v+3/4\) is \(O(e^{-3\sigma/2})\). Thus \(e^\sigma(v+3/4)\) and \(q+3\sigma/4\) converge. This is regular continuation to the critical reading in \((X,P)\). In the upper sector \(q\ge q_+\) with \(q_+\) sufficiently large and \(v\ge0\), the force is bounded below by \(C e^{4q}\). The barrier \(v e^{-2q}=d_0>0\), for small \(d_0\), has strictly positive derivative on its lower side. Indeed
\[
 (v e^{-2q})'=e^{-2q}(\text{force}-v-2v^2),
\]
whose lower bound there is a positive multiple of \(e^{2q}\). The barrier is reached in finite logarithmic time, and then \(q'\ge d_0 e^{2q}\) gives earlier escape. The remaining complete solutions have bounded \(q,v\). Their energy \(v^2/2-\int_0^q 3(e^{4z}-1)/4\,dz\) has derivative at most \(-v^2/2+C e^{-\sigma}\). Bounded \(v'\) gives \(v\to0\). The force then gives \(q\to0\), by continuity on fixed future intervals. These are the stable surface of \((q,v,J)=(0,0,0)\), with eigenvalues \((-1\pm\sqrt{13})/2,-1/2\).

Regular and earlier escape are open in the combined variables \((X,P,j)\). A compact part of the stable surface approaches its saddle uniformly. Otherwise shift a sequence of stable trajectories to increasingly late times at which they remain separated from the saddle. The outward sectors bound \(q\) uniformly on that compact set throughout the evolution. The damped equation bounds \(v\), and the action decays uniformly. A subsequence converges locally in time to an entire bounded trajectory with \(J=0\). Its energy derivative is \(-v^2\), which gives convergence to the saddle at both ends by the same bounded derivative and force argument. The equal limiting energies imply \(v=0\) everywhere, a contradiction.

On any fixed compact tube separated from \(X=0\), the actual three-mode normal form gives the divided residual
\[
 \frac1h\big(P_h^wJ_h-J_h E_h^w-ih\,\partial_rJ_h\big)\Lambda
                         =O(h^{1/4}).                       \tag{6}
\]
The guard \(\Lambda\) includes slightly enlarged longitudinal and action windows. The real diagonal \(E_h\) equals (3) plus \(O(\epsilon)\) in every fixed symbol derivative, uniformly in the bounded normalized actions. The normal-form proof is pinned to SHA-256 `fe7b68be22293be6f0285bbd1de81ab94e78c2630bba2b52d67f1da2380e6762`. The finite index windows in (6) are enlarged by fixed positive action margins. This ensures that leakage of the finite exponential conjugations into their edges is smaller than any fixed power of \(\epsilon\), in each needed oscillator graph norm.

For a test of the form \((\chi^w\otimes\Pi_{J,\epsilon})f\) supported in such a tube, evolve its conjugate by a compactly extended scalar \(E_h^w\), separately in each channel, and reconstruct with \(J_h\). Transporting nested smooth scalar cutoffs along the classical flow gives arbitrarily small weighted errors outside the enlarged tube. At each Weyl order the scalar cutoff equation is a linear transport along a compact, finite-time flow with uniformly bounded derivatives. A finite number of terms controls every required polynomial graph factor. The estimates are uniform over the index window by the derivative bounds of \(E_h\). The reconstructed trajectory is Schwartz at fixed \(h\), since it has finitely many transverse indices and a compact longitudinal smoothing input. Equation (6) and the graph errors give a total divided residual \(O(h^{1/4})\|f\|\). Remove the upper physical shift for the reverse evolution using contractive variation of constants. For each fixed \(h\) the shifted residual converges in Hilbert norm uniformly in time on the Schwartz trajectory, so weak lower semicontinuity gives the same \(O(h^{1/4})\|f\|\) approximation to the exact real reverse map.

If the tube is regular through \(c\), the approximate trajectory there has norm equal to its terminal norm up to \(O(h^{1/4})\|f\|\). Hence (1) gives the uniform regular-region bound
\[
 \left\|Q_c(c+h)^{1/2}\mathcal D_h^{-1}
                   (\chi^w\otimes\Pi_{I,\epsilon})\right\|
                         \le C h^{1/8}.                      \tag{7}
\]
Here \(I\) can be any compact action window with a fixed enlarged tube margin. The square root comes from the estimate on the squared norm defect of \(V(c+h,c)^*\). Restriction in \(j\) by a smooth action multiplier in place of \(\Pi_I\) gives the same estimate.

## Uniform outward exclusion with the full transverse angular energy

Earlier escape is handled by a moving cutoff at large position in the reverse evolution. Launch at a strict reading \(c+d\) and set
\[
 e=\sqrt d,\quad R\ge L_* d^{-3/4},\quad
 m=(e^2 R^2)^{-1},\quad \hbar=e m,\quad s=(c+d-t)/\hbar,\quad
 \omega=m/e .
\]
Write \(x=R X,\ \eta=e R P,\ U=Q/\sqrt m=e R Q\). The reverse scaled real generator in \(i\hbar\partial_s\) has longitudinal and transverse Weyl parameters \(\hbar,m\). Its polynomial divided by \(X^4\) is denoted by \(F(s,Y,Z,\ell)\), with \(Y=P/X,\ Z=Q/X,\ \ell=X^{-2}\). On every fixed angular box and \(X\ge X_0\ge1\),
\[
 F=aY^2-\kappa(1-\omega s)+B_0(Z)+O(e+X^{-1}).                \tag{8}
\]
The estimate holds with fixed angular derivatives and any fixed powers of \(\ell\partial_\ell\). The explicit \(s\) derivatives are bounded there. \(B_0\) is positive definite on the four transverse letters. To verify (8), the factor of a physical monomial \(x^i\eta^j U^k\) in the scaled polynomial is \(R^{i+j+k-4}e^{j+k-2}\). Smooth coefficient deviations from the critical reading are \(O(d)\) uniformly on \(\omega s\le1/2\). At degree four the \(x^4\) coefficient has its order-\(d\) opening, \(x^3\eta,x^3U\) vanish to order \(d\), and the normal \(x^2\) row has no critical longitudinal-transverse cross term. The single-\(x\) and purely normal quartic rows have factors \(e,e^2\). At degree three the pure \(x^3\) coefficient is \(O(d)\) after the fixed displacement, while \(x^2\) times a normal letter has factor \(1/(eR)=\sqrt m\), and one fewer \(x\) gains a further factor \(e\). Each degree-three term carries an inverse power of \(X\) after dividing by \(X^4\). The quadratic and lower rows have at least two inverse powers, with bounded coefficients under this scaling. Differentiated estimates follow from the same finite polynomials. This includes the actual transverse cubic and the affine and Weyl lower terms.

Use the full rescaled transverse contribution
\[
 \mathsf j=\kappa^{-1}\big(F(s,Y,Z,\ell)-F(s,Y,0,\ell)\big),\qquad
 y=Y/\sqrt{\kappa/a},\qquad c_0=\sqrt{a\kappa}.
\]
Then \(\nabla_Z\mathsf j=\kappa^{-1}\nabla_ZF\) exactly. The scalar transport derivative \(D_s\) includes the transverse Poisson factor \(1/e\). Hamilton's equations in the angular variables are
\[
 \dot Y/X^2=-4F+Z\cdot F_Z+2\ell F_\ell,\qquad
 \dot Z/X^2=e^{-1}\mathbb J F_Z-F_Y Z,\qquad
 \dot\ell=-2F_Y .
\]
Thus the full fast term in \(D_s\mathsf j\) vanishes. In particular the cubic terms contribute no uncontrolled \(1/e\) factor. Use (8), \(Z\cdot\mathsf j_Z=2\mathsf j+O(e+X^{-1})\), and \(\mathsf j_Y=O(e+X^{-1})\). The derivatives with respect to \(s,\ell\) give \(O(X^{-2})\) and \(O(e+X^{-1})\) after division by \(X^2\), respectively. The result is
\[
 \frac{D_s(y,\mathsf j)}{c_0X^2}
    =(4(1-y^2)-2\mathsf j,-4y\mathsf j)+O(e+\omega s+X^{-1}),
 \qquad D_s\ell=-4c_0 y+O(e+\omega s+X^{-1}).                 \tag{9}
\]
All errors used here also have fixed differentiated bounds on the same support.

The leading outward attraction basin is \(j\ge0,\ \Delta=y+1-j/2>0\). On this basin put \(r_0=1/\Delta,\ u_0=r_0-1/2-j/(2\Delta),\ v_0=j/\Delta\). For its angular vector field \(G=(4(1-y^2)-2j,-4yj)\),
\[
  G u_0=-8u_0,\qquad G v_0=-4v_0,\qquad G r_0=-8r_0+4+2v_0.
\]
The remaining escape time in the leading flow is \(\ell T\), where
\[
 T=\frac{r_0}{4c_0}\int_0^1
  \frac{dq}{(1-q^2)/2+(v_0/2)q(1-q)+r_0 q^2}.
\]
On compact subsets of the basin the integrand denominator is bounded below, also in a small neighborhood across \(j=0\). If \(p(q)\) denotes that denominator, \(G p=-4q p'\) and
\((G-4y)(r_0/p)=-4r_0(q/p)'\). Hence \(c_0(GT-4yT)=-1\).

Choose the angular cutoff on a fixed compact part of this basin as a nonincreasing function of \(u_0^2+v_0^2\) times a nondecreasing function of \(r_0\). The first transition has \(G(u_0^2+v_0^2)=-16u_0^2-8v_0^2<0\). The second lies at \(0<r_a\le r_0\le r_b<1/4\) where \(G r_0>2\) for \(j\ge0\). Enlarge \(r_a^{-1}\) and the upper \(u_0^2+v_0^2\) cutoff as needed for a chosen compact subset. At fixed compact cutoff the same strict signs hold for \(j\) in a sufficiently small negative neighborhood. Extend the angular cutoff smoothly with an additional low-\(j\) guard that is one on that neighborhood close to zero. In the actual polynomial \(\mathsf j=B_0(Z)/\kappa+O(e+X^{-1})\) on fixed angular boxes. Choose a fixed larger \(Z\)-box beyond the upper \(\mathsf j\) range given by the inverse angular cutoffs, using the lower eigenvalue of \(B_0/\kappa\). On a guard transition within that larger box the angular cutoff vanishes, for all sufficiently large \(X\) and small \(e\). For \(Y\), the inverse angular cutoff formulas already give a fixed bound. A larger \(Y\)-guard can also be used with its transitions disjoint. These guards ensure the construction uses only the uniform angular estimates. They prevent extra supported components of the full degree-four polynomial at unbounded transverse angle.

On the retained support, (9) gives \(D_s(\ell T)=-1+O(e+\omega s+X^{-1})\). Let \(\beta\) be the angular cutoff times a nonincreasing cutoff in \(\ell T+\nu s\), for \(0<\nu<1/2\), equal to one near zero and zero above \(\ell_{\max}\). Decrease \(\ell_{\max}\) so position is large on its support, and \(s_1=\ell_{\max}/\nu\) satisfies \(\omega s_1<1/2\) and the error bounds for all \(0\le s\le s_1\). All transitions then have \(D_s\beta\ge0\). The symbol \(\beta(s_1)\) is identically zero. At \(s=0\) it equals one on the selected compact angles and sufficiently large \(X\).

For \(b=\beta^2\), \(D_s b\ge0\) and its derivatives of order \(k\) are \(O(X^{2-k})\) on the angularly bounded support. Taylor comparison of Weyl and coherent-state positive quantization gives operator lower error \(O(\hbar+m)\), using the bounded derivatives of order at least two. In the exact polynomial commutator the three-derivative terms have coefficients at most \(m^3/\hbar=m^2/e\), and their symbols are bounded with every fixed derivative. The same coherent-state comparison for \(\beta,\beta^2\) bounds \(\|\beta^w f\|^2\) above by \(\langle f,b^w f\rangle+O(e)\|f\|^2\). Consequently
\[
 \partial_s b^w+(i/\hbar)[H^w,b^w]\ge -Ce,\qquad
 \|\beta^w f\|^2\le\langle f,b^w f\rangle+Ce\|f\|^2 .         \tag{10}
\]

At fixed scaling parameters shift the reverse generator to \(C_\delta-i\hbar\delta D_\delta\). The positive physical analytic drift gives \(D_\delta\ge c_{d,R}{\cal W}^2-C_{d,R}\), with \({\cal W}\) a fixed elliptic order-two oscillator weight. A scalar normalization gives the contractive solution used in the weak shift construction. The source-adjoint path \(w_\delta(s)=U_\delta(s_1,s)^*f\) has \(\|w_\delta\|\le\|f\|\), equation \(i\hbar\partial_s w_\delta=(C_\delta+i\hbar\delta D_\delta)w_\delta\), and \(\delta\int\|{\cal W}w_\delta\|^2\le C_{d,R}\|f\|^2\) from its energy identity. The anticommutator \(\{D_\delta,b^w\}_+\) has leading symbol \(2d_\delta b\) nonnegative at high phase and a bounded Weyl remainder. Coherent-state comparison of this order-four product loses order two. The commutator of \(C_\delta-H^w\) with \(b^w\) contributes \(O_{d,R}(\delta^2)({\cal W}+1)\) as a form. After integration the negative damping and real-shift errors tend to zero, since \(\delta\int\langle{\cal W}+1\rangle_{w_\delta}=O_{d,R}(\sqrt\delta)\|f\|^2\). The derivative of \(\langle w_\delta,b^w w_\delta\rangle\) uses the plus sign for this damping anticommutator. It follows from the oscillator Hilbert triple chain rule, as the order-zero observable and its time derivative preserve that triple. Integrating to the zero terminal cutoff in (10) and removing the shift by weak convergence gives
\[
 \|V(c+d,c+d-\hbar s_1)^*\,B_{d,R}\|\le C\sqrt e .
\]
Here \(B_{d,R}\) is \(\beta^w(0)\) returned to the physical chart, and \(c+d-\hbar s_1>c\) by the time bound. Using (1) proves
\[
 \sup_{R\ge L_* d^{-3/4}}
     \|Q_c(c+d)^{1/2}B_{d,R}\|\le C d^{1/4}.                 \tag{11}
\]
Equation (11) allows unbounded transverse occupations inside its angular support.

Return to a compact earlier-escape tube at initial reading \(c+h\). Follow (3) to some finite large \(X\) before escape, at a strict reading \(c+d=c+h(1-r)\). At this finite launch, take \(R=L_*d^{-3/4}\) in (11). The angle \(y\) tends to one as the launch radius in the critical chart is increased, by (4). The transverse angle in (11) is \(U/(\sqrt d\,x)\), bounded by \(C/|X|\) for finite normalized actions and \(d/h\) bounded below. To use the latter bound as an operator localization, a smooth cutoff in \(Q\) of sufficiently large fixed radius acts as identity on the bounded oscillator action window to arbitrary order. This follows from the elliptic identity for the fixed quadratic \(B_0(Q)^w\) with Weyl parameter \(\epsilon\). On the region outside a larger ball, \(B_0(Q)-j_n\) is elliptic uniformly for \(j_n\le J\). For each eigenfunction successive division by \(B_0(Q)-j_n\) of the cutoff Weyl symbol gives \(O(\epsilon^N)\) in every fixed graph norm. There are \(O(\epsilon^{-2})\) eigenfunctions in the window, whose square root cost is absorbed by raising \(N\). The safe action margins preserve this estimate through the compact conjugations. All plateau margins are strict at a sufficiently large but finite launch. Nearby initial data and actions therefore have a common launch time and guard, and a finite cover treats a compact set of such data. By (6) the exact reverse map of the input test is localized to that plateau with norm error \(O(h^{1/4})\|f\|\). Equations (1) and (11) give the earlier-escape counterpart of (7), with bound \(C h^{1/4}\).

## Logarithmic uncertainty on the stable surface

Use the logarithmic half-density in (5) and the diagonal three-mode normal form there. Denote its momentum by \(\pi=hD_q\) and write \(\epsilon=e^{-\sigma/2}\), \(h=e^{-\sigma}\) for the evolving critical scale. The exact principal scalar row is
\[
 E_{0,n}=a\pi^2-3\pi/4-\kappa e^{4(q+q_*)}
                              +(j_{1,n}+j_{2,n})e^{2(q+q_*)}.
\]
Its Heisenberg derivative includes the explicit \(-\pi\partial_\pi\), giving (5) and \(v=2a\pi-3/4\). Including the first retained correction, the diagonal row is \(E_{0,n}+\epsilon e_{1,n}+O(\epsilon^{3/2})\), with uniform differentiated bounds on compact saddle tubes. The dependence of \(e_{1,n}\) on the two actions is smooth and separately bounded on the enlarged action window. The leading dynamics depend only on their sum.

The logarithmic uncertainty argument of the two-mode normalized-action estimate uses two scalar graph momenta on a small saddle tube. Its graph construction applies here because (5) with \(J=j_{1,n}+j_{2,n}\) is precisely its scalar forcing equation. More explicitly extend the force to an increasing comparison force on \(\mathbb R\) with derivative close to \(3\), keeping the action term in a fixed bounded extension and using sufficiently small enlarged \(J\). The separated graph slopes for the stable and unstable curves \(s_-(\sigma,q),s_+(\sigma,q)\) lie in fixed small neighborhoods of the two slopes \((-1\mp\sqrt{13})/2\). The past and future bounded-solution integrals of the associated hyperbolic system are contractions after the force extension, with forcing of size \(O(J)\) in their intercepts. Their derivatives and fixed time derivatives are bounded uniformly. For the unstable comparison integral one can extend the earlier action clock boundedly before the reference time, retaining its local values. The stable graph agrees with the actual local stable surface for all the small actions in use. To see this choose a smaller matching interval \([-q_0,q_0]\) where the forces agree. The intercept is \(O(J)\) and the stable slope is bounded above by a negative constant. The graph points inward at both endpoints when \(J\) is sufficiently small. Its future therefore stays in the matching interval, with \(J\) decreasing. Any actual stable trajectory leaving there through the negative endpoint would enter the regular lower outward sector in (5). At the positive endpoint the force is strictly positive on all \(q\ge q_0\) for these small \(J\), and outward velocity would force earlier escape. Thus the actual stable future stays in the matching interval and is the unique future-bounded solution in the extended force.

Write \(Z_X=v-s_-\), \(Z_Y=v-s_+\), with \(a_Z=-1-\partial_q s_{\mp}\) for the respective graph. The leading operator satisfies \({\cal D}_0 Z=\{a_Z,Z\}_+/2\) exactly since the momentum is first order and the scalar kinetic term quadratic. For the \(n\)-th diagonal row, put \(R_Z=\{Z,e_{1,n}\}\) and correct \(Z^w\) by \(\epsilon f_Z(\sigma,q)\), solving
\[
 (\partial_\sigma+s_{\mp}\partial_q) f_Z-(a_Z+1/2)f_Z
 =-R_Z\!\left(\sigma,q,\frac{s_{\mp}+3/4}{2a}\right).
\]
The future integral on the stable graph and past integral on the unstable graph converge with uniformly exponential weights, because \(a_X+1/2>0\) and \(a_Y+1/2<0\). The graph flows contract in those respective integration directions, giving bounded fixed differentiated orders of \(f_Z\). This works uniformly for two separate decaying action parameters as the coefficients of \(e_{1,n}\) have the required uniform bounds. The order-\(\epsilon\) defect vanishes on the corresponding graph and factors as a bounded order-zero multiple of \(Z\) after compact extension in momentum. The corrected identity is
\[
 {\cal D}Z_h=\tfrac12\{a_Z+\epsilon r_Z^w,Z_h\}_+
                              +O(\epsilon^{3/2})
\]
in operator norm for the scalar comparison globally extended as in the two-mode estimate. The double commutator of its coefficient with \(Z_h\) is \(O(h^2)\). In the resolvent integral
\[
 {\cal F}_h(Z_h)=\int_{\alpha h}^{R_0^2}
                       \big(s^{-1}-(Z_h^2+s)^{-1}\big)\,ds
\]
the defect then contributes \(C\epsilon^{3/2}\int_{\alpha h}^{R_0^2}s^{-3/2}ds=O(h^{1/4})\). The explicit derivative of the lower endpoint gives \(Z_h^2/(Z_h^2+\alpha h)\). Uniform separation of the graph slopes gives the uncertainty lower bound
\[
 \frac{Z_{X,h}^2}{Z_{X,h}^2+\alpha h}
     +\frac{Z_{Y,h}^2}{Z_{Y,h}^2+\alpha h}\ge 9/10
\]
for small fixed \(\alpha\). Indeed these scalar operators are real gauge momenta. The projections onto \([-A\sqrt{\alpha h},A\sqrt{\alpha h}]\) in their gauge coordinates have overlap norm \(O(A\sqrt{\alpha})\) by the one-dimensional nondegenerate second-derivative phase bound. The complementary ratios are at least \(A^2/(1+A^2)\) off these spectral intervals. Take \(A\) large, then \(\alpha\) small. The \(O(\epsilon)\) graph corrections preserve the same phase curvature margin. A compact longitudinal cutoff bounds the \(Z_h\) graph moment, so the corresponding ratios with denominator \(R_0^2+Z_h^2\) are as small as needed for large fixed \(R_0\). The slope constants of (5) give lower Heisenberg derivative \(7/2\) on saddle-localized vectors for the positive logarithm row
\[
 L_h={\cal F}_h(Z_{X,h})-{\cal F}_h(Z_{Y,h})
                          +\log(R_0^2/(\alpha h)),
 \qquad 0\le L_h\le 2\sigma+C.
\]

Localize \(L_h\) on both sides by a scalar saddle cutoff \(\Lambda\) as in the two-mode argument. Its position transitions are on each side of \(q=0\), where the stable graph points inward, and its momentum transitions are separated from the stable surface. The leading cutoff derivative has nonnegative sign after multiplication by \(\Lambda\) near the stable graph. The remaining part is supported in a compact region disjoint from the stable surface, uniformly in the small enlarged action window. A finite cover there by regular and earlier-escape tubes, (7) and (11), bounds its action on the dressed entrance vector by \(C h^{1/8}\|k\|\). The finite products of transverse oscillatory conjugations preserve the fixed action margins. Their longitudinal Weyl estimates preserve fixed support margins in the physical guards, so the same bounds apply after dressing. The positive-sign part can be conjugated by \(L_h^{1/2}\) with error \(O((1+\sigma)h^{1/4})\). This follows from the \(O(h)\) commutator between a graph momentum and each compact smooth cutoff, the resolvent integral bound \(O(h\int_{\alpha h}^{R_0^2}s^{-3/2}ds)\) for \(L_h\), and the positive square-root integral bound \(O(h^{1/4})\) for \(L_h^{1/2}\). The real scalar principal sign costs \(O(h)\) by coherent-state comparison. Equation (6) in the logarithmic chart adds \(O((1+\sigma)h^{1/4})\) after division by \(h\). All matrix estimates are in operator norm, uniformly in the number of retained channels.

At a reference time \(\sigma_0\), choose a fixed physical Hermite index set inside the larger safe window, with normalized action at most \(J_0\), where \(J_0\) is the small saddle threshold. From then on both normalized actions decrease. Let \(m(\sigma)\) be its summed dressed saddle mass in the two longitudinal ends, for \(\|k\|=1\), and \({\cal M}\) the corresponding logarithm expectation. The physical observable is smoothing on compact strict time intervals. The two longitudinal guards give smooth compact supports, its Fourier resolvent symbol smooths between the guards at every fixed \(h\), and it has finite transverse range. The same bounds apply to its time derivative. Multiplying its kernel on either side by the physical polynomial differential generator gives continuous Hilbert–Schmidt families on such intervals. Finite physical Hermite projections approximate the observable and its derivative in both graph actions. Taking the limit in the weak finite-coordinate equation therefore justifies the expectation derivative along the actual entrance, using no maximal-domain assumption. It gives
\[
 0\le{\cal M}\le (2\sigma+C)m,\qquad
 {\cal M}'\ge\tfrac72 m-C(1+\sigma)e^{-\sigma/8}.
\]
The integrating factor \((2\sigma+C)^{-7/4}\) times \({\cal M}\) tends to zero since \({\cal M}=O(\sigma)\). Integration to infinity gives \({\cal M}\le C(1+\sigma)e^{-\sigma/8}\). Integrating the original differential inequality then yields
\[
 \int_{\sigma_0}^{\infty} m(\sigma)\,d\sigma
                   \le C(1+\sigma_0)e^{-\sigma_0/8}.          \tag{12}
\]
The constants are uniform in the reference index set, whose number of indices grows like \(e^{\sigma_0}\).

For the pointwise statement take \(A_h=\chi^w\otimes\Pi_{J,\epsilon}\) and use the actual test \(g_h=\mathcal D_h^{-1}A_h^*A_h\mathcal D_h u(c+h)\). The regular and earlier-escape bounds discard its fixed neighborhood complement of the compact stable set with error \(O(h^{1/8})\). Choose a fixed logarithmic duration \(D\) so that the remaining stable tube enters the interior of the saddle cutoffs at every elapsed duration \(d'\in[D,D+1]\) and its normalized actions lie well below \(J_0\) at \(D\). This uses uniform stable convergence from (5) and continuous dependence on a fixed compact finite tube. Keep the actual physical levels of the slightly enlarged initial action window as the reference set in (12) at \(\sigma_0=-\log h+D\).

The finite-tube estimate (6) places \(V(c+h,c+he^{-d'})^*g_h\) in the corresponding saddle-localized dressed range up to \(O(h^{1/8})\). In the terminal scaling the leading first homological conjugation agrees with the fixed-\(h\) comparison after the dilation, because it is the same physical off-diagonal term divided by the fixed physical oscillator gap times \(x^2\). The order-\(\sqrt\epsilon\) and smaller conjugations affect fixed plateaus by at most \(O(h^{1/4})\), which is absorbed. This is the chart compatibility of the normal form, with the lower endpoint changes \(X\mapsto e^{-3d'/4}X\), \(P\mapsto e^{-d'/4}P\), \(j_i\mapsto e^{-d'/2}j_i\). The homogeneous overlap is exact:
\[
 \|A_h\mathcal D_hu(c+h)\|^2
    =\langle V(c+h,c+he^{-d'})^* g_h,u(c+he^{-d'})\rangle .
\]
Insert the self-adjoint saddle cutoff and use \(\|g_h\|\le C\|A_h\mathcal D_hu(c+h)\|\). Cauchy–Schwarz and the quadratic inequality absorb half the left side and leave \(C m(-\log h+d')+Ch^{1/8}\). Averaging over \(d'\in[D,D+1]\) and applying (12) proves (2). This argument controls the localized norm at the fixed reading, independently of a time-averaged representative.

## Isotropic low-occupation consequence

For any fixed \(C>0\), let \(W\) be a positive elliptic order-two physical oscillator and \(\Pi_{W\le C/h}\) its spectral projection. In the fixed critical chart use the isotropic scaling \(\Omega=\sqrt h \,(x,\eta,U)\), with common Weyl parameter \(h\) and reverse time \(r\in[0,1]\). The scaled generator is \(h^2\) times the physical reverse generator. On every fixed compact phase-space set, its derivative difference from the nonnegative critical homogeneous quartic \(p_c\) is \(O(\sqrt h)\) at every fixed order. The unique critical ray and its definite projective Hessian imply, globally by homogeneity and compactness of the normalized angles,
\[
 p_c \asymp \Omega_x^2|\Omega_\perp|^2+|\Omega_\perp|^4,
\]
where \(\Omega_\perp\) is the five-dimensional normal coordinate, including the longitudinal momentum. Here the cubic entries have factor \(\sqrt h\), and the fixed affine displacement preserves this critical principal estimate. The autonomous \(p_c\) flow is complete: bounded energy controls \(|\Omega_\perp|\) and \(|\Omega_x\Omega_\perp|\), and \(|\partial_{\Omega_\eta}p_c|\le C_E(1+|\Omega_x|)\). The latter bound uses the absence of every term linear in the normal variables in the critical quartic. Hence every fixed compact tube of \(p_c\) on \([0,1]\) stays in a bounded phase-space set. The full actual scaled polynomial has the same finite-tube property for small \(h\), by uniform smooth ODE dependence on a larger compact tube.

Use a smooth compact symbol equal to one on the scaled oscillator energy region with a fixed positive margin. Its Weyl operator acts as identity on \(\Pi_{W\le C/h}\) to arbitrary powers of \(h\), in graph norms. This is the same elliptic division argument as above, now using the full isotropically scaled positive oscillator quadratic and at most \(O(h^{-3})\) eigenfunctions. The proof also applies to an affine oscillator after the fixed displacement, since its scaled energy regions stay in that same compact set. Extend the exact actual symbol on a larger finite tube by a compact smooth cutoff and evolve its localized terminal test backwards. Weyl transport of nested cutoffs gives arbitrary-power small graph leakage, hence an arbitrarily small divided residual for the full physical generator, which remains polynomial on the complement. The cutoff evolution has constant norm. Contractive shift Duhamel at fixed \(h\) and weak lower semicontinuity then give the regular argument from (7). In particular
\[
 \lim_{h\downarrow0}
       \|Q_c(c+h)^{1/2}\Pi_{W\le C/h}\|=0
 \quad\text{for each fixed }C.
\]
Thus a remaining critical entrance contribution must appear above every fixed isotropic \(C/h\) window. The compact anisotropic estimate (2) further excludes all bounded scaled normal actions with longitudinal radius in a compact set separated from zero. The bounds needed for a full critical closure concern the joint tails and degenerating longitudinal scales outside these tests.

## Replay

The companion replay reconstructs the actual three-mode cubic and quartic from the pinned Fourier recurrence, takes the full Weyl contractions, and makes the fixed affine displacement in the actual critical chart. It verifies the cancellations of the pure and linear normal critical cubic row. Across both longitudinal ends and two transverse directions it checks the exact fast angular bracket zero and compares the finite reverse angular residual with (9). At offsets \(10^{-12},10^{-14},10^{-16}\) its maximum sampled residuals are approximately \(1.7392\cdot10^{-3},1.7392\cdot10^{-4},1.7392\cdot10^{-5}\). The estimates (2), (11), and (12) follow from the operator arguments above.

Run the script with the published sibling source directories or supply the pinned sources explicitly. It uses Python with mpmath.

```sh
python ch39-radiation-three-standing-critical-compact.py \
  --flow ../radiation-three-standing-projective-flow/ch39-radiation-three-standing-projective-flow.py \
  --two ../radiation-two-standing-drift/ch39-radiation-two-standing-drift.py \
  --three ../radiation-three-standing-threshold-obstruction/ch39-radiation-three-standing-threshold-obstruction.py \
  --endpoint ../radiation-three-standing-incoming-endpoint/ch39-radiation-three-standing-incoming-endpoint.py \
  --critical-seeds ../radiation-three-standing-critical-geometry/critical-seeds.json
```
