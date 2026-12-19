# Transverse action tightness for three-standing radiation

In the actual three-standing model with modes \(1,2,3\), the normalized lower-shift dissipation is tight in the two transverse oscillator indices of the moving outgoing channel. The estimate holds for every fixed Hilbert input, locally at strict postcritical targets. It uses a globally defined order-two positive observable obtained from the frozen scattering action of the real moving generator, including its quadratic metaplectic connection and the affine transverse displacement from the cubic.

[Projective flow and local affine scattering](https://github.com/the-omega-institute/trureturing-experiments/blob/75abb35cf88079d51f1781e61679176d7a3ed3c1/experiments/quantum-geometry/radiation-three-standing-projective-flow/README.md) · [Actual moving quantum references](https://github.com/the-omega-institute/trureturing-experiments/blob/0419af6b8aed7758e1c5bef6b5dda9ca8e6b37aa/experiments/quantum-geometry/radiation-three-standing-moving-loss/README.md)

## The real moving generator and the local scattering action

Write \(A(t)\) for the original physical polynomial generator in the increasing analytic positive-drift clock. Fix a compact strict interval sufficiently close to the first mixed threshold. Use the real outgoing pole plus chirp coordinate system of the moving-channel construction, with smooth real metaplectic operator \(M(t)\), and write
\[
 K=-iM^*M',\qquad H=M^*A M+K=P(t,x,\eta,U)^w .
\]
Here \(x,\eta\) are the longitudinal pair and \(U\in\mathbb R^4\) the two transverse pairs. The connection \(K\) is a smooth quadratic plus scalar on the compact strict interval. Every operation below with the frozen polynomial uses this full \(P\). For \(|x|\) large set
\[
 y=\eta/x,\quad z=U/x,\quad \rho=1/x,\quad e=P/x^4,
 \qquad P=x^4{\mathscr P}(t,y,z,\rho).
\]
On either sign of \(x\) the normalized polynomial extends smoothly to \(\rho=0\). The outgoing ray has \((y,z)=(0,0)\) in this chart for every \(t\). Consequently
\[
 {\mathscr P}(t,0,0,0)=0,\quad
 {\mathscr P}_z(t,0,0,0)=0,\quad
 {\mathscr P}_\rho(t,0,0,0)=0,\quad
 {\mathscr P}_y(t,0,0,0)=g(t)>0.
\]
The third equality is the vanishing of the pure cubic on the odd longitudinal plane. The original cubic and the connection still supply the normalized second-degree terms \(\rho L^Tz+\rho^2 d\). The degree-two term purely in \(z\) is \(z^TBz\), with \(B\) negative definite. The term \(y A_1(z)\) can be nonzero, as can a quadratic \(y^2\). Constants and fixed derivatives are uniform on the compact strict interval.

In a sufficiently small neighborhood the energy relation \({\mathscr P}=e\) solves \(y=Y(t,z,e,\rho)\), with \({\mathscr P}_y\ge c>0\). The symplectic transverse matrix is \(J_\perp=\operatorname{diag}(J,J)\), \(J_{12}=1=-J_{21}\). The implicit equation and Taylor bounds give
\[
 Y=O\bigl(|e|+(|z|+|\rho|)^2\bigr).
\]
Let \(U_*=-B^{-1}L/2\), let \(L_0=2J_\perp B/g\), and put \(I_B(U)=-U^TBU\). Then \(L_0\) preserves the positive quadratic \(I_B\), so its exponential group and its inverse are uniformly bounded for all real times on the chosen strict interval. No arithmetic assumption on its two oscillator frequencies is needed.

For a frozen orbit with initial \(x_0,z_0,e_0,\rho_0\), write \(s=\log(|x|/|x_0|)\), so \(x=x_0e^s,\ e=e_0e^{-4s},\ \rho=\rho_0e^{-s}\). Define \(u=U/x_0-\rho_0 U_*\). The exact energy-graph equation for \(U\) is
\[
                 \frac{dU}{ds}=\frac{x J_\perp {\mathscr P}_z}
                                                  {{\mathscr P}_y}.
\]
The Taylor expansion, before multiplying by \(x\), is
\({\mathscr P}_z/{\mathscr P}_y=(2Bz+\rho L)/g
       +O((|z|+|\rho|)^2+|e|)\).
It follows, with \(z=e^{-s}(u+\rho_0 U_*)\), that
\[
             u'=L_0 u+R,\qquad
 |R|\le C\bigl[e^{-s}(|u|+|\rho_0|)^2+e^{-3s}|e_0|\bigr].         \tag{1}
\]
The derivative version follows by writing the Taylor remainder as a sum of smooth coefficients times quadratic monomials in \(z,\rho\) and a smooth coefficient times \(e\). This includes the term \(y A_1(z)\) and the slope-dependent definite quadratic. It requires no evenness of the transverse variables.

In the coordinates \(b=e^{-sL_0}u\), the right side is integrable on a fixed small ball and has a uniformly integrable derivative in \(b\). Choose the initial chart bounds small. The integral form of (1), its bounded group constants and the quadratic bound give
\[
 \sup_{s\ge0}|b(s)|\le C(|z_0|+|\rho_0|+|e_0|).
\]
Indeed on a ball of radius \(C_1(|z_0|+|\rho_0|+|e_0|)\) the integrated remainder is bounded by a constant times the square of its first two scales plus \(C|e_0|\). Taking \(C_1\) large and the chart small makes this a strict bootstrap. The normalized \(y,z,\rho,e\) then remain in the energy chart along the frozen orbit. The limit \(b_\infty(t,z_0,e_0,\rho_0)\) exists and
\[
 b_\infty=z_0-\rho_0U_*+
             O\bigl((|z_0|+|\rho_0|)^2+|e_0|\bigr).               \tag{2}
\]
Differentiating the co-rotating integral equation proves smoothness of the limit down to \(\rho_0=0\), including both signs of \(x_0\). For each finite parameter derivative, exponentials of the smoothly varying \(L_0\) cost at most a polynomial in \(s\), by differentiating their product-integral formula and using boundedness of the undifferentiated groups. The coefficients of each variational equation are integrable against this polynomial times \(e^{-s}\). Induction on derivative order uses the same integrable estimates for the inhomogeneous terms. It gives bounded derivatives and uniform derivative convergence on slightly smaller compact charts. Since the solution with \(z_0=e_0=\rho_0=0\) is identically zero at every \(t\), this also gives
\[
 |\partial_t b_\infty(t,z,e,\rho)|\le C (|z|+|e|+|\rho|)
\]
at fixed \(z,e,\rho\). These estimates are local in the strict parameter interval.

Define
\[
 {\cal I}=x^2 I_B\!\bigl(b_\infty(t,z,e,\rho)\bigr).
\]
For the frozen flow this is exactly the limit of \(I_B(U-U_*)\). Starting at a later point on the same orbit changes its co-rotating vector by the corresponding bounded \(L_0\) rotation, leaving that quadratic value unchanged. Hence \(\{{\cal I},P\}=0\) wherever the local construction is defined. Equation (2) implies the two-sided comparison
\[
             1+{\cal I}+x^2 e^2\asymp 1+|U|^2+x^2e^2 .           \tag{3}
\]
For the lower estimate use \(|z|\le |b_\infty|+C|\rho|+
C((|z|+|\rho|)^2+|e|)\), and shrink the angular bounds to absorb the \(z^2\) term. The upper estimate follows directly from (2). The constant in (3) allows for the actual nonzero affine transverse displacement.

The partial time derivative in these formulas is at fixed moving coordinates \((x,\eta,U)\). In particular \(y,z,\rho\) are fixed, and
\[
 |\partial_t e|\le C\bigl(|e|+(|z|+|\rho|)^2\bigr).                 \tag{4}
\]
Indeed the vanished pure quartic, pure cubic and transverse linear quartic coefficients vanish at every time, including in the time derivative. Taylor expansion of \(\partial_t{\mathscr P}\) therefore gives \(O(|y|+(|z|+|\rho|)^2)\) on the compact neighborhood, and the implicit formula for \(Y\) gives (4). The bounded derivatives of \(b_\infty\), (2), and (4) now imply
\(|\partial_t{\cal I}|\le C(1+|U|^2+x^2 e^2)\). Also
\(|\partial_t (x^2e^2)|\le C(1+|U|^2+x^2e^2)\), using bounded \(z,e,\rho\) in the chart. For instance \(x^2|e|\,|z|^2\) is bounded by \(C|U|^2\). With
\[
             J_{\rm loc}=1+{\cal I}+{\cal I}^2/x^2+x^2 e^2
\]
these facts and (3) give \(\partial_t J_{\rm loc}\le C J_{\rm loc}\). The additional term \({\cal I}^2/x^2\) obeys the same time bound, since \({\cal I}/x^2\) is bounded. Along the frozen Hamiltonian,
\[
 \{J_{\rm loc},P\}=-2{\mathscr P}_y{\cal I}^2
                            -6{\mathscr P}_y x^4 e^2\le0.         \tag{5}
\]
Here \(\dot x=x^3{\mathscr P}_y\) and \(\dot e=-4x^2{\mathscr P}_y e\). Smoothness in the compact normalized variables, together with these expansions, gives order-two global Shubin derivative bounds on this high-phase cone, including its time derivative. The polynomial cutoffs used below extend them to the whole phase space. Keeping the metaplectic connection in the frozen symbol ensures that the partial time derivative (4) is taken in the same coordinate system as the scattering action.

## A global positive observable

We construct the angular extension explicitly. In the symmetric-pole coordinates before the chirp let the slope be \(Y\), with poles \(-r_o\) and \(+r_o\), where \(r_o>0\). In the chirped chart just used \(y=Y+r_o\). The frozen principal quartic is \(x^4 F(Y,Z)\) with \(Z=U/x\). On its exact characteristic, \(0\le y\le2r_o\), \(|Z|^2\asymp r_o^2-Y^2\), and
\(b=\{Y,p\}/x^2\le-c|Z|^2\).
On the set \(F_Y\ge0\), \(Y\) is uniformly separated from \(+r_o\) on the compact strict interval, so \(b\le-c_I y\). Choose a fixed integer \(m\) with \(m c_I>2\sup |F_Y|\). Then
\[
                  J_{\rm mid}=x^2 y^m,\qquad
 \{J_{\rm mid},p\}/x^4=2F_Y y^m+m b y^{m-1}<0                    \tag{6}
\]
on the characteristic away from the outgoing pole. When \(F_Y<0\), the first term is already strictly negative for \(y>0\) and the second nonpositive. This includes the incoming pole. In particular the bracket stays strictly negative on a small angular neighborhood of each retained compact portion separated from the outgoing pole. Passing from \(p\) to the full \(P\) preserves that sign at large phase because the error is order three.

Near the outgoing pole patch a small multiple of \(J_{\rm loc}\) to \(J_{\rm mid}\) using a decreasing cutoff in \(y\) with transition between two fixed positive values. The transition can be chosen in the local implicit cone, separated from the outgoing pole, since the estimate \(|Z|^2\asymp r_o^2-Y^2\) holds on the characteristic. A sufficiently small positive multiple of \(J_{\rm loc}\) is at most \(J_{\rm mid}\) on the transition angular neighborhood at large phase. The frozen derivative of the decreasing cutoff is nonnegative there, using the strict negative slope bracket. The patch derivative is therefore nonpositive, including the cutoff term. The local term in (5) is strictly negative on this transition along the characteristic at large phase, by (2)–(3) and the positive separation of \(|Z|\) from zero. Thus the patched symbol \(J_0\) has nonpositive frozen bracket on a neighborhood of the whole characteristic at high phase. It agrees with the local action near the outgoing cone and is strictly positive elliptic of order two outside a smaller local cone. Extend it outside the angular neighborhood with order-two smooth cutoffs and a positive Euclidean quadratic. This ensures positivity and global symbol estimates there, without requiring the bracket sign yet.

Use the smooth homogeneous maximum \(\mathcal M(u,v)\) of positive \(u,v\) defined by averaging \(\max(u,\lambda v)\) against a smooth nonnegative density of mean one supported in \(1/2<\lambda<2\). It is increasing in \(u\), bounded below by \(u\), equals \(u\) for \(v\le u/2\) and equals \(v\) for \(v\ge2u\). Away from the exact degenerating outgoing region, form
\(\mathcal M(J_0,C_*|P|^{1/2})\). On its nontrivial transition the energy is bounded away from zero in normalized variables, because \(J_0\) is elliptic there. Where the expression meets \(P=0\) it equals \(J_0\). Thus it is smooth wherever used. Taking \(C_*\) large guarantees that the maximum equals the frozen conserved \(C_*|P|^{1/2}\) wherever a nonpositive bracket of \(J_0\) was not proved, by compact separation from the principal characteristic. Its bracket elsewhere is nonpositive.

Inside the outgoing chart let \(\theta\) be a nondecreasing smooth scalar cutoff of
\[
                     q=(1+{\cal I})/x^2+e^2 .
\]
Choose two small positive thresholds for its transition, and extend it as one outside the local cone. By (2)–(3), \(q\asymp |z|^2+e^2+x^{-2}\), so at large phase the transition is inside the cone where \(J_0\) equals the multiple of \(J_{\rm loc}\). On the transition \(J_0\) is elliptic. The exact frozen derivative of \(q\) is
\(-2{\mathscr P}_y(1+{\cal I})-8 x^2{\mathscr P}_y e^2\le0\). Interpolate by
\[
 J=J_0+\theta(q)\bigl(\mathcal M(J_0,C_*|P|^{1/2})-J_0\bigr).
\]
There is no need to define the maximum where \(\theta=0\). In its transition both operands have nonpositive frozen bracket, and the difference multiplying the nonpositive cutoff derivative is nonnegative. Hence the full bracket is nonpositive at high phase. Away from the small local cone \(J\) is elliptic with bounded time derivatives of order two. Inside it equals the local multiple and satisfies its upper derivative bound. Smoothly extend over bounded phase and add a sufficiently large constant. The final real moving-coordinate symbol satisfies
\[
 J\in\Gamma^2,\qquad J\ge c(1+|U|^2),\qquad
                     \partial_t J+\{J,P\}\le C J.                 \tag{7}
\]
The constants and each fixed symbol derivative are uniform on the compact strict interval. The construction also applies to the reversed generator, replacing the negative transverse Hessian by the positive one and using the positive quadratic of the same sign as needed in \(I_B\). Its outgoing pole is the original incoming ray, and the symmetric slope orientation reverses accordingly.

## Shifted form estimate and occupation tails

Write the physical shifted generator as \(C_\delta-i\delta D_\delta\), where \(D_\delta=A'(t)+O(\delta^2)\) in the degree-four real polynomial coefficients. The shift coercivity gives \(D_\delta\ge c W^2\) at small positive shifts, with \(W=1+\sum N_j\) in the original physical coordinates. Let \(u_\delta\) be its variational solution and \(v_\delta=\sqrt\delta Wu_\delta\). Then
\[
 \int\|v_\delta\|^2dt\le C\|\psi\|^2,\qquad
 \sup_t\|u_\delta(t)\|\le\|\psi\|.
\]
Pull the moving observable back to the fixed physical Hilbert space by \(J_{\rm ph}^w=M J^w M^*\). Its polynomial-growth symbol is the real \(J_{\rm ph}(t,\zeta)=J(t,S(t)^{-1}\zeta)\), where \(S(t)\) includes the chirp. This and its derivatives have bounded \(\Gamma^2\) seminorms on the compact interval, as do the order-two operators in the moving frame. Differentiating the real metaplectic covariance and using \(K=-iM^*M'\) gives exactly on the Schwartz core
\[
 M^*((J_{\rm ph}^w)'+i[A,J_{\rm ph}^w])M
        = (\partial_t J)^w+i[H,J^w].
\]
Thus the time dependence of the chart is included precisely in the full moving \(H\) used in (7). This equality is also the corresponding oscillator-scale form identity by density.

The standard global Weyl calculus gives the order-four principal bracket \(\{J,P\}\), with a bounded order-zero commutator remainder. Here at most the first and third Weyl bracket terms occur because \(P\) has degree four, and an order-two symbol differentiated three times has order minus one. Apply the Fefferman–Phong lower bound for a nonnegative order-four symbol in the admissible metric \(|d\zeta|^2/\langle\zeta\rangle^2\). Its uncertainty function is \(\langle\zeta\rangle^2\), and \(S(\lambda_g^2,g)=\Gamma^4\). This gives a bounded lower loss for \(CJ-\partial_tJ-\{J,P\}\ge0\) from (7), or
\[
                    (\partial_t J)^w+i[H,J^w]\le C J^w+C .
                                                                    \tag{8}
\]
The metric is slowly varying and temperate by polynomial weight estimates and satisfies the uncertainty condition. All applications are to uniformly bounded symbol families in this metric. The anti-Wick comparison for order two has a bounded error, so by adding a constant in (7) we can also require \(J^w\ge1\) and \(J^w\ge c(1+N_\perp)\), where \(N_\perp\) is the sum of the two transverse number operators in the moving coordinates. [Fefferman–Phong theorem for admissible metrics, Theorem 2.5.5](https://webusers.imj-prg.fr/~nicolas.lerner/ch2booklerner.pdf)

For the damping, let \(W_t=M^* W M\), with principal symbol \(w_t>0\) elliptic of degree two uniformly. The real symbol \(d_{\delta,t}\) of \(M^*D_\delta M\) has uniformly positive leading quartic on the unit sphere. This follows by testing the physical coercive form on coherently translated states and applying the fixed-time canonical transformation. At sufficiently large phase \(d_{\delta,t}/w_t^2\ge c>0\). Global composition with the two inverse oscillator weights yields
\[
 W_t^{-1}\bigl((M^*D_\delta M)J^w+J^w(M^*D_\delta M)\bigr)W_t^{-1}
       =\left(2d_{\delta,t}J/w_t^2\right)^w+O_{\mathcal H\to\mathcal H}(1).
\]
The displayed product is extended smoothly over bounded phase. In particular it includes the full degree-three part of \(d_{\delta,t}\). The inverse and product remainders reduce the symbol order by two or more from the resulting order two. By (7) the displayed symbol dominates \(c(1+|U|^2)-C\), so positive anti-Wick comparison gives the lower form bound \(c(1+N_\perp)-C\) for this conjugated anticommutator, uniformly in the shift and time. In the physical equation its negative is paired with \(M^*v_\delta\).

For \(\psi\in D(W^{1/2})\), the fixed-positive-shift path lies in
\(L^2_t D(W^{3/2})\cap C_t D(W^{1/2})\), with derivative in the completed \(L^2_tD(W^{-1/2})\) scale. To see this, first differentiate the \(W\)-moment of the finite total-occupation approximation. The moment commutes with each finite projection, so the full commutator and anticommutator forms apply to the finite vectors. The real commutator is order four. The damping anticommutator \(D_\delta W+W D_\delta\) has full symbol \(2 d_\delta w\) of order six with remainder of order at most four, where \(w\) is the physical positive principal oscillator quadratic. At high phase \(d_\delta\) has its uniformly positive quartic bound. Anti-Wick positivity with Gaussian error of order four therefore gives the damping lower bound
\(c\|W^{3/2}u\|^2-C\|Wu\|^2-C\|u\|^2\).
The order-four losses are bounded by \(C\|Wu\|^2\). For each fixed positive shift the lower powers can be absorbed using \(\|Wu\|^2\le\epsilon\|W^{3/2}u\|^2+C_\epsilon\|W^{1/2}u\|^2\). Gronwall yields the asserted higher scale bounds, uniformly in the finite cutoff at that shift. The derivative follows from the order-four generator bound, and weak-scale passage to the unique already constructed variational solution gives the stated time regularity by the Hilbert-triple product rule for center \(D(W^{1/2})\).

This regularity also justifies differentiating \(\langle u_\delta,J_{\rm ph}^w u_\delta\rangle\). For example project the path and its derivative to finite occupation and pass in the two strong time-integrated scale norms. The observable maps \(D(W^{3/2})\) to \(D(W^{1/2})\) and is bounded as a form on the center. The time-dependent coefficients have the same regularity. The real shift difference \(C_\delta-A\) is order four with coefficients \(O(\delta^2)\), so its commutator with \(J_{\rm ph}^w\) costs \(C\delta^2\|Wu_\delta\|^2\), integrably \(O(\delta)\|\psi\|^2\). The remaining two terms are controlled by (8) and the damping lower bound. Writing \(E_\delta=\langle u_\delta,J_{\rm ph}^w u_\delta\rangle\), we obtain
\[
 E_\delta'+c\langle M^*v_\delta,(1+N_\perp)M^*v_\delta\rangle
   \le C E_\delta+C\|v_\delta\|^2+C\delta^2\|Wu_\delta\|^2+C\|u_\delta\|^2 .
\]
The initial energy at any source in this strict interval is bounded by \(C\|W^{1/2}\psi\|^2\). Integration and Gronwall now give
\[
 \boxed{\displaystyle
 \sup_t E_\delta(t)+
   \int\langle M^*v_\delta,(1+N_\perp)M^*v_\delta\rangle dt
                     \le C_I\|W^{1/2}\psi\|^2.}                   \tag{9}
\]
The constants here are independent of the shift. The extra positive-shift regularity used to justify the computation only needed bounds at fixed shift.

The time-dependent affine transverse oscillator basis \(\phi_{\boldsymbol n}(t)\) of the moving channel is obtained by smooth bounded blockwise symplectic changes and affine displacements on the compact interval. The quadratic weight \(1+n_1+n_2\) in that basis is uniformly form equivalent to \(1+N_\perp\) on the moving-coordinate Hilbert space. Let \(\Pi_{\le L}(t)\) be the transverse projection onto the channels with \(n_1+n_2\le L\). By (9),
\[
  \int \|(1-\Pi_{\le L}(t))M(t)^*v_\delta(t)\|^2dt
                \le \frac{C_I}{L+1}\|W^{1/2}\psi\|^2 .
\]
For an arbitrary fixed Hilbert input, first take a fixed dense \(D(W^{1/2})\) approximation and use the unweighted \(v_\delta\) norm estimate on the difference trajectories. Sending \(L\) to infinity and then removing the approximation proves tightness for every fixed input. For a fixed earlier source outside the strict interval, choose a strict intermediate time before the target compact interval where the shifted solution converges strongly to its real limit. Such a point exists by the earlier almost-every-target theorem for each fixed source. Exact shifted composition and the unweighted norm bound let us replace that intermediate input by its fixed strong limit with a vanishing \(L^2\) difference for \(v_\delta\). This gives the same tightness on every compact strictly postcritical interior after the original source. The reversed assertion follows by applying the same proof to the reflected analytic time and its outgoing pole.

This estimate controls the unscaled transverse quantum numbers of the actual normalized dissipation. The weight is the physical one on \(u_\delta\), transported by the real metaplectic covariance into the moving channel. Longitudinal trace saturation and the distribution of mass among the retained finite transverse channels remain separate questions.

## Replay

The script checks the two local action derivative formulas by rational arithmetic on both longitudinal ends. It reconstructs the actual full physical Weyl polynomial from the pinned projective coefficients, first making the finite inverse heat conversion in the original normalized oscillators and adding all three free oscillators. At \(X-X_c=10^{-7}\) and unit fixed coupling, it computes the real pole and chirp chart and numerically differentiates this symplectic chart in the analytic clock. For the convention \(M^*\zeta M=S\zeta\), the connection Hessian is \(J S^{-1}S'\), with \(J\) the canonical Poisson matrix. The replay checks its symmetry and algebraic relation to \(S^{-1}S'\), and adds the associated real quadratic to the frozen polynomial. The resulting \(x^2\) coefficient is approximately \(-7.24426\), including the connection contribution \(-7.55751\). The affine center in the even pair is approximately \((-0.152694,-0.353416)\).

It solves the exact frozen energy relation and integrates the co-rotating transverse equation for \(x_0=\pm10^{12}\) and \(E=\pm10^{22}\), starting at the transverse vector \((2,-1,3,1)\). The normalized initial \(|E/x_0^4|\) is \(10^{-26}\). Restarting the orbit at log radius \(s=0.4\) and integrating to the same final radius gives a maximal relative action discrepancy below \(9.7\times10^{-11}\). The maximal change in the co-rotating vector between \(s=4\) and \(s=5\) was below \(9.1\times10^{-8}\). These finite numerical tests check the full frozen-coefficient action in the presence of the moving connection. The continuum form and uniform occupation estimates follow from the proof above.

Use mpmath, NumPy and SciPy, with the pinned projective and coefficient scripts. Supply paths with --flow, --two, --three, --endpoint and --critical-seeds in an isolated experiment layout.
