# Dynamic transverse occupation tightness for coupled radiation

For the actual two-standing-mode radiation polynomial near its first principal transition, we prove tightness of the lower-shift dissipation measures in the transverse oscillator index on compact strictly postcritical intervals. The result uses a positive classical observable controlling the unscaled transverse action, with a global upper differential inequality familiar from energy estimates. The observable uses the exact angular scattering orbit at a frozen time, including the cubic and lower Weyl terms. Its quantized energy estimate rules out a positive dissipation remainder at diverging transverse indices for every fixed Hilbert-space input.

## The fixed-clock Hamiltonian and previously established estimates

We use the physical canonical quadratures \(Z=(q_1,\xi_1,x,\xi)\), \(x=q_2,\xi=\xi_2\), \(U=(q_1,\xi_1)\), in the increasing analytic positive-drift clock. Put \(W=1+N_1+N_2\), the Weyl quantization of \(w(Z)=|Z|^2/2\). Denote by \(a(t,Z)\) the real full Weyl polynomial of the generator \(A(t)=a(t)^w\), and by \(p=a_4\) its homogeneous quartic. The operator has polynomial degree four, includes the actual cubic, quartic and quadratic terms, their Wick-to-Weyl corrections, and the scalar addition of the positive drift construction. The sign-reversal symmetry of the first standing mode makes all terms even in \(U\). The quartic part on the amplitude chart of the characteristic sphere has the form
\[
 p=K R^4 G(t,z_a,r),\quad
 G=f(t,r)+z_a^T M(t,r)z_a+f_1(t,z_a),\quad
 R=A_2,\quad r=W_2/R,\quad z_a=(A_1,W_1)/R.
\]
Here \(K>0\), the common Poisson scale \(\gamma>0\), \(M\) negative definite on the root interval, and \(f_1\) negative elliptic quartic. The characteristic direction lift is compactly contained in \(R\ne0\). The two poles are \(z_a=0,r=r_o,r_i\), with \(r_o<r_i\), \(f_r(r_o)>0>f_r(r_i)\). We restrict to a compact interval \(I\) in the earlier strict postcritical neighborhood where these properties and strict concavity \(f_{rr}<0\) on the root interval hold uniformly. The exact physical chart \((U,x,\xi)\) has \(x\ne0\) on the outgoing pole, whose slope is \(y_o=\xi/x\) with \(g_o=p_\xi(t,0,1,y_o)>0\). Both signs of \(x\) are included.

Writing the lower shifted generator as \(C_\delta-i\delta D_\delta\), its Hermitian components satisfy \(C_\delta=A+O_{\Gamma^4}(\delta^2)^w\), where \(O_{\Gamma^4}\) denotes bounded-family global Shubin symbol seminorms of the indicated size. The real symbol of \(D_\delta\) has degree at most four and uniformly smooth coefficients. Its principal homogeneous part is strictly positive on the sphere uniformly for small shifts, because the positive-drift construction gives \(A'\ge cW^2\). This last symbol implication follows by testing on high translated coherent states, dividing by the fourth power of their center radius, and sending that radius to infinity. For a fixed source \(\psi\), the shifted forward solution is the contractive variational path \(u_\delta\) with derivative \(-iC_\delta u_\delta-\delta D_\delta u_\delta\) in the scale dual of \(D(W)\). Its exact norm estimate gives
\[
 v_\delta=\sqrt\delta W u_\delta,\qquad
 \sup_t\|u_\delta(t)\|\le\|\psi\|,\qquad
 \int\|v_\delta\|^2\,dt\le C\|\psi\|^2.
 \tag{1}
\]
The real boundary convergence is strong for almost every target from every fixed source. The outgoing phase-space radial theorem further confines every normalized dissipation measure to the outgoing pole and its antipodal lift. These are the previously established results that are used below.

[Positive outgoing dissipation profile](https://github.com/the-omega-institute/trureturing-experiments/issues/2518) · [Moving channel construction](https://github.com/the-omega-institute/trureturing-experiments/issues/2516)

## A smooth outgoing action from full frozen scattering

Freeze \(t\) and use a small cone around the physical outgoing ray. For \(|x|\) large write
\[
 a(t,Z)=x^4 P(t,z,y,\ell),\qquad
 z=U/x,\quad y=\xi/x,\quad \ell=1/x .
\]
The polynomial \(P\) in these arguments is smooth up to \(\ell=0\), even in \(z\), and \(P(t,0,y,\ell=0)=p(t,0,1,y)\). In a neighborhood of \(z=0,y=y_o,\ell=0\) we have \(P_y\ge c_I>0\). At fixed dimensionless energy \(e=a/x^4\), the implicit function theorem solves \(y=Y(t,z,e,\ell)\) smoothly, including both signs of \(\ell\). In this chart \(Y-y_o=O(|z|^2+|e|+|\ell|)\) with the corresponding smooth derivative bounds. The outgoing mixed quadratic is \(B_o(U)=U^T B_o U\) with negative definite symmetric matrix \(B_o\). Write \(L_o=2\mathsf J B_o/g_o\), where \(\mathsf J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\). Its linear evolution is an oscillator preserving the norm squared \(I_B(u)=-u^T B_o u\). Equivalence constants and bounds of \(e^{sL_o}\) for real \(s\) are uniform on \(I\).

Starting from \(x_0,U_0,e_0,\ell_0\) in this neighborhood, use \(s=\log(|x|/|x_0|)\) along the frozen Hamilton flow. Since \(\dot x=x^3P_y\), this variable increases towards escape on either end. Energy conservation and \(x=x_0e^s\) give \(e=e_0e^{-4s}\) and \(\ell=\ell_0 e^{-s}\). Put \(u(s)=U(s)/x_0\), so \(z=u(s)e^{-s}\). The transverse Hamilton equation exactly reduces to
\[
 {du\over ds}
   ={e^s\mathsf J P_z(t,u e^{-s},Y(t,u e^{-s},e_0e^{-4s},\ell_0e^{-s}),\ell_0e^{-s})
       \over
       P_y(t,u e^{-s},Y(t,u e^{-s},e_0e^{-4s},\ell_0e^{-s}),\ell_0e^{-s})}.
\]
The Taylor expansion in \(z,e,\ell\), with evenness in \(z\), gives
\[
 {du\over ds}=L_o u+\mathcal R(s,t,u,e_0,\ell_0),\qquad
 |\mathcal R|
 \le C(|u|^2 e^{-2s}+|e_0|e^{-4s}+|\ell_0|e^{-s})|u| .
 \tag{2}
\]
The expansion is smooth with the corresponding derivative bounds on compact small sets. In particular it includes the actual lower terms, with their explicit positive powers of \(\ell\).

In co-rotating coordinates \(b=e^{-sL_o}u\), the new right side is integrable in \(s\), with a uniform integrable Lipschitz bound on a fixed small ball of \(b\). Choose the initial parameters sufficiently small that the integrated bound multiplied by the oscillator equivalence constants is small. Gronwall and continuation then keep \(b\) in a ball of radius \(C|z_0|\) for all \(s\ge0\), hence keep the orbit in the implicit chart while \(x\) grows. Its variation from \(b(0)=z_0\) has bound \(C(|z_0|^2+|e_0|+|\ell_0|)|z_0|\). Thus \(b(s)\) converges to \(b_\infty(t,z_0,e_0,\ell_0)\) with \(|b_\infty|\asymp |z_0|\). This limit is smooth including at the origin of these small variables. One proof differentiates the co-rotating integral equation. Any \(t\) derivatives of \(e^{\pm sL_o(t)}\) grow at most polynomially in \(s\), by differentiating the matrix exponential using its product integral and the uniform boundedness of the undifferentiated factors. Derivatives of the co-rotating right hand side with respect to all initial parameters and \(b\) are therefore bounded by a polynomial in \(s\) times \(e^{-s}\), on a smaller initial parameter neighborhood. The linearized integral equations have integrable Gronwall coefficients, and induction over derivative order gives bounded derivatives in \(s\) and convergence of each to the differentiated limit. Uniform derivative convergence on compact parameter sets proves smoothness. Since \(b_\infty(t,0,e,\ell)=0\), the smooth function \(i=I_B(b_\infty)\) is comparable to \(|z|^2\), with \(i_t,i_e,i_\ell=O(|z|^2)\), uniformly. The estimates include \(\ell=0\).

Define the real outgoing action on the high-phase local cone by
\[
 \mathcal I(t,Z)=x^2 i(t,U/x,a(t,Z)/x^4,1/x).
\]
It is the limit of \(I_B(U(s))\) along the full frozen orbit, because \(I_B\) is invariant under \(e^{sL_o}\). Starting at a later point of that very orbit gives the same limit. The forward orbit stays in the implicit chart as just proved, and this identifies the frozen Hamilton derivative exactly,
\[
 \{\mathcal I,a\}=0,\qquad \mathcal I\asymp |U|^2,\qquad
 |\partial_t\mathcal I|\le C\mathcal I .
 \tag{3}
\]
The last assertion differentiates in the fixed physical quadratures: \(x,z,\ell\) are then fixed and \(\partial_t e\) is uniformly bounded. The symbol has order two in the full global Shubin estimates on this cone. Indeed \(x\asymp |Z|\) there, and each phase derivative of \(z,y,e,\ell\) reduces its order by one. The preceding smooth bounds of \(i\) then imply \(|\partial_Z^\alpha\mathcal I|\le C_\alpha\langle Z\rangle^{2-|\alpha|}\) including time derivatives. This argument avoids any division by the vanishing transverse magnitude.

A convenient local positive action also controls the normalized energy offset:
\[
 J_{\rm loc}=\mathcal I+\mathcal I^2/x^2+x^2 e^2 .
\]
In the frozen flow \(\dot x=x^3P_y\), \(\dot e=-4x^2 P_y e\). Using (3) gives
\[
 \{J_{\rm loc},a\}=-2P_y\mathcal I^2-6P_y x^4 e^2\le0 .
 \tag{4}
\]
Moreover \(|\partial_t (x^2 e^2)|\le Cx^2 |e|\) and \(\partial_t\mathcal I,\partial_t(\mathcal I^2/x^2)\) are bounded in magnitude by \(CJ_{\rm loc}\). Young's inequality absorbs the \(x^2|e|\) term into the strict negative term in (4) with an additive constant. Hence
\[
 \partial_tJ_{\rm loc}+\{J_{\rm loc},a\}
                      \le C(1+J_{\rm loc}) .
 \tag{5}
\]
The symbol is smooth in the full cone rather than just on the characteristic.

## Extension across the characteristic sphere

On the characteristic use \(b=-4G+z_a\cdot G_{z_a}\). The exact principal frozen derivatives in the amplitude chart are \(\{r,p\}=\gamma K R^2 b\) and \(\{R,p\}=\gamma K R^3G_r\). On \(G=0\), the negative transverse terms give
\[
 -b\ge2 f,\qquad
 G_r\le {f\over r-r_o}+C_0 f ,
\]
uniformly away from \(r=r_o\), where \(C_0=\sup\|M_r\|/\inf\lambda_{\min}(-M)\). These inequalities follow by the physical root geometry and the concavity of \(f\): from \(f=-z_a^TMz_a-f_1(z_a)\), we have \(|z_a|^2\le f/\inf\lambda_{\min}(-M)\), \(-b\ge2 f\), and \(f_r\le f/(r-r_o)\). With a constant \(c>C_0\), choose
\[
 F(t,r)=(r-r_o)e^{c(r-r_o)},\qquad J_{\rm mid}=R^2 F(t,r).
\]
Then on the open characteristic away from the poles,
\[
 \{J_{\rm mid},p\}
 =\gamma K R^4[2G_r F+bF_r]
 \le -2\gamma K R^4(c-C_0)f F <0 .
 \tag{6}
\]
At the incoming pole this derivative is \(2\gamma K R^4 f_r(r_i)F(r_i)<0\). The middle action is positive away from the outgoing pole. Thus it extends with strictly negative bracket, bounded above by \(-c_1|Z|^4\), in an angular neighborhood of each compact characteristic portion separated from that pole. On each such neighborhood the replacement of \(p\) by \(a\) costs \(O(|Z|^3)\), so the frozen derivative with the full symbol is nonpositive for all sufficiently high phase.

Choose an angular transition where \(r-r_o\) lies between two small fixed positive numbers such that the transition lies inside the outgoing cone and stays separated from the pole on the characteristic. This is possible on the compact interval \(I\), because points of the characteristic with \(r\) close to \(r_o\) have \(|z_a|\) small, and the corresponding physical outgoing chart is smooth. Take \(\chi_0(t,r)\) a smooth decreasing function of \(r-r_o(t)\), equal to one below the transition and zero above it. On the characteristic transition \(b<0\), so \(\{\chi_0,p\}\ge0\); it retains this sign for the full symbol on a small angular neighborhood at large radius. The sign is strict wherever \(\chi_0'\ne0\), since the bracket is \(\chi_0'\{r,a\}\) and \(\{r,a\}<0\) there. By compactness and the positivity of \(J_{\rm mid}/|Z|^2\) on that transition, a small uniform constant \(\lambda>0\) gives \(\lambda J_{\rm loc}\le J_{\rm mid}\) on its high-phase angular neighborhood. This uses the order-two bound of \(J_{\rm loc}\). Form there
\[
 J_0=\chi_0\lambda J_{\rm loc}+(1-\chi_0)J_{\rm mid}.
\]
In the local and middle regions use their respective pure expressions. Passing between them contributes the additional bracket \(\{\chi_0,a\}(\lambda J_{\rm loc}-J_{\rm mid})\le0\). Combining (4), (6), and the strict negativity away from the outgoing pole proves
\[
 \{J_0,a\}\le0
\]
on a sufficiently small fixed angular neighborhood of the entire characteristic lift, at high phase. On the characteristic transition both terms are strictly negative at high phase: in (4) the transverse action is comparable to \(|Z|^2\) there. Their signs persist in the neighborhoods already chosen. The function \(J_0\) is nonnegative and elliptic of order two outside a smaller local outgoing cone, because \(J_{\rm mid}\) is positive and the local action near any separated characteristic point is comparable to \(|Z|^2\). Its time derivative there is bounded by \(C J_0\). It also equals \(\lambda J_{\rm loc}\) near the outgoing pole. Smooth angular cutoffs extend \(J_0\) to all high phase with \(J_0\asymp|Z|^2\) outside the chosen characteristic neighborhood, using \(|Z|^2\) as a positive exterior function. Take the cutoff equal to one on a smaller neighborhood of the characteristic on which the established frozen bracket is nonpositive. For this extension no sign is required outside that smaller neighborhood yet. All coefficients are smooth with uniform order-two symbol bounds, by the compact geometry of \(I\).

## Globally maintaining the upper derivative sign

Away from the characteristic the full frozen conserved polynomial \(a\) has a square root of its absolute value that is a smooth positive order-two symbol at high phase. Direct use of that square root at the characteristic would have a singularity. We use a smooth maximum and retain the exact outgoing action where this singularity could affect the symbol.

For \(u>0,v\ge0\), use a smooth monotone homogeneous maximum \(M(u,v)\), equal to \(u\) when \(v\le u/2\), equal to \(v\) when \(v\ge2u\), and at least \(u\). One explicit construction is
\[
 M(u,v)=\int_{1/2}^2\max(u,\rho v)\,d\varpi(\rho)
\]
with a smooth compactly supported probability density of mean one in that interval. Smoothness for positive arguments follows by split integration at \(\rho=u/v\); the constant branches extend it smoothly to \(v=0\). Monotonicity in \(u\) follows from that of the integrand.

On the high-phase region away from a small outgoing cone, \(J_0\) is elliptic. Form
\[
 J_{\max}=M(J_0,C_*|a|^{1/2}).
\]
Because \(M\) equals \(J_0\) when its second argument is small, \(J_{\max}\) is smooth even across \(a=0\) in this region: near its transition \(|a|\asymp |Z|^4\) with uniform constants, and elsewhere on its characteristic branch it equals \(J_0\). Increase the constant \(C_*\) so that outside the smaller characteristic neighborhood \(C_*|a|^{1/2}\ge2J_0\) at high phase. This is possible by the strictly positive minimum of \(|p|/|Z|^4\) on the compact angular complement, and \(a-p=O(|Z|^3)\). Then \(J_{\max}\) equals the conserved square root wherever \(J_0\)'s bracket sign was not established. Elsewhere its frozen bracket is \(M_u\{J_0,a\}\le0\), because the second argument is a function of the conserved frozen energy. It is elliptic on the region used so far.

Inside the exact local cone, write \(h=\mathcal I/x^2+e^2\). It is comparable to \(|z|^2+e^2\), and
\[
 \{h,a\}=-2x^2P_y\,\mathcal I/x^2-8x^2P_y e^2\le0.
\]
Take a smooth monotone increasing cutoff \(\theta(h)\) equal to zero below a sufficiently small positive threshold and one above a second threshold, both with transition contained inside the region where \(J_0=\lambda J_{\rm loc}\). Extend \(\theta\) as one outside the local cone. The smallness of the thresholds ensures it is already one near the boundary of the exact cone in its outgoing physical chart. This assertion uses the comparability \(h\asymp |z|^2+e^2\) in that implicit chart and its coordinate description of the cone. At large \(|x|\), \(|\ell|\) is below any fixed chart threshold. On the region where \(\theta>0\), \(J_0\) is bounded below by a positive multiple of \(|Z|^2\). Define \(J_{\max}\) there by the smooth formula just given. This avoids defining its possibly singular expression at the exact outgoing ray.

Now set
\[
 J=J_0+\theta(h)(J_{\max}-J_0).
 \tag{7}
\]
Where \(\theta=0\) it equals the exact local action \(J_0\). On its transition both \(J_0\) and \(J_{\max}\) have nonpositive frozen bracket and \(J_{\max}\ge J_0\). The extra term \(\{\theta,a\}(J_{\max}-J_0)\) is nonpositive. Everywhere else it equals \(J_{\max}\) with its established bracket sign. Thus (7) is a global smooth order-two high-phase symbol with \(\{J,a\}\le0\). Away from the smaller exact cone, \(J\asymp|Z|^2\) and its time derivative has bound \(CJ\). Inside it equals \(\lambda J_{\rm loc}\), so (5) gives the upper differential bound. The smooth maximum's symbol estimates are uniform: each transition occurs where \(J_0\) is elliptic and \(|a|\asymp|Z|^4\) with fixed constants, while its two fixed branches reduce to smooth symbols individually. Extend across bounded phase by a smooth cutoff equal one on high phase and a nonnegative function comparable there to \(1+|U|^2\). All brackets and time derivatives on the compact transition are uniformly bounded. Adding a sufficiently large fixed positive constant preserves the upper bound and gives the following global estimates:
\[
 \boxed{\quad
 J\in\Gamma^2,\quad J\ge c(1+|U|^2),\qquad
 \partial_t J+\{J,a\}\le C J.
 \quad}
 \tag{8}
\]
Here \(\Gamma^m\) denotes smooth functions with derivative bounds
\(|\partial_Z^\alpha f|\le C_\alpha\langle Z\rangle^{m-|\alpha|}\). All symbol bounds are uniform on \(I\) and include the time derivative. The proof only requires the actual frozen outgoing scattering in a small cone and the upper derivative on the middle characteristic. In particular the invariant negative elliptic first-mode plane causes no conflict: the exterior conserved energy branch is available there.

## Quantized action inequality

Use Weyl quantization in the same physical quadratures. We recall two standard order estimates specific to the global Shubin metric. The product of symbols of orders \(m,n\) has the leading pointwise product with remainder in \(\Gamma^{m+n-2}\). The commutator \(i[a^w,J^w]\) has leading symbol \(\{J,a\}\) in \(\Gamma^4\) and remainder in \(\Gamma^0\), since the first correction has three derivatives of each factor. The inverse oscillator weight has symbol in \(\Gamma^{-2}\) with leading symbol \(1/w\) at high phase. Anti-Wick quantization of a symbol of order two differs from its Weyl quantization by a bounded order-zero operator, by second-order Gaussian convolution. Positive anti-Wick symbols give positive quadratic forms.

We also use the scalar Fefferman–Phong estimate in the admissible metric \(g_Z(V)=|V|^2/\langle Z\rangle^2\). Its symplectic dual metric is \(g_Z^\sigma(V)=\langle Z\rangle^2|V|^2\), with uncertainty parameter \(\lambda_g=\langle Z\rangle^2\). The metric is slowly varying and temperate by the triangle and polynomial weight estimates, satisfies the uncertainty condition, and \(S(\lambda_g^2,g)=\Gamma^4\). The estimate states that nonnegative real \(S(\lambda_g^2,g)\) symbols have Weyl quantization bounded below by \(-C\), with uniform constant for bounded symbol families. This is the order-zero loss bound, appropriate to the degeneracy of \(J\) on the outgoing ray. Applying it to \(CJ-\partial_tJ-\{J,a\}\ge0\) in (8), and including the order-zero commutator remainder, gives
\[
 (\partial_tJ)^w+i[A,J^w]\le C J^w+C .
 \tag{9}
\]
Adding a constant to \(J\) once more if necessary, \(J^w\ge1\), by the anti-Wick comparison and the positive symbol bound. The same comparison yields a quadratic-form estimate \(J^w\ge c(1+N_1)-C\), where \(N_1\) is the physical first oscillator occupation. The reference for the Fefferman–Phong bound in an admissible metric is [Lerner's metrics and Weyl calculus, Chapter 2, Theorem 2.5.5](https://webusers.imj-prg.fr/~nicolas.lerner/ch2booklerner.pdf).

The shift damping controls the same transverse action. Write \(d_\delta\) for the real degree-four Weyl symbol of \(D_\delta\). Its uniformly positive principal part gives \(d_\delta/w^2\ge c\) at sufficiently high phase. Global symbol composition shows
\[
 W^{-1}(D_\delta J^w+J^w D_\delta)W^{-1}
       =\operatorname{Op}^w(2d_\delta J/w^2)+R_\delta ,
\]
using a fixed smooth bounded-phase extension of the displayed leading symbol, with a uniformly bounded remainder. The expression uses the full polynomial \(d_\delta\) with the high-phase cutoff. It has full order two, and the two inverse weights and Weyl product corrections contribute only order zero. No cubic contribution is discarded. Because this leading symbol dominates \(c(1+|U|^2)\) outside a bounded phase set, the anti-Wick comparison implies
\[
 W^{-1}(D_\delta J^w+J^w D_\delta)W^{-1}
                              \ge c(1+N_1)-C .
 \tag{10}
\]
This is a form on the scale \(D(W^{1/2})\). The argument uses the positivity of the damping symbol and of the action even when the latter is small along the outgoing ray.

For fixed \(\delta>0\) and input in \(D(W^{1/2})\), the shifted variational trajectory has the additional regularity
\[
 u_\delta\in L^2_tD(W^{3/2})\cap C_tD(W^{1/2}),\qquad
 u_\delta'\in L^2_tD(W^{-1/2}).
 \tag{11}
\]
Here \(D(W^{-1/2})\) denotes the completed negative oscillator scale. For clarity this follows by the standard Galerkin moment argument in this setting. At a total-occupation cutoff \(P_M\), the derivative of \(\langle u,Wu\rangle\) contains the commutator \(i[C_\delta,W]\), order four, and the negative damping anticommutator \(-\delta(D_\delta W+W D_\delta)\), of elliptic degree six. The \(W\) observable commutes with \(P_M\), so these are the exact full forms on its finite range. By Weyl calculus the damping anticommutator has full order-six symbol \(2d_\delta w\) modulo order four. Its uniform high-phase positive principal part gives the pointwise lower bound \(2d_\delta w\ge c w^3-C\langle Z\rangle^4\). Apply anti-Wick quantization, which preserves pointwise order, and convert to Weyl forms with a remainder of order four for the order-six symbol. The damping anticommutator is consequently bounded below by \(c'\|W^{3/2}u\|^2-C'\|Wu\|^2-C'\|u\|^2\). This uses the full \(d_\delta\), including its cubic terms. The commutator is bounded by \(C\|Wu\|^2\). The diagonal oscillator inequality \(\|Wu\|^2\le\epsilon\|W^{3/2}u\|^2+C_\epsilon\|W^{1/2}u\|^2\) absorbs these errors for each fixed \(\delta\). Gronwall gives a bound in \(L^\infty_t D(W^{1/2})\cap L^2_tD(W^{3/2})\) uniform in \(M\) at that shift. Polynomial order-four action maps \(D(W^{3/2})\) to \(D(W^{-1/2})\), with projections uniformly bounded on those scales. Pass to the variational solution by weak compactness, its already established unique finite-test limit, and the Hilbert-scale continuity theorem for \(D(W^{3/2})\subset D(W^{1/2})\subset D(W^{-1/2})\), with the middle-space dual pairing. Equivalently apply that theorem to \(W^{1/2}u_\delta\in L^2D(W)\) with derivative in the \(D(W)\) dual. This gives (11), including its endpoint trace.

The product rule for \(\langle u_\delta,J^w u_\delta\rangle\) now follows by projecting \(u_\delta,u_\delta'\) onto finite oscillator subspaces and passing in these strong scale norms. The order-two observable maps \(D(W^{3/2})\) to \(D(W^{1/2})\), while the derivative is paired in \(D(W^{-1/2})\). Its time derivative has the same order bound. The product rule has the Hamilton part in (9), the commutator with \(C_\delta-A\) and the damping part (10). The difference \(C_\delta-A\) has order-four symbol seminorms \(O(\delta^2)\), whose commutator with \(J^w\) is of order four with the same factor. Its time-integrated absolute contribution is bounded by \(C\delta^2\int\|Wu_\delta\|^2\le C\delta\|\psi\|^2\) by (1). The damping contribution is the negative of (10) evaluated on \(v_\delta=\sqrt\delta W u_\delta\). Accordingly, denoting \(E_\delta(t)=\langle u_\delta(t),J(t)^w u_\delta(t)\rangle\), we have for almost every time
\[
 E_\delta'(t)+c\langle v_\delta(t),(1+N_1)v_\delta(t)\rangle
 \le C E_\delta(t)+C\|v_\delta(t)\|^2
             + C\delta^2\|Wu_\delta(t)\|^2+C\|u_\delta(t)\|^2 .
\]
Gronwall and (1) prove the uniform estimate on compact strict intervals, for each fixed source \(s\) therein and \(\psi\in D(W^{1/2})\):
\[
 \boxed{\quad
 \sup_{t\ge s}E_\delta(t)+
       \int_s^b\langle v_\delta,(1+N_1)v_\delta\rangle dt
           \le C_I\|W^{1/2}\psi\|^2,\qquad b\in I .
 \quad}
 \tag{12}
\]
The source expectation is bounded by this norm because \(J\) has order two. All shift-independent constants use only the estimates on \(I\).

## Consequences for fixed inputs and channel measures

Let \(\Pi_n(t)\) project onto the \(n\)-th transverse eigenvector of the actual outgoing quadratic. Their parameter-dependent chirp and dilation are uniformly bounded canonical maps on the compact strict interval. The positive quadratic operator \(1+\sum_{n\ge0} n\Pi_n(t)\) on the transverse space is form-equivalent to \(1+N_1\), uniformly on \(I\). Thus (12) and spectral truncation give the estimate
\[
 \int_s^b \Big\|\Big(1-\sum_{n=0}^L\Pi_n(t)\Big)v_\delta(t)\Big\|^2 dt
 \le {C_I\over L+1}\|W^{1/2}\psi\|^2 .
 \tag{13}
\]
This is a dynamical control of the unscaled oscillator index. For an arbitrary fixed Hilbert input, approximate by one fixed source in \(D(W^{1/2})\). Contractivity and (1) applied to the difference input give a uniform bound for its integrated tail norm. Send \(L\to\infty\) for the approximant, then send its input approximation error to zero. Therefore the left side of (13) has limsup as \(\delta\downarrow0\) tending to zero with \(L\) for every fixed Hilbert input.

The result on compact strictly postcritical time targets also holds from a fixed earlier source. Choose a fixed strictly postcritical intermediate time earlier than the target compact set where the shifted solution from that source converges strongly to its real limit. Such times exist by the almost-every-target strong boundary theorem. Exact shifted composition identifies \(u_\delta(t)\) with the shifted evolution of \(u_\delta\) at that intermediate time. Replacing this intermediate input by its fixed real strong limit gives vanishing time-integrated \(v_\delta\) difference by (1). Apply the already proved tightness to that fixed input. This argument needs no uniform action estimate across the first principal transition.

In the mode-resolved radial theorem, each finite outgoing mode measure and spatial end measure has its explicit positive exponential radial profile. The tightness just proved now implies that no mass remains in diverging transverse indices, so the sum of the mode time dissipation marginals over both ends equals the full time measure on every compact strictly postcritical interior:
\[
 \sum_{n\ge0,\sigma=\pm1}d\mu_{n,\sigma}=d\mu .
\]
This follows by bounding the omitted transverse norm by (13) and then by density from (1). The same estimate eliminates the static high-index obstruction when applied to the actual shifted trajectory with fixed initial data. The separate channel limits may still depend on a subsequence, and the outgoing boundary distributions satisfy the earlier lower bound \(\sum |B_{o,n,\sigma}|^2/g_o\,dt\le d\mu\). Equality of each boundary intensity with its channel time marginal requires longitudinal phase and trace saturation. Strong continuity at every target and the full real composition identity remain separate questions.

## Replay

The companion script uses the SHA-256-pinned actual two-standing coefficient producer and the frozen and moving channel scripts. At the representative reading \(X=0.02746\), take the analytic clock's unit scale and affine scalar addition zero at that reading, which is permitted by its choice of additive constant. It forms the full Weyl polynomial, expands it around the actual outgoing slope at high precision, and solves the implicit energy curve and co-rotating ODE (2) numerically. Four cases use \(x_0=\pm10^5\), \(e_0=\pm2\cdot10^{-8}\), and \(z_0=(2,-1)\cdot10^{-4}\). The logarithmic transverse frequency is approximately \(59.2492301209\). The scattering action converges on the finite logarithmic integration interval, and restarting at \(s=0.4\) and integrating to the same terminal radius reproduces it with relative errors below \(8\cdot10^{-12}\) in these cases. The resulting changes of the local action agree with the negative expression from its conserved \(\mathcal I\) and \(e=e_0 e^{-4s}\), within the checked tolerance.

The script also samples the exact quartic characteristic sphere in its amplitude chart at the same reading, solving its transverse magnitude from the positive root of its quadratic equation in that magnitude squared. It checks (6) with \(c=26>C_0=25\), using the earlier negative-matrix and derivative bounds, in 408 samples across the two-root interval and the transverse circle. These are numerical finite tests of the actual frozen scattering and coefficient formula. Uniformity, smoothness, the global extension, and the quantum estimate (12) are established by the written proof.

Run the script with the mpmath, NumPy and SciPy dependencies. In the laboratory layout its default source paths are valid. In a scratch layout use the three named paths --two, --channels, and --moving.
