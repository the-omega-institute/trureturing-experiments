# A longitudinal Hardy dilation estimate for the coupled radiation generator

The second-moment estimate for the actual two-standing-mode radiation polynomial controls the transverse oscillator and the unscaled longitudinal momentum after the outgoing quadratic phase. Here we add the longitudinal dilation itself to the rescaled dissipation norm, uniformly in the lower common complex shift. The argument uses the moving root energy correction and an exact operator Hardy identity. It yields an \(H^1\) radial bound for the outgoing demodulated dissipation amplitudes on each compact radial annulus.

## Setting and result

Use a compact interval \(I\) in the earlier strictly postcritical neighborhood of the first transition. The real generator \(A(t)=a(t,Z)^w\) includes the actual free oscillator, cubic and quartic Wick terms and their lower Weyl terms, in the analytic positive-drift time. In the physical canonical chart \(Z=(U,x,\xi)\), put
\[
 \eta=\xi-y_o(t)x,\quad
 \zeta=(U,\eta),\quad S=1+|\zeta|^2,\quad
 R=(1+x^2+S)^{1/2},\quad T=x\eta .
\]
The outgoing homogeneous root has \(g=g_o=p_\xi(t,0,1,y_o)>0\), \(d=d_o=p_t(t,0,1,y_o)>0\), with \(p=a_4\). Hence \(y_o'=-d/g\). The operator \(T^w\) is the symmetric dilation formed from \(x,D_x-y_o x\). All phase-space time derivatives below hold the original physical quadratures fixed. The metric \(h=dx^2/R^2+|d\zeta|^2/S\) from the second-moment proof is admissible with uncertainty parameter \(S\). Write \(S(m,h)\) for its symbol classes, and \(W=1+N_1+N_2\) for the physical elliptic oscillator weight.

For fixed source \(s\in I\), let \(u_\delta(t)=U_\delta(t,s)\psi\) be the variational lower-shift path with generator \(C_\delta-i\delta D_\delta\), and \(v_\delta=\sqrt\delta W u_\delta\). We use the established bounds
\[
 D_\delta\ge cW^2,\quad C_\delta-A=O_{\Gamma^4}(\delta^2)^w,\quad
 \sup_t\|u_\delta(t)\|\le\|\psi\|,\quad
 \int_s^b\|v_\delta\|^2dt\le C\|\psi\|^2 .
 \tag{1}
\]
Here \(b\ge s\) belongs to \(I\), and \(\Gamma^m\) denotes the isotropic global Shubin order. The positive damping bound follows from the analytic positive drift and the analytic expansion \(D_\delta=A'+O_{\Gamma^4}(\delta^2)^w\). For \(\psi\in D(W)\) and fixed \(\delta>0\), the graph regularity from the finite \(W^2\) moment gives \(u_\delta\in L^2D(W^2)\cap C D(W)\), \(u_\delta'\in L^2\mathcal H\). We claim uniformly for sufficiently small shifts
\[
 \boxed{\displaystyle
 \sup_{t\in[s,b]}\big(\|S^w u_\delta(t)\|^2+\|T^w u_\delta(t)\|^2\big)
 +\int_s^b\big(\|S^w v_\delta\|^2+\|T^w v_\delta\|^2\big)dt
 \le C_I\|W\psi\|^2 .}
 \tag{2}
\]
We also derive an integrated Hardy derivative of the unshifted \(u_\delta\) localized at the outgoing cone.

[Global transverse action](https://github.com/the-omega-institute/trureturing-experiments/issues/2535) · [Full frozen polynomial](https://github.com/the-omega-institute/trureturing-experiments/issues/2510) · [Moving channels](https://github.com/the-omega-institute/trureturing-experiments/issues/2516)

## Moving energy correction

In the exact local scattering cone the earlier action has the form
\[
 J=C_*+\lambda(\mathcal I+\mathcal I^2/x^2+x^2 e^2),
 \qquad e=a/x^4,\qquad P_y=a_\xi/x^3>c>0 .
\]
Its frozen bracket is \(-2\lambda P_y\mathcal I^2-6\lambda P_y x^4e^2\), since the scattering action is invariant under the full frozen Hamiltonian and \(\dot x=x^3P_y\). It satisfies \(J\asymp S\), \(J\in S(S,h)\) globally, and the upper derivative inequality \(\partial_t J+\{J,a\}\le CJ\). The exact expressions hold on an open high-phase outgoing cone. We may enlarge \(C_*\).

Define
\[
 K_f=a/x^2,\qquad k_*=\frac{d}{2g}=-\frac{y_o'}2,\qquad
 K_d=K_f-k_* .
\]
In the local cone, the actual root shear gives
\[
 K_f=gT+K_0,\qquad K_0\in S(S,h).
\]
Indeed the pure \(x^4\) coefficient vanishes, the \(x^3\eta\) coefficient is \(g\), and the pure longitudinal cubic \(x^3\) is absent. Every other monomial of \(a/x^2\) has type \(x^{r-2}\zeta^\alpha\) with \(r\le2,\ r+|\alpha|\le4\). This gives the displayed weight after differentiation. The moving derivative of \(K_d\), denoted by \(\mathcal D K_d=\partial_t K_d+\{K_d,a\}\), is exactly
\[
 \mathcal D K_d
 =-2P_y x^2 K_d
    +x^2(a_t/x^4-2k_*P_y)-k_*' .
 \tag{3}
\]
The correction vanishes at leading homogeneous order on the pure outgoing ray because \(d-2k_*g=0\). The normalized polynomials in the bracket are even in \(U/x\), smooth in \(1/x\), and have no pure longitudinal cubic contribution proportional to \(1/x\). Taylor expansion in \(U/x,\eta/x,1/x\) therefore gives
\[
 x^2(a_t/x^4-2k_*P_y)-k_*'=c_1(t)T+E_1,\qquad
 E_1\in S(S,h).
 \tag{4}
\]
The linear term in \(\eta/x\) produces \(c_1T\), and all quadratic scaled normal terms have weight \(S\). These are uniform symbol estimates, not just estimates of values, by differentiation of the polynomial and the scaled smooth functions in this cone.

We localize \(K_d\) by a smooth real cutoff \(\chi\) supported inside the exact high-phase outgoing cone and identically one near both outgoing pure directions at sufficiently high phase. Its large-phase angular transition lies inside a smaller nested cone where the exact local action still holds. The transition stays a fixed angular distance from the pure outgoing directions. One can choose it using the normalized local action \(\mathcal I/x^2+e^2\asymp |U/x|^2+e^2\), with two fixed positive transition levels, and a fixed large-phase cutoff. All quantities are smooth in time with uniform Shubin symbol bounds. Put \(K_c=\chi K_d\), extended as zero outside. This is a real order-two Shubin symbol. Its moving symbol derivative obeys
\[
 \mathcal D K_c=-2M K_c+c_1\chi T+\chi E_1+(\mathcal D\chi)K_d,\qquad
 M=x^2 P_y
 \tag{5}
\]
on the support, with the last term supported at the transition and possibly in a bounded phase set.

Choose a real global extension \(L\) of \(x\sqrt{P_y}\) on a neighborhood of the support of \(\chi\). It can be chosen with
\[
 L=\sqrt g\,x+L_0,\qquad L_0\in S(\sqrt S,h),\qquad M=L^2.
 \tag{6}
\]
For the local estimate in (6), \(P_y-g\) vanishes at the pure outgoing ray and is a smooth function of the scaled variables, so \(x(\sqrt{P_y}-\sqrt g)=O(\sqrt S)\) with the stated derivative bounds. Extend this difference by a smooth cutoff in a slightly larger exact high-phase cone and set it to zero farther out. Since \(x\sqrt{P_y}\) is real, positivity of the square is automatic for the exact Weyl operator \(L^w\). The global symbol belongs to \(\Gamma^1\), and \(M=L^2\in\Gamma^2\). We use these extensions in (5).

## Transition margin from the squared transverse action

We record explicitly the margin available in the previous second-moment form estimate for \(F=J^2+C_2\). With a fixed large \(C_2\), \(F^w\ge1\) and its energy is equivalent to \(\|S^w u\|^2\). Inside the exact outgoing cone
\[
 \{F,a\}=-4\lambda J P_y\mathcal I^2-12\lambda J P_y K_f^2 .
 \tag{7}
\]
The time derivative is the sum of a term of adapted weight \(S^2\) and \(K_f\) times a term of weight \(S\). The earlier commutator proof turns the \(J P_y K_f^2\) term into a positive operator square \( (K_f^w)^*(J P_y)^w K_f^w\) modulo an error bounded by \(C(S^w)^2\). This leaves a fixed positive fraction of that square in the upper derivative bound, since \( (J P_y)^w\ge c S^w\) after enlarging \(C_*\) on the local extension. The other negative term can be dropped with the same order-\(S^2\) form error by nonnegative anti-Wick comparison. The exceptional mixed third Moyal contraction in this local bound is \(c(t)T\); it is absorbed in the positive square by \(K_f=gT+K_0\). These are precisely the estimates of the preceding second-moment proof.

The angular transition of \(\chi\) has a stronger margin. There the exact local variables satisfy \(\mathcal I^2+K_f^2\gtrsim R^4\), \(J\gtrsim R^2\), \(P_y\ge c\). This follows from the fixed positive lower bound of \(|U/x|^2+e^2\) at the transition. Hence (7), together with the order-four time term, gives
\[
 \partial_t F+\{F,a\}\le -c_0 R^6+C R^4
 \tag{8}
\]
on an angular neighborhood of the high-phase transition. We can retain this as an order-six operator margin. For detail choose a smooth squared partition of unity \(\chi_p^2+\chi_r^2+\chi_f^2=1\). The transition cutoff \(\chi_r\) equals one on a neighborhood of the entire high-phase derivative support of \(\chi\), is supported in the region of (8), and stays away from the outgoing pure ray. The pure cutoff \(\chi_p\) is supported in the exact local region, equals one near the pure rays at high phase, and is supported where \(\chi=1\) at high phase. The remaining cutoff \(\chi_f\) is supported away from the pure ray and where \(\chi=0\) at high phase. At their bounded-phase transitions extra compact symbols are harmless. To construct this partition take an angular smooth transition parameter whose sine is \(\chi_r\), equal to one around the derivative support. Multiply its cosine by complementary pure and far angular cutoffs, changing the latter inside the region where that cosine is zero. This gives the stated supports and squared identity. The whole construction is within the nested cone choices already made.

For any real isotropic order-six symbol, replacing its Weyl form by its three sandwich forms with this partition costs an order-two expression. Its finite leading remainder involves cutoff derivatives, supported where \(S\asymp R^2\) or at bounded phase, and the remainder after the second contraction is bounded. Thus its error is at most \(C\|S^w u\|^2\). On the transition use (8) and ordinary anti-Wick positivity for the nonnegative order-six symbol obtained by adding \(-\partial_t F-\{F,a\}\), \(C R^4\) and subtracting a sufficiently small positive multiple of the physical \(w^3\), \(w=|Z|^2/2\), on the region. Extend it nonnegatively and smoothly outside using an auxiliary cutoff equal to one on the transition support. Any extension difference sandwiched by \(\chi_r^w\) is of arbitrarily low order, by the Weyl expansion. The order-six anti-Wick conversion loses order four, controlled by \(C\|W\chi_r^w u\|^2\le C\|S^w u\|^2\). The \(w^3\) term gives the strictly negative \(-c\|W^{3/2}\chi_r^w u\|^2\), again up to that error. The Moyal third contraction is of isotropic order two and has the same allowable error. On the pure region retain the local squared-action estimate above. On the far region use the global upper inequality \(\partial_t F+\{F,a\}\le CF\), with the same isotropic order-four positive-symbol comparison, since \(\chi_f\) is supported away from the ray. Consequently
\[
 \begin{split}
 \langle u,((\partial_tF)^w+i[A,F^w])u\rangle
 \le C\|S^w u\|^2
   -c\|W^{3/2}\chi_r^w u\|^2
   -c\|(S^w)^{1/2}K_f^w\chi_p^w u\|^2 .
 \end{split}
 \tag{9}
\]
Here \(K_f^w\) is the local extension \(g T^w+K_0^w\). Bounded-phase discrepancies in the cutoffs only alter the first term. The margin in (9) will pay for derivatives of \(\chi\). It comes from the actual negative scattering action bracket even though its extension need not have strict negativity on other directions.

## A longitudinal Hardy identity at the operator level

For the next calculation write \(K=K_c^w\), \(L=L^w\) as symmetric operators on Schwartz functions, with the same letters for their Weyl actions. The commutator satisfies
\[
 [K,L]=-ig L+E,\qquad E\in \operatorname{Op}^w S(\sqrt S,h),\qquad E^*=-E .
 \tag{10}
\]
In the region where \(\chi=1\), use \(K=g T^w+(K_0-k_*)^w\), \(L=\sqrt g\,x+L_0^w\). The exact \([T^w,x]=-ix\) gives the displayed leading term. Commutation of \(T\) with \(L_0\) is the exact quadratic dilation differentiation \(x\partial_x-\eta\partial_\eta\), preserving weight \(\sqrt S\). The commutator of \(K_0\) with \(x\) differentiates it in \(\eta\), also of weight \(\sqrt S\). The commutator of \(K_0,L_0\) has adapted weight \(S\sqrt S/\lambda_h=\sqrt S\). These give (10) locally. Away from that region at high phase \(S\asymp R^2\), so the entire remainder, of isotropic order one, is in the same adapted class there. The low-phase terms are bounded. One can combine these local calculations by a finite isotropic expansion of each Weyl product, whose sufficiently deep residual is bounded in the indicated adapted class. This proves the global class statement, including the terms from \(\chi\). Similarly
\[
 [E,L]\in\operatorname{Op}^w S(1,h).
 \tag{11}
\]
In fact \(L=\sqrt g\,x+L_0^w\) globally. The first commutator with \(x\) is the \(\eta\) derivative of the symbol of \(E\), and the second has weight \(\sqrt S\sqrt S/\lambda_h=1\). The operators with symbol of weight \(\sqrt S\) have norm bounded by \(C\|(S^w)^{1/2}u\|\). To verify that bound, form their squared Weyl norm, which has symbol in \(S(S,h)\), subtract it from \(C S\) and use the scalar Fefferman–Phong lower bound (the class is contained in \(S(S^2,h)\)). This also verifies the weighted bounds used below.

For arbitrary formally symmetric \(K,L\) and skew \(E=[K,L]+igL\) the following identity holds on the common Schwartz domain:
\[
 -\{K,\{K,L^2\}_+\}_+
     =-4 L K^2 L+2L K E-2E K L-\{K,[E,L]\}_+ ,
 \tag{12}
\]
where \(\{B,C\}_+=BC+CB\). For an algebraic verification set \(C=[K,L]\). Then
\[
 [ [K^2,L],L]=\{K,[C,L]\}_++2C^2,\qquad
 K L^2K-L K^2 L=-LKC+CKL-C^2 .
\]
Substitute these into the difference between the left side of (12) and \(-4LK^2L\), and replace \(C=-igL+E\). The terms containing only \(-igL\) cancel exactly. In the pure dilation case \(K=gT^w+\text{a commuting real scalar or transverse operator}\), \(L=\sqrt g\,x\), the identity recovers
\(\|xK u\|^2-g^2\|xu\|^2=\|Kx u\|^2\). This is the critical weighted Hardy cancellation, including the factor from the symmetric dilation \(T^w=-i(x\partial_x+1/2)\) in the sheared coordinate.

By (10)–(11), the mixed term in (12) has form \(4\operatorname{Re}\langle KLu,Eu\rangle\), bounded by \(\epsilon\|KLu\|^2+C_\epsilon\|S^w u\|^2\). The last term is bounded by \(C(\|Ku\|^2+\|u\|^2)\). We obtain the upper form estimate
\[
 -\{K,\{K,L^2\}_+\}_+\le
       -c\, L K^2 L+C(K^2+(S^w)^2).
 \tag{13}
\]
The Hardy factorization replaces the potentially uncontrolled order-two \(x^2\) Weyl correction by a positive square in the outgoing dilation variable.

To apply this identity to the symbol derivative (5), note that the third Moyal correction of the quartic \(a\) with the order-two \(K_c\) is order zero. The symmetrized Weyl product of \(M=L^2\) and \(K_c\) differs from \(2M K_c\) by order zero, since both symbols are of isotropic order two and the first correction cancels. The square of \(L^w\) differs from \((L^2)^w\) by order \(-2\). If \(B\) denotes these bounded correction terms, their form effect after pairing with \(Ku\) is bounded by \(C(\|Ku\|^2+\|u\|^2)\). For instance the anticommutator with the bounded square error has one term \(B Ku\), the other \(K B u=B Ku+[K,B]u\), and the latter commutator is bounded since \(K_c\) is order two and \(B\) is order zero or lower. These facts justify replacing \((\partial_t K_c)^w+i[A,K]\) by \(-\{L^2,K\}_++(c_1\chi T+\chi E_1)^w+((\mathcal D\chi)K_d)^w\) in its energy derivative, modulo the stated bounded errors.

The middle term in this expression has norm at most \(C(\|Ku\|+\|S^w u\|)\), since \(K_c=g\chi T+\chi(K_0-k_*)\) pointwise and the difference has adapted weight \(S\). The last term has isotropic order four with support in the transition or at bounded phase. When paired with \(Ku\), its real form symbol has order six with principal part \(2\chi K_d^2\,\mathcal D\chi\). Its explicit lower corrections are of order two, due to symmetry. They are bounded after localization by \(C\|S^w u\|^2\). The principal term is supported where \(\chi_r=1\) at high phase. Sandwiching it by \(\chi_r^w\) changes the form only by bounded-phase terms and bounded Weyl remainders, because the cutoff is one on a neighborhood of its support. Its absolute form is bounded by \(C\|W^{3/2}\chi_r^w u\|^2+C\|S^w u\|^2\). These estimates use the full transition derivative, with no assertion about its sign. Combining (13) with the exact derivative of the squared observable \(K^2\) yields
\[
 \langle u,((K^2)' + i[A,K^2])u\rangle
 \le -c\|KL u\|^2
     +C(\|Ku\|^2+\|S^w u\|^2)
     +C\|W^{3/2}\chi_r^w u\|^2 .
 \tag{14}
\]
The transition term is absorbed by (9) upon using a sufficiently small fixed multiple of (14).

## Damping normalization and uniform evolution estimate

We next bound the shifted damping of the added \(K^2\) observable directly on the physical oscillator scale. The exact identity
\[
 \{D_\delta,K^2\}_+
     =2K D_\delta K+[K,[K,D_\delta]]
\]
holds on Schwartz functions. The double commutator has isotropic order four uniformly, since \(K_c\in\Gamma^2\) and \(D_\delta\) is polynomial order four. Its form sandwiched by \(W^{-1}\) is bounded. The positive term satisfies, by (1),
\[
 \langle v,W^{-1}K D_\delta K W^{-1}v\rangle
              \ge c\|WK W^{-1}v\|^2 .
\]
Also \(WK W^{-1}-K=[W,K]W^{-1}\) is bounded (the isotropic commutator has order two and the inverse weight order minus two). Therefore
\[
 W^{-1}\{D_\delta,K^2\}_+W^{-1}\ge c K^2-C .
 \tag{15}
\]
The shifted real-generator error is controlled by the same square. Indeed
\(i[C_\delta-A,K^2]=\{K,i[C_\delta-A,K]\}_+\)
with the commutator \(i[C_\delta-A,K]\) of isotropic order four and symbol size \(O(\delta^2)\). Its form on \(u_\delta\) has absolute bound
\[
 C\delta^2\|W K u_\delta\|\|W u_\delta\|
 \le C\delta(\|K v_\delta\|+\|v_\delta\|)\|v_\delta\|.
\]
This is absorbed in (15) for small shifts, up to the already uniformly integrable \(\|v_\delta\|^2\). The previous \(F=J^2+C_2\) damping estimate uses the adapted metric: the full \(W^{-1}\{D_\delta,F^w\}_+W^{-1}\) product has weight \(S^2\), the imaginary first Weyl terms cancel and the second remainder is bounded. Its principal symbol dominates \(c S^2-C\), so the scalar Fefferman–Phong lower bound gives \(c(S^w)^2-C\). Its real-shift correction has form at most \(C\delta\|S^w v_\delta\|^2\). Both estimates remain valid under the modified partition that produced (9), because the observable \(F\) itself has not changed.

Consider the positive energy
\[
 \mathcal E_\delta(t)
   =\langle u_\delta,F^w u_\delta\rangle+\epsilon\|K u_\delta\|^2
               \asymp\|S^w u_\delta\|^2+\|K u_\delta\|^2 .
\]
Here \(\epsilon>0\) is fixed sufficiently small to absorb the positive transition term of (14) against (9). On smooth vectors this expression has the product rule for the lower-shift generator. For the variational solution with input in \(D(W)\) it follows by projection and the strong graph norms \(u_\delta\in L^2D(W^2)\cap CD(W)\), \(u_\delta'\in L^2\mathcal H\) at each fixed positive shift. Both \(F^w\) and \(K^2\), including their time derivatives, have isotropic order four. Their action on \(D(W^2)\) is bounded into \(\mathcal H\), which justifies passage of the finite projections in the product rule. Combining (9), (14), (15) and the preceding shifted error estimates gives for almost every time
\[
 \begin{split}
 \mathcal E_\delta'(t)&+c\big(\|S^w v_\delta\|^2+\|K v_\delta\|^2+
       \|K L u_\delta\|^2+\|W^{3/2}\chi_r^w u_\delta\|^2\\
  &\hspace{50mm}+\|(S^w)^{1/2}K_f^w\chi_p^w u_\delta\|^2\big)
 \le C\mathcal E_\delta(t)+C\|v_\delta\|^2 .
 \end{split}
 \tag{16}
\]
All constants in this inequality are independent of the small shift. The initial energy is bounded by \(C\|W\psi\|^2\). Gronwall and (1) bound its supremum and every time-integrated nonnegative term in (16).

The symbol identity
\[
 gT=K_c-\chi(K_0-k_*)+g(1-\chi)T
\]
shows \(\|T^w u\|\le C(\|Ku\|+\|S^w u\|)\). The middle difference has adapted weight \(S\), and the last product is supported at high phase away from the pure outgoing directions, where \(S\asymp R^2\), or at bounded phase. Applying this inequality to both \(u_\delta\) and \(v_\delta\) proves (2).

One can also replace \(KL\) in (16) by \(Kx\). To see this, \(L_0^w\) has norm relative to \((S^w)^{1/2}\), and \([K,L_0^w]\) has adapted weight \(\sqrt S\) by the same local quadratic and far-order argument as (10). Thus
\(\|K L_0^w u\|\le C\|(S^w)^{1/2}Ku\|+C\|(S^w)^{1/2}u\|\).
The weighted \(K\) norm is controlled in the time integral by (16). Split by the squared partition of unity. On the pure cutoff \(K=K_f^w-k_*\) up to bounded-phase and low-order localization errors, so the last square in (16) applies. On the transition \(K\) has order two and \(S^w\le C W\) in form, giving the norm bound \(C\|W^{3/2}\chi_r^w u\|\). On the far cutoff \(K_c\) is zero at high phase and the remaining action has arbitrarily low order or bounded-phase support. Commuting the partition factors in this decomposition costs at most \(C\|S^w u\|\), since their commutators with \(K\) have isotropic order zero and the cutoffs are bounded in the \((S^w)^{1/2}\) form norm by the adapted estimates. Using \(L=\sqrt g\,x+L_0^w\), with \(g\) bounded away from zero, proves the extra bound
\[
 \int_s^b \|K x u_\delta\|^2 dt\le C_I\|W\psi\|^2 .
 \tag{17}
\]

## Radial longitudinal coherence

Fix an end \(\sigma=\pm1\) and set \(r=\delta x^2>0\), \(x=\sigma\sqrt{r/\delta}\). Apply the outgoing quadratic shear to the longitudinal wave and use its unitary half-density,
\[
 b_{\delta,\sigma}(t,r,U_{\rm pos})
   = (2\sqrt{\delta r})^{-1/2}
         e^{-iy_o(t)x^2/2}\,v_\delta(t,x,U_{\rm pos}) .
\]
The squared norm in \(dr\) equals the squared spatial norm on the selected physical end. The symmetric \(T^w\) conjugates to the exact radial generator
\[
 -i(2r\partial_r+1)
\]
on the half-density, because \(x\partial_x=2r\partial_r\) and the Jacobian contributes half a unit in the derivative along \(x\partial_x\). Equation (2) therefore bounds
\[
 \int_s^b\int_{r_1}^{r_2}\|\partial_r b_{\delta,\sigma}(t,r)\|_{\mathcal H_\perp}^2
            \,dr\,dt\le C_{I,r_1,r_2}\|W\psi\|^2 ,
      \qquad 0<r_1<r_2<\infty .
 \tag{18}
\]
This applies simultaneously to both ends. The uniform \(S^w v_\delta\) moment also controls the transverse oscillator graph norm. Projecting onto any fixed transverse outgoing mode and multiplying by its logarithmic phase \((r/\delta)^{-i\nu_n(t)/2}\) preserves the radial estimate, since this unitary phase has bounded \(r\)-logarithmic derivative on the compact strict interval for fixed index. Thus each fixed-mode demodulated outgoing amplitude has a uniform longitudinal \(H^1\) estimate on each compact radial subinterval. This improves the weaker \(\sqrt\delta\)-weighted radial derivative estimate from the unscaled momentum moment.

The fixed real weak trajectory inherits the \(u\)-moment estimates for these inputs by strong almost-every-target boundary convergence and weak graph compactness. The radial \(H^1\) estimate concerns the shifted dissipation amplitudes themselves. It supplies a spatial compactness component of the still-needed temporal phase compactness for full boundary trace saturation. The estimates above are obtained in the positive-shift variational scale, without a hypothesis of differentiability in a moving real maximal operator domain.

## Replay

The companion script uses SHA-256-pinned actual physical polynomial sources, including the Laurent physical-symbol producer, and the finite Weyl products of the second-moment experiment. At the representative point \(X=0.02746\), the analytic time scale is set to one. The derivative retains the fixed-quadrature Laurent derivative and the positive-drift discount. It gives \(k_*=127.9060171641911\). In \(a_t-2k_* x a_\xi\), the pure \(x^4\) term cancels, the pure \(x^3\) term is absent, and the remaining \(x^3\eta\) coefficient is approximately \(5.595490113695823\). This checks the moving energy correction before division by \(x^2\).

It also checks the exact operator identity (12) by finite Weyl multiplication for the actual leading quadratic \(K_d\) and the leading linear expansion of \(L=x\sqrt{P_y}\). In that leading polynomial model the Hardy correction \(E\) itself vanishes at 60-digit tolerance. An independent noncommuting Hermitian two-by-two matrix fixture checks both extra terms in (12) for nonzero \(E\) and \([E,L]\). Finally the pure dilation fixture gives the exact cancellation with no remaining uncontrolled position-square term. All calculations use 85-decimal arithmetic. The uniform bounds for the full variable-coefficient observables and the radial estimate follow from the written form argument.

Run the script with Python and mpmath. In a separate scratch layout pass the source scripts with --two, --channels, --moving, --critical, and --second. The Laurent producer also requires NumPy and SciPy. The defaults use the sibling directory names in the laboratory repository.
