# Second moments and longitudinal derivative control for coupled outgoing radiation

On a compact interval within the actual two-standing-mode strictly postcritical neighborhood, the outgoing transverse action of the previous construction gives an estimate for the second moment in the transverse oscillator number and for the second derivative in the outgoing longitudinal momentum. The proof also gives an integrated first derivative in the longitudinal dilation coordinate, with no complex-shift factor. These estimates hold for fixed inputs in the total-occupation graph domain. The full quartic, cubic and lower Weyl terms enter the calculation.

## Definitions and claim

Write \(Z=(U,x,\xi)\), \(U=(q_1,\xi_1)\), \(x=q_2,\xi=\xi_2\). Use the physical quadratures of the actual analytic positive-drift clock, and write \(a(t,Z)\) for the full real Weyl polynomial, \(A=a^w\). In the strict postcritical region of the first principal transition, let \(y_o\) be the simple outgoing pure second-mode root of the quartic \(p=a_4\), with \(g_o=p_\xi(t,0,1,y_o)>0\). At each fixed time apply the canonical shear
\[
 \eta=\xi-y_o x,\qquad
 \zeta=(U,\eta),\qquad
 S=1+|\zeta|^2,\qquad R=(1+x^2+S)^{1/2}.
\]
The time derivative of a physical symbol is always taken at fixed original \(Z\), even when its value is expressed in the shear chart. Put \(T=x\eta\), and \(W=1+N_1+N_2\), the physical oscillator weight. The operator \(S^w\) is the transverse quadratic oscillator plus the square of \(D_x-y_o x\) and one. \(T^w\) is the symmetric outgoing longitudinal dilation \((x(D_x-y_o x)+(D_x-y_o x)x)/2\). The shear is implemented by multiplication by the unitary quadratic phase, so these are positive quadratic form and symmetric differential expressions on the natural oscillator scales.

The lower-shift generator is \(C_\delta-i\delta D_\delta\), where \(C_\delta-A\) is an order-four polynomial symbol of size \(O(\delta^2)\) and the real polynomial \(D_\delta\) has uniformly positive quartic principal part. The variational trajectory \(u_\delta(t)=U_\delta(t,s)\psi\) satisfies the contractive norm estimate
\[
 v_\delta=\sqrt\delta W u_\delta,\qquad
 \sup_{t\ge s}\|u_\delta(t)\|\le\|\psi\|,\qquad
 \int_s^b\|v_\delta\|^2dt\le C\|\psi\|^2 .
 \tag{1}
\]
The previously constructed global positive action \(J\) is an order-two Shubin symbol with \(\partial_tJ+\{J,a\}\le CJ\). It is elliptic of order two away from a small outgoing cone and is, inside a smaller high-phase outgoing cone,
\[
 J=C_*+\lambda(\mathcal I+\mathcal I^2/x^2+x^2 e^2),\qquad
 e=a/x^4,\qquad \lambda>0.
 \tag{2}
\]
Here \(\mathcal I\) is the exact full frozen outgoing scattering action, comparable to \(|U|^2\), and \(\{\mathcal I,a\}=0\). The local implicit chart has \(a=x^4P(t,U/x,\xi/x,1/x)\), \(P_y>c>0\), and
\[
 \{ \mathcal I+\mathcal I^2/x^2+x^2 e^2,a\}
          =-2P_y\mathcal I^2-6P_y x^4 e^2 .
 \tag{3}
\]
The positive constant \(C_*\) may be increased throughout. This preserves the previous upper derivative inequality.

We prove on a compact strictly postcritical interval \(I\), for fixed \(s\le b\) in \(I\) and every \(\psi\in D(W)\),
\[
 \boxed{\displaystyle
 \sup_{s\le t\le b}\|S(t)^w u_\delta(t)\|^2+
     \int_s^b\!\left(\|S(t)^w v_\delta(t)\|^2+
                    \|T(t)^w u_\delta(t)\|^2\right)dt
       \le C_I\|W\psi\|^2 .}
 \tag{4}
\]
All sufficiently small positive shifts share the constant.

[Global transverse action estimate](https://github.com/the-omega-institute/trureturing-experiments/issues/2535) · [Mode-resolved radial law](https://github.com/the-omega-institute/trureturing-experiments/issues/2533) · [Full frozen channel polynomial](https://github.com/the-omega-institute/trureturing-experiments/issues/2510)

## The outgoing symbol metric

Use the admissible metric in the sheared canonical coordinates
\[
 h_Z(V)=V_x^2/R^2+|V_\zeta|^2/S.
\]
Its symplectic dual is \(S V_x^2+R^2 V_\eta^2+S|V_U|^2\). Its uncertainty parameter \(\lambda_h=\inf (h^\sigma/h)^{1/2}\) is \(S\), since the longitudinal factor is \(R\sqrt S\ge S\). Slow variation follows directly from \(|\Delta x|\ll R,|\Delta\zeta|\ll\sqrt S\). Temperance follows from the triangle inequalities for \(R,\sqrt S\) and their ratios, with the dual metric bounding the ordinary squared difference because \(R,S\ge1\). Positive powers, reciprocals and products of \(R,S\) are admissible weights by the same estimates. On compact time intervals these bounds are uniform in the canonical shear parameter.

Write \(S(m,h)\) for the symbol class with derivative bounds
\[
 |\partial_x^j\partial_\zeta^\alpha f|
       \le C_{j,\alpha}m R^{-j}S^{-|\alpha|/2}.
\]
The standard Weyl calculus of an admissible metric gives a product expansion whose \(k\)-th remainder has weight \(m_1m_2\lambda_h^{-k}\). The class \(S(1,h)\) has bounded Weyl action. We also use the scalar Fefferman–Phong lower bound on nonnegative real \(S(\lambda_h^2,h)=S(S^2,h)\) symbols. Its loss is a fixed bounded operator. These statements are respectively the symbolic-calculus theorem 2.3.7, the \(L^2\) boundedness theorem in section 2.5.1, and theorem 2.5.5 of [Lerner, Metrics on the Phase Space](https://webusers.imj-prg.fr/~nicolas.lerner/ch2booklerner.pdf). For example a symbol of class \(S(S,h)\) has norm on a test vector bounded by a constant times \(\|S^w u\|\). Indeed its squared Weyl norm has symbol in \(S(S^2,h)\) by composition. Subtract that symbol from a sufficiently large positive multiple of \(S^2\) and apply the scalar lower bound. The Weyl square of the fixed-time quadratic \(S\) differs from \(S^2\) by a bounded constant, and \(S^w\ge1\). Similarly a real symbol in \(S(S^2,h)\) is bounded in form by \(C\|S^w u\|^2\). These arguments avoid any assumption about the maximal real evolution domain.

The previous action \(J\) satisfies, globally,
\[
 J\asymp S,\qquad J\in S(S,h).
 \tag{5}
\]
To verify the part near the outgoing cone, recall the full scattering description
\[
 \mathcal I=x^2 i(t,U/x,e,1/x),\qquad
 i(t,z,e,\ell)\asymp |z|^2,\qquad i_t,i_e,i_\ell=O(|z|^2).
\]
The smoothness of \(i\) at the origin of all the small variables follows from the integrable co-rotating frozen ODE. Its leading quadratic in \(z\) at \(e=\ell=0\) is \(-z^T B_o z\), where \(B_o\) is the negative definite outgoing mixed quadratic matrix: the derivative of the scattering map at \(z=e=\ell=0\) is the identity in the co-rotating chart. The current actual polynomial is even in \(U\), and its cubic contains only the transverse quadratic times one longitudinal letter, by its standing-wave triad. In particular after shear there is no pure \(x^3\) term. Its pure order-four \(x^4\) term vanishes at the chosen root and its \(x^3\eta\) coefficient is \(g_o\). Hence on the exact local cone
\[
 K:=x^2 e=g_o T+K_0,\qquad
 K_0\in S(S,h).
 \tag{6}
\]
In fact each remaining monomial of \(a/x^2\) has shape \(x^{r-2}\zeta^\alpha\), \(r\le2\), \(r+|\alpha|\le4\). There \(R\asymp|x|\) and \(\sqrt S\lesssim R\), so these monomials and all their derivatives obey the \(S(S,h)\) bounds. This also proves
\[
 x e=g_o\eta+O(S/R),\quad
 J=C_*+\lambda(-U^T B_o U+g_o^2\eta^2)+
                       S(R^{-1}S^{3/2},h)
 \tag{7}
\]
on that cone. The derivative estimates in (7) follow by differentiating the smooth functions of the scaled variables in (2). The difference \(i+z^TB_o z\) vanishes to second order in \(z\) with coefficient \(O(|z|+|e|+|\ell|)\). A derivative in \(x\) at fixed \(\zeta\) brings a factor \(R^{-1}\), and a derivative in a normal variable brings at least \(R^{-1}\) except when differentiating one of the explicitly unscaled polynomial letters. These estimates give the stated weight, including all higher derivatives since \(R\ge\sqrt S\). The term \(\mathcal I^2/x^2\) has weight \(S^2/R^2\le S^{3/2}/R\). The remainder in \(x^2e^2\) follows from squaring \(x e=g_o\eta+K_0/x\). The leading terms and the implicit chart also give \(1+|U|^2+\eta^2\lesssim J\), choosing the exact cone sufficiently small and using \(K_0/x\) or directly the smooth implicit solution for \(\xi/x\). Conversely (2) and these same estimates give \(J\lesssim S\). Outside any smaller outgoing cone the global action is elliptic and \(S\asymp R^2\), so (5) is the ordinary Shubin estimate. Smooth cutoffs join these bounds.

Set \(F=J^2+C_2\) with \(C_2\) large enough that \(F^w\ge1\) and \(\langle u,F^w u\rangle\asymp\|S^w u\|^2\). Existence of this constant follows from (5), the scalar lower bound applied to \(J^2-cS^2\), and the upper form estimate just proved.

## Exact Moyal losses and the local squared action

We prove an upper form bound for \((\partial_t F)^w+i[A,F^w]\) and retain the square controlling \(T\) on the outgoing cone.

Because \(a\) is a real polynomial of degree at most four, its Weyl commutator with \(J^2\) contains exactly the Poisson bracket and the third Moyal contraction. Its sign convention is \(i[a^w,f^w]=\{f,a\}^w+\text{third term}\). At fixed time compute this contraction after the canonical shear. A monomial in \(a\) has \(x\)-degree \(r\), normal degree \(d\) with \(r+d\le4\), and \(r\le3\). If three derivatives on it involve \(k\) factors of \(\partial_x\), \(l\) factors of \(\partial_\eta\) and \(m\) transverse derivatives, \(k+l+m=3\), the complementary derivatives on \(J^2\) have \(x\)-count \(l\) and normal count \(k+m\). The product bound from (5) is
\[
 R^{r-k-l}S^{\,2+(d-3-m)/2}.
 \tag{8}
\]
If a derivative count exceeds the corresponding polynomial degree, the term is identically zero. Since \(\sqrt S\le R\), every nonzero term with \(r-k-l\le0\) has weight at most \(S\), using \(r+d\le4\). The only type left is \(r=2,d=2,m=2\), from \(x^2 B_o(U)\), with \(k=1,l=0\). The formal \(r=1,d=3,m=3\) case vanishes because the actual mixed quartic contains at most two transverse letters in terms with positive longitudinal degree. A pure \(x^4\) degree is absent at the outgoing root. In the exceptional \(x^2 B_o(U)\) contraction the derivative of \(J^2\) is \(\partial_\eta\partial_{U_j}\partial_{U_k}J^2\). By (7) its leading quadratic-square part is a fixed multiple of \(\eta\) and its remainder lies in \(S(S/R,h)\). Thus the full third term in the local cone is
\[
 c(t)T+b_0,\qquad b_0\in S(S,h)
 \tag{9}
\]
for a smooth bounded coefficient \(c(t)\), regardless of the scalar Moyal normalization. More explicitly in the Weyl normalization with \([q,D]=i\), the third commutator term is \(+\Lambda^3(a,J^2)/24\), where \(\Lambda\) is the canonical Poisson contraction with derivatives of \(a\) on the first slot. Write \(B(U)=U^T B_oU\). Its transverse second contraction with itself is \(\Lambda_U^2(B,B)=8\det B_o\). For \(J_{\rm quad}=C_*+\lambda(-B+g_o^2\eta^2)\) the contribution from \(x^2B\) is \(3\Lambda_U^2(2xB,\partial_\eta J_{\rm quad}^2)/24=-8\lambda^2 g_o^2(\det B_o)x\eta\). Thus \(c(t)=-8\lambda^2g_o^2\det B_o\), nonzero at this root. The remainder really contains a longitudinal dilation term and its bound uses (12).

Equation (3) gives the exact negative leading bracket of \(F\),
\[
 \{F,a\}=-4\lambda J P_y\mathcal I^2-12\lambda J P_y K^2.
 \tag{10}
\]
The time derivative is the sum of a symbol in \(S(S^2,h)\) and \(K\) times a symbol in \(S(S,h)\). Indeed \(e_t=a_t/x^4\) at fixed physical coordinates belongs to \(S(1,h)\), \(\mathcal I_t=x^2(i_t+i_e e_t)\in S(S,h)\), and the derivative of the term \(x^2e^2\) is \(2Ke_t\). This uses the actual compensated shear, leaving the physical time derivative intact.

We require a local form lower bound for the positive term \(QK^2\), where \(Q=J P_y\), \(Q\in S(S,h)\). Extend \(Q\) and \(K_0\) smoothly from a small high-phase outgoing cone to the whole sheared phase space, preserving these adapted classes. Outside a slightly larger local cone let the extension of \(K_0\) be zero. Preserve \(Q\asymp S\) and \(Q^w\ge1\). This last property can be arranged by increasing \(C_*\) in (2): extend \(P_y\) as \(g_o+\chi(P_y-g_o)\) for a cutoff in the small cone and large phase. All the finitely many derivative seminorms needed for its bounded Weyl action can be kept close to those of \(g_o\). Its difference from \(g_o\) is \(O(|\zeta|/R+R^{-1})\) on the cone. Choose the cone small and its inner phase cutoff large, so that the norm of its Weyl difference from \(g_o\) is less than \(g_o/2\), by ordinary bounded-symbol calculus. Then the added multiple of this positive order-zero Weyl operator absorbs the bounded lower error of the nonnegative order-two part of \(Q\). That part has lower form bound \(-C\) by the anti-Wick comparison (second derivatives of the order-two symbol are bounded). Take the extension of the order-two part comparable to \(S-1\), smoothly positive outside the cone. The resulting \(Q^w\) can also be bounded below by \(cS^w\), since the same anti-Wick comparison applies to this part minus \(c(S-1)\). The construction only changes the additive constant of the global action.

Let \(K=g_o T+K_0\) with these extensions for the following operator calculation. We use \(\#\) for Weyl product in the fixed shear chart. The exact quadratic \(T=x\eta\) has finite products with any symbol. Direct expansion gives
\[
 T\#Q\#T-T^2Q\in S(S,h).
 \tag{11}
\]
For a verification, use \(T\# T=T^2+\text{constant}\) and write the product as the symmetrized product of \(T\#T\) and \(Q\) minus one half of the double Weyl commutator with \(T\). That commutator differentiates only by the dilation field \(x\partial_x-\eta\partial_\eta\), which preserves \(S(S,h)\). The symmetrized terms of positive Moyal order involve second and fourth derivatives of \(T^2\). The second derivatives in \(x,\eta\) are multiples of \(\eta^2,x\eta,x^2\), respectively, contracted against the opposite second derivatives of \(Q\). Their weights are bounded by \(S\), using \(\eta^2\le S\), \(|x|\le R\), and the adapted derivative factors. The fourth derivative contraction is lower. This proves (11), including differentiated estimates.

The ordinary adapted calculus gives \(K_0\#Q\#K_0-K_0^2Q\in S(S,h)\). For the mixed terms write
\[
 Q\#K_0=QK_0+E+iO,\qquad
 E\in S(1,h),\qquad O\in S(S,h)
\]
with real \(E,O\), because the first correction is purely imaginary and the second remainder has weight \(S^2/\lambda_h^2=1\). Its conjugate is \(K_0\#Q\). In
\[
 T\#(Q\#K_0)+(K_0\#Q)\#T-2TQK_0
\]
the even term from \(E\) is \(T\#E+E\#T\). The commutator with \(O\) is bounded in \(S(S,h)\) by the same dilation differentiation. The second finite derivative term from \(QK_0\) has weight \(S^{3/2}/R\le S\). Consequently the mixed difference is \(T\#E+E\#T+\tilde E\) with \(\tilde E\in S(S,h)\). This proves the form estimate
\[
 (QK^2)^w\ \ge\ \tfrac12 (K^w)^* Q^w K^w
                                       -C(S^w)^2 .
 \tag{12}
\]
In detail, the mixed error pairs \(T^w u\) with the bounded \(E^w u\), and \(T^w=(K^w-K_0^w)/g_o\). Cauchy–Schwarz with an arbitrarily small coefficient of \(\|K^w u\|^2\), and the bound on \(\|K_0^w u\|\) by \(C\|S^w u\|\), absorb the error into the positive \(Q^w\ge1\) factor. All the other displayed remainder classes give form bounds by \(C\|S^w u\|^2\). This argument uses no general positive-operator inequality for anticommutators of noncommuting factors.

The term \(Q\mathcal I^2\) in (10) is nonnegative and has weight \(S^3\) on this cone. Extend \(\mathcal I\) in \(S(S,h)\) by a smooth cutoff. Its product with \(Q\) is still nonnegative. Its Weyl form is bounded below by \(-C(S^w)^2\) using anti-Wick quantization. In the fixed canonical shear variables, second Gaussian-convolution derivatives of a symbol in \(S(S^3,h)\) lie in \(S(S^2,h)\), since each phase derivative costs at least \(S^{-1/2}\). Integration against the Gaussian preserves these derivative bounds by the polynomial bounds under translations for \(R,S\). Hence the difference between Weyl and anti-Wick forms has the asserted order and the anti-Wick form is nonnegative.

For every symbol \(B\in S(S,h)\), the symmetric product of \(K\) and \(B\) differs from \(2KB\) by a symbol in \(S(1,h)\). The \(K_0\) contribution is the usual second-order remainder and the \(T\) contribution only has the exact mixed second derivative of \(B\), with weight \(\sqrt S/R\le1\). Thus any real local time term \(KB\) is bounded in form by \(\epsilon\|K^w u\|^2+C_\epsilon\|S^w u\|^2\). The same inequality applies to \(c(t)T\) in (9) by (6). Combining (9)–(12) and choosing the small coefficients yields on the extended local symbols an upper form bound by
\[
 C\|S^w u\|^2-c\|K^w u\|^2 .
 \tag{13}
\]
The local negative factor follows from \(Q^w\ge1\).

## Globalization of the form estimate

Choose smooth angular and large-phase cutoffs \(\chi_1,\chi_2\) with \(\chi_1^2+\chi_2^2=1\), \(\chi_1=1\) on the high-phase smaller outgoing cone, supported in the region of (2), and \(\chi_2=0\) on the smaller cone. One can use the cosine and sine of a smooth transition parameter. The cutoffs have order zero in the isotropic Shubin calculus, with derivatives supported where \(S\asymp R^2\) or in a bounded phase set. The extensions in the previous section can be chosen to agree with the local expressions on an open neighborhood of the support of \(\chi_1\).

For any order-six Shubin symbol \(B\), the difference between \(B^w\) and \(\sum_j\chi_j^w B^w\chi_j^w\) has order two. In its finite expansion the first Moyal terms cancel by symmetry and \(\sum\chi_j^2=1\). The second-order terms contain cutoff derivatives and are supported in the transition sets just described. Expanding at least three orders leaves a bounded remainder. This error is controlled by \(C\|S^w u\|^2\), since the explicit order-two terms are supported where \(S\asymp R^2\) or at bounded phase. These conclusions also follow for the time derivative of \(F\), which is of order four in the original fixed coordinates. If two global extensions agree on a neighborhood of the support of a cutoff, their difference sandwiched by its operator is bounded (indeed has arbitrarily low order) by the same expansion, since all its finite terms vanish. Accordingly the local bound (13) applies to \(\chi_1^w u\).

Away from the smaller outgoing cone the earlier global scalar inequality gives
\[
 \partial_t F+\{F,a\}\le C F .
\]
The third Moyal loss there is order two in the isotropic calculus. To turn the scalar inequality into a form bound on \(\chi_2^w u\), use ordinary anti-Wick comparison for the nonnegative order-six difference \(CF-\partial_t F-\{F,a\}\). The second derivatives have isotropic order four, yielding a lower error bounded by \(C\|W\chi_2^w u\|^2\). This in turn is bounded by \(C\|S^w u\|^2\), since \(W\chi_2^w\) has symbol in \(S(S,h)\). Its principal symbol has this weight on the support, and the lower product terms are bounded in the anisotropic class by the Shubin expansion. The Moyal remainder has even lower order. Finally \(\|S^w\chi_j^w u\|\le C\|S^w u\|\) by adapted calculus. Combining the two localizations gives the global estimate
\[
 \langle u,((\partial_tF)^w+i[A,F^w])u\rangle
 \le C\|S^w u\|^2-c\|K^w\chi_1^w u\|^2 .
 \tag{14}
\]
This implies control of the global \(T^w\) after time integration. Indeed on \(\chi_1^w u\), equation (6) controls it by \(K^w\chi_1^w u\) and \(C\|S^w u\|\). On \(\chi_2^w u\), \(T^w\chi_2^w\) has symbol in \(S(S,h)\) because \(T\) is a quadratic of isotropic order two and \(\chi_2\) is supported away from the pure cone. The elementary composition identity \(T^w=\sum_j T^w\chi_j^w\chi_j^w+\) a bounded remainder, or reordering the left localization factors using the exact quadratic commutators, gives
\[
 \|T^w u\|^2\le C(\|K^w\chi_1^w u\|^2+\|S^w u\|^2).
 \tag{15}
\]
These estimates are initially on Schwartz vectors and extend as forms on the fixed oscillator scales used below.

## Damping and the shifted graph estimate

The exact inverse physical weight \(W^{-1}\) has a Shubin symbol \(b_W\) of order \(-2\), real with leading \(1/w\), \(w=|Z|^2/2\). In the shear chart this gives \(b_W\in S(R^{-2},h)\). The full real damping symbol \(d_\delta\) of \(D_\delta\) belongs to \(S(R^4,h)\). Its positive principal part ensures \(b_W^2 d_\delta\ge c>0\) at high phase uniformly in the small shift. The observable \(F\) belongs to \(S(S^2,h)\). In the symmetric product
\[
 W^{-1}(D_\delta F^w+F^w D_\delta)W^{-1}
        =\operatorname{Op}^w(2 b_W^2 d_\delta F)+R_\delta^w
\]
the complete product weight is \(S^2\), the imaginary first Moyal terms cancel, and the second remainder has weight \(S^2/\lambda_h^2=1\). Thus \(R_\delta^w\) is uniformly bounded. Apply scalar Fefferman–Phong in the same metric to \(2b_W^2 d_\delta F-c_0 S^2+C_0\ge0\); the constants exist by high-phase positivity, (5), and the bounded-phase values. This gives the uniform form estimate
\[
 W^{-1}(D_\delta F^w+F^w D_\delta)W^{-1}
                 \ge c\,(S^w)^2-C.
 \tag{16}
\]
This use of the adapted calculus retains all cubic and lower polynomial terms in \(d_\delta\).

The symbol of \(C_\delta-A\) has weight \(O(\delta^2 R^4)\). Its commutator with \(F^w\) gains one uncertainty factor and, after the two inverse weights, has weight \(O(\delta^2 S)\). In particular its normalized form bound on \(W u_\delta\) is \(C\delta^2\|S^w W u_\delta\|^2\), by the adapted calculus estimates. In terms of \(v_\delta\) this is \(C\delta\|S^w v_\delta\|^2\), absorbable in (16) for sufficiently small \(\delta\).

For fixed \(\delta>0\) and input in \(D(W)\), the variational solution additionally satisfies
\[
 u_\delta\in L^2([s,b];D(W^2))\cap C([s,b];D(W)),
 \qquad u_\delta'\in L^2([s,b];\mathcal H).
 \tag{17}
\]
To prove this, apply the \(W^2\) moment at finite total-occupation cutoff. It commutes with the cutoff so its exact form derivative involves the commutator with \(C_\delta\) of order six and the damping anticommutator with the full \(D_\delta\) of order eight. Uniform ellipticity of its full principal product gives a lower bound \(c\|W^2 u\|^2-C\|W^{3/2}u\|^2\) for the damping form, by anti-Wick positivity and the order-six conversion remainder. The commutator costs \(C\|W^{3/2}u\|^2\). The oscillator interpolation \(\|W^{3/2}u\|^2\le\epsilon\|W^2u\|^2+C_\epsilon\|Wu\|^2\) absorbs these terms at fixed positive shift, yielding cutoff-uniform bounds in \(L^\infty D(W)\cap L^2D(W^2)\). The polynomial action then bounds the derivatives in \(L^2\mathcal H\). Weak compactness and the known uniqueness of the variational limit give these bounds for \(u_\delta\). The Hilbert-scale continuity theorem, applied with pivot \(D(W)\) (equivalently to \(Wu_\delta\) in the \(D(W)\)-dual scale), gives its continuous graph trace and (17).

Now apply the product rule for \(E(t)=\langle u_\delta,F^w u_\delta\rangle\). It follows by finite projections converging in the norms (17), because \(F^w,(\partial_tF)^w\) have isotropic order four and map \(D(W^2)\) to \(\mathcal H\). Equations (14) and (16), together with the small shifted commutator absorption, give
\[
 E'(t)+c\|K^w\chi_1^w u_\delta\|^2
                 +c\|S^w v_\delta\|^2
              \le C E(t)+C\|v_\delta\|^2 .
\]
Use \(E(t)\asymp\|S^w u_\delta(t)\|^2\), \(E(s)\le C\|W\psi\|^2\), (1), and Gronwall. Including (15) proves (4).

## Consequences and scope

For dense fixed initial vectors in \(D(W)\), the transverse occupation and outgoing momentum error have uniformly bounded second moments in the rescaled dissipation norm. In particular the estimate controls \(\int \| (1+N_1)v_\delta\|^2dt\) and \(\int\|\eta^2 v_\delta\|^2dt\) since their symbols belong to \(S(S,h)\). The fixed real weak limit has the corresponding bounds for \(u\) in the first term of (4) by strong convergence at almost every target and lower semicontinuity. The integrated bound for \(T^w u\) follows by weak compactness of \(T^w u_\delta\) in the time Hilbert space and identification against compact-time Schwartz tests. The argument at this point uses neither a common time-dependent real self-adjoint graph domain nor strong convergence at every target.

Under the outgoing chirp and half-density change \(x=\sigma\ell^{-1/2}\) from either spatial end, the dilation expression \(T^w\) becomes a first-order \(\ell\partial_\ell\) expression with a fixed constant shift. Thus the last bound in (4) controls the compactified longitudinal first derivative in \(L^2_{t,\ell}\) with weight \(\ell\), on each end. A further unitary channel phase \(x^{i\nu_n(t)}\) for each fixed transverse index only adds a bounded scalar shift to this derivative on a compact strict interval. This improves the weaker weighted derivative from the first occupation moment estimate. The longitudinal phase overlap needed for equality of the moving boundary trace intensity and the corresponding channel dissipation measure also involves temporal regularity at the compactified endpoint. Estimate (4) supplies additional spatial bounds for that question. It does not by itself prove the trace equality or the full all-time real composition identity.

## Replay

The Python replay uses the pinned two-standing coefficient producer and the frozen and moving channel scripts. At the strict representative reading \(X=0.02746\) it builds the full Weyl polynomial in the fixed canonical chart and shears at the actual outgoing root. It checks the absence of a pure longitudinal cubic and the coefficient \(g_o\) of \(x^3\eta\). It then forms \(J_{\rm quad}=1-B(U)+g_o^2\eta^2\) and computes every cubic Moyal contraction of the full polynomial against \(J_{\rm quad}^2\) by finite monomial Weyl products. The only remaining term with a positive power of \(x\) is \(x\eta\), with coefficient \(-4.847113938075738\cdot10^{-12}\), equal to \(-8g_o^2\det B_o\).

For an additional exact polynomial check of (11)–(12), take the leading quadratic \(K_0\) from the \(x^2\) row of the sheared \(a\), and the model \(Q=g_o J_{\rm quad}\). The direct products verify that the pure dilation sandwich error and the \(K_0\)-only sandwich error have degree at most two. The mixed error after subtracting the two Weyl products with the real second correction has the same degree bound, with no positive power of \(x\). The real second correction in this fixture is approximately \(3.737845007631785\cdot10^{-9}\), a nonzero constant. The identities use 85-digit arithmetic and a tolerance \(10^{-65}\). The full variable-coefficient estimates are given above by the adapted calculus.

Run the script with Python and mpmath. Its default paths match the sibling directories in the laboratory. For a separate scratch layout pass the source scripts with --two, --channels and --moving.
