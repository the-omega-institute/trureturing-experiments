# Weighted null-stress bound for charged four-torus compactifications

A closed smooth four-torus with static internal warping cannot support positive external Einstein curvature under the mixed null energy condition in eight-dimensional two-derivative Einstein gravity. If the external Einstein constant is zero, the warp is constant, the internal metric is flat, and the total stress saturates all mixed null directions. A nonzero internal gauge curvature with positive fixed-path Wilson kinetic weights therefore excludes both signs \(K\ge 0\) if the other sources obey the mixed condition. A weighted Hodge identity gives the amount of compensating stress required in the first-zero rank-five model of Chapter 39.

## Null contraction and one-form identity

Use mostly-plus signature and the curvature convention in which the round sphere has positive Ricci tensor. Let \(q=g_4+\bar g\), \(G=e^{2A(y)}q\), \(\operatorname{Ric}(g_4)=3K g_4\), and \(X=T^4\) smooth, connected and closed. Here \(K\) is the normalized Einstein constant of \(g_4\). It is the sectional curvature when \(g_4\) is maximally symmetric. Write
\[
\operatorname{Ric}_G-\tfrac12 R_GG+\Lambda_8G=\kappa_8T,\qquad
\kappa_8>0,\qquad T_{\mu\nu}=t\, (g_4)_{\mu\nu},\qquad T_{\mu i}=0 .
\]
For any \(v\in T_yX\) and \(|U|_{g_4}^2=-1\), \(N_v=|v|_{\bar g}U+v\) is null for both metrics. Its stress is \(S(v,v)\), where \(S=T_{\mathrm{int}}-t\bar g\). This extends the unit-vector contraction to a quadratic form, including \(v=0\). Every mixed null direction has this form up to a choice of timelike orientation and \(U\). Pure external null directions have zero stress. The conformal Ricci formula on \(N_v\) gives
\[
\operatorname{Ric}_q(N_v,N_v)-6\operatorname{Hess}_q A(N_v,N_v)+6(dA(N_v))^2=\kappa_8 S(v,v).
\]
The terms proportional to \(q\) or \(G\), including the bare \(\Lambda_8\), vanish. The external term is \(-3K|v|_{\bar g}^2\). Hence, for \(f=-6A\),
\[
\operatorname{Ric}^{-2}_f
:=\operatorname{Ric}_{\bar g}+\operatorname{Hess}_{\bar g}f+\tfrac16 df\otimes df
=3K\bar g+\kappa_8 S .
\tag{1}
\]

Let \(d\mu=e^{-f}d\mathrm{vol}_{\bar g}\). The adjoint of \(d\) for this measure is \(\delta_f=\delta+\iota_{\nabla f}\). The positive elliptic operator \(d\delta_f+\delta_f d\) has one smooth harmonic representative per real first cohomology class. Equivalently one can minimize the weighted norm of a closed representative over exact corrections and solve the scalar weighted elliptic equation on functions of mean zero. Thus the harmonic space on \(T^4\) has dimension four. For a harmonic one-form \(\eta\), put \(Y=\eta^{\sharp_{\bar g}}\). Then \(d\eta=0\), \(\operatorname{tr}\nabla\eta=df(Y)\), and the weighted Weitzenböck identity, integrated over \(X\), is
\[
0=\int_X \left(|\nabla\eta|^2+
    (\operatorname{Ric}_{\bar g}+\operatorname{Hess}_{\bar g} f)(Y,Y)\right)d\mu .
\]
Indeed \(d\iota_{\nabla f}+\iota_{\nabla f}d=\mathcal L_{\nabla f}\), which adds the drift \(\nabla_{\nabla f}\) to the rough Laplacian and the Hessian to its curvature term on one-forms. The drift gives the weighted adjoint in the integral. By (1) and the trace decomposition in dimension four,
\[
\begin{split}
0&=3K I_\eta+\kappa_8 J_\eta+D_\eta,\\
I_\eta&=\int_X|\eta|_{\bar g}^2d\mu,\qquad J_\eta=\int_X S(Y,Y)d\mu,\\
D_\eta&=\int_X\left(\left|\nabla\eta-\tfrac14df(Y)\bar g\right|^2
                    +\tfrac1{12}df(Y)^2\right)d\mu .
\end{split}
\tag{2}
\]
The coefficient is \(1/4-1/6=1/12\). The \(K>0\) obstruction already applies on any closed internal four-manifold with \(b_1>0\). At \(K=0\) under \(S\ge0\), every harmonic \(\eta\) is parallel and annihilates \(\nabla f\). Evaluation is injective at each point on parallel forms by connectedness. The four forms furnish a parallel coframe on \(T^4\), so \(\bar g\) is flat and \(f\) constant. Equation (1) then gives \(S=0\) as a tensor. Any strictly positive mixed null contraction anywhere, together with everywhere nonnegative mixed contractions, excludes \(K\ge0\).

## Numerical threshold and units

For a positive target \(\Lambda_{\mathrm{cos}}=3K\), equation (2) gives, for **every** nonzero weighted harmonic one-form,
\[
-\frac{J_\eta}{I_\eta}
=\frac{\Lambda_{\mathrm{cos}}}{\kappa_8}+\frac{D_\eta}{\kappa_8 I_\eta}.
\tag{3}
\]
The lower bound \(\Lambda_{\mathrm{cos}}/\kappa_8\) on the negative mean is necessary for every harmonic direction. A nonconstant warp makes the bound strict for at least one nonzero class, since \(D_\eta=0\) for all four classes would give a parallel coframe orthogonal to \(df\). If \(S=S_++S_{\mathrm{rem}}\), the required negative mean for \(S_{\mathrm{rem}}\) increases by \(J_{\eta,+}/I_\eta\) for each \(\eta\). These are exact signed averages. In the unrestricted geometric stress class the constant term is sharp. On unwarped flat \(T^4\) with prescribed \(K>0\), take the stress furnished by the Einstein tensor and bare term. It is conserved by the Bianchi identity, \(S=-(3K/\kappa_8)\bar g\), and every \(D_\eta\) vanishes.

An eight-dimensional physical null normalization uses \(e^{-A}(U+Y/|Y|_{\bar g})\) wherever \(Y\ne0\). If its contraction is \(n_\eta\), then \(J_\eta=\int_X e^{2A}|\eta|_{\bar g}^2 n_\eta\,d\mu\), with zero contribution where \(\eta=0\). In this convention the negative average with that weight is \((\Lambda_{\mathrm{cos}} I_\eta+D_\eta)/(\kappa_8\int_X e^{2A}|\eta|_{\bar g}^2d\mu)\).

The coefficient of \(R(g_4)/2\) from the classical Einstein action is \(1/\kappa_4=\mu(X)/\kappa_8\). In this external frame the reduced Planck mass satisfies \(M_4^2=1/\kappa_4\), and curvature expressed as an Einstein vacuum density gives \(\rho_{\mathrm{eff}}/M_4^4=\kappa_4\Lambda_{\mathrm{cos}}\). Under the constant redistribution \(g_4,\bar g\mapsto c^2g_4,c^2\bar g\), \(A\mapsto A-\log c\), the full eight-metric is fixed. The covariant \(S\) is invariant and \(\eta\) still represents the same harmonic class. The measure scales by \(c^{-2}\), \(I_\eta\) by \(c^{-4}\), and \(J_\eta,D_\eta\) by \(c^{-6}\). Thus both sides of (3) scale as \(c^{-2}\). The expression for the physical null normalization and the bound multiplied by \(\kappa_4\kappa_8\) are invariant. A positive \(\Lambda_8\) alone imposes no positive lower bound of type (3). For instance a constant scalar at a stationary value \(V=-\Lambda_8/\kappa_8\) supports a Ricci-flat unwarped product. A change of the sign or profile of a metric-independent potential affects the full Einstein equations and leaves \(S\) invariant at fixed metric and fields.

## Scalar and gauge matter

A scalar sigma model with positive target metric gives \(T(N,N)=h_{ab}\,d\phi^a(N)d\phi^b(N)\) plus other sectors. Every smooth metric-independent scalar potential, including one that varies over \(X\) and changes sign, contributes a multiple of \(G\) to \(T\). An internal \(p\)-form with kinetic Lagrangian \(-Z|F_p|^2/2\), \(Z>0\), contributes \(Z|\iota_vF_p|_{G_{\mathrm{int}}}^2\) in the mixed contraction, using the form norm with the \(1/p!\) factor. For \(p\ge1\), smooth nonzero flux somewhere gives strict positivity in some direction. A zero-form term contributes only isotropic stress. General matter enters (2) through \(S\), so its applicability can be tested directly from the full stress.

Use Hermitian curvature \(F=i\,\operatorname{curv}(\nabla)\) and the convention \(-\operatorname{tr}(B[A_{\rm gauge}]F_{MN}F^{MN})/(2g_8^2)\) for the Lorentzian gauge Lagrangian. Positivity of \(B\) gives, for purely internal \(F\),
\[
S_B(v,v)=\frac{2}{g_8^2}\sum_j
        \operatorname{tr}\left(B\,F(v,E_j)^\dagger F(v,E_j)\right),
\]
where the \(E_j\) are orthonormal for \(G_{\mathrm{int}}\). This uses the Hilbert stress at fixed connection, fixed bundle metric and **fixed marked, metric-independent paths** for the Wilson operators at each base point. Parallel transport along those paths stays fixed under all metric variations, including internal traceless shear. The formula uses the full variation of the inverse metrics and volume. If the paths, weights or markers depend on the metric, positivity of \(B\) alone does not determine the additional shear stress or its mixed null sign. A stress from dynamical markers or other sectors must enter \(S\). Positivity of the gauge part holds independently of self-duality and of the connection equation, and nonzero Chern charge guarantees nonzero curvature somewhere.

The published first-actual-zero rank-five construction fixes \(q_2=\int_{T^4}\mathrm{ch}_2=3\), the internal marking, and the Wilson kinetic operator \(B=17I+C^2\). The actual zero supplies flat twists in this construction and leaves the curvature charge in place. Its integer winding was selected within a finite search with a mass target. Deriving that winding and the charge dynamically remains part of the shared-action problem. Equation (2) applies to a static smooth Lorentzian completion with this positive internal gauge term and everywhere NEC additional matter. Its scope includes the published non-self-dual split flux family. [First-zero certificate and its selection procedure](https://github.com/the-omega-institute/trureturing-experiments/blob/4a06a5461c643fb0557e5f4aa141149394644e1c/experiments/ch39-omega-research/replay/ch39-first-zero-traceless-flat-completion.md)

At the original unwarped physical metric \(L^2G_0\), \(G_0=I-J/5\) on the period-one torus, the fluxes in the original order are \(u,v,w,u,-u\) in units of \(2\pi\). Their squared form norms in \(G_0\) are \(3,15,18,3,3\) and the five weights are \(66,26,17,66,66\). The four-dimensional internal Maxwell stress cancels, while the eight-dimensional external stress is \(-\rho_B G_{\rm ext}\) with
\[
\rho_B=\frac{5160\pi^2}{g_8^2 L^4}>0.
\]
All four mixed directions have \(S_B=\rho_B\bar g\) in this frame. If this marked geometry is retained, (3) thus requires \(-J_{\eta,\mathrm{rem}}/I_\eta=\Lambda_{\mathrm{cos}}/\kappa_8+5160\pi^2/(g_8^2L^4)\) for every nonzero class. On a deformed metric the general \(J_{\eta,+}\) in (3) uses the actual harmonic representatives and the actual stress. [Rank-five action and fixed fluxes](https://github.com/the-omega-institute/trureturing-experiments/blob/4a06a5461c643fb0557e5f4aa141149394644e1c/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md#经典作用与适用范围) · [Metric variation with the marked paths held fixed](https://github.com/the-omega-institute/trureturing-experiments/blob/4a06a5461c643fb0557e5f4aa141149394644e1c/experiments/ch39-omega-research/replay/ch39-native-plaquette-finite-wilson-flavor-kinetic.md)

For comparison, the ordinary \(B=I\), pure self-dual Einstein–Yang–Mills result uses the gauge equation and its local stress cancellation to get constant warp, an Einstein internal metric, flatness via Gauss–Bonnet, and the stronger equalities \(K=-\kappa_8\rho/3\) and \(\Lambda_8=-2\kappa_8\rho\) in physical product units. The dilaton result assumes a fixed flat physical internal metric, a self-dual gauge field and positive scalar-dependent coupling of the indicated monotone or exponential types. It uses the scalar and gauge relations to obtain constant scalar, constant warp and its matching conditions on the value and slope of the potential. In an external scalar trace route, the bare term and a potential \(V(y)\) contribute \(+(\Lambda_8+\kappa_8V(y))/3\) to the isotropic trace-reversed coefficient. Its arbitrary sign defeats a sign estimate based on that term. Equation (2) follows from the whole mixed quadratic form and the nonzero \(H^1\) alone. Solving the remaining Einstein and matter equations when \(K<0\) is a separate existence problem. [Self-dual result](https://github.com/the-omega-institute/trureturing-experiments/blob/4a06a5461c643fb0557e5f4aa141149394644e1c/experiments/ch39-omega-research/replay/ch39-self-dual-torus-warp-einstein-obstruction.md) · [Dilaton result](https://github.com/the-omega-institute/trureturing-experiments/blob/4a06a5461c643fb0557e5f4aa141149394644e1c/experiments/ch39-omega-research/replay/ch39-dilaton-selfdual-native-flat-gravity.md)

## Exact warped checks

Take the flat period-\(2\pi\) torus \(\bar g\), \(w=2+\cos x_1\), \(f=\log w\) and \(e^{2A}=w^{-1/3}\). A harmonic basis is \(w\,dx_1,dx_2,dx_3,dx_4\) because \(e^{-f}w=1\) in direction 1 and the other weight derivatives vanish. Put
\[
Q=\frac{w''}{w}-\frac56\frac{(w')^2}{w^2},\qquad
H=3K+\frac{w''}{6w}-\frac{(w')^2}{3w^2}.
\]
The external Ricci factor in the product frame is \(H\) and the internal factor is \(H-3K\) times the identity plus \(Q\,dx_1^2\). Thus (1) gives \(\kappa_8 S=\operatorname{diag}(Q,0,0,0)-3K I\). For \(w\,dx_1\), the mean of \(w\) is 2 and the mean of \((w')^2/w\) is \(2-\sqrt3\), using \(\sin^2 x/(2+\cos x)=2-\cos x-3/(2+\cos x)\) and the tangent-half-angle integral. Consequently \(D_\eta/I_\eta=5(2-\sqrt3)/12\) in direction 1, and the other three basis forms have zero defect. In the geometric stress example take \(K=1/3,\kappa_8=1\) and any \(\Lambda_8\). The computed signed average is \(-1-5(2-\sqrt3)/12\) in direction 1 and \(-1\) in each transverse direction.

A scalar example with actual positive kinetic energy uses the same warp, \(\kappa_8=1\), \(K=-1\) and \(\Lambda_8=-11\) in the chosen units. Take four angular scalars \(\phi\) mapping to a target \(T^4\) with metric \(\operatorname{diag}(3+Q,3,3,3)\) and potential \(V=11+3w^{1/3}H\), with the functions evaluated at \(\phi^1\). The field is the identity on \(X\) and independent of the external coordinates. The target metric is positive since \(Q\ge-11/6\). The potential takes the values \(5/2\) at \(x_1=\pi\) and \(11-(55/6)3^{1/3}<0\) at \(x_1=0\). The trace-reversed equation \(\operatorname{Ric}_G=\phi^*h+(\Lambda_8+V)G/3\) holds on all blocks by the expressions for \(H,Q\). Stress conservation gives the scalar equations because the four internal derivatives of the map span the target tangent space. This warped solution has strictly positive mixed scalar stress and negative external curvature. The geometric example and this scalar action are chosen for checking the formulas.

The Python standard-library replay contracts the local eight-dimensional conformal connection at five exact rational jets in each curvature example. It checks the trace-reversed scalar blocks there and independently contracts all internal components of the published flux in \(G_0\). The global proofs and the one-dimensional integral are above. Run `python3 -B ch39-weighted-hodge-torus-nec.py` and compare its output with the [exact coefficient certificate](ch39-weighted-hodge-torus-nec.json). [Replay source](ch39-weighted-hodge-torus-nec.py)

## Prior results and scope in Chapter 39

The negative-dimensional Bakry–Émery equation, reduced energy condition for scalar and form matter, and the potential cancellation are established in De Luca, De Ponti, Mondino and Tomasiello, *Gravity from thermodynamics* (2023), §2, equations (8)–(14), with the opposite sign for the weight potential. Their earlier *Cheeger bounds on spin-two fields* (2021), §2, explicitly describes constant redistribution of the warp and product frame. Since in our convention \(\operatorname{Ric}^{1}_f=\operatorname{Ric}^{-2}_f+\tfrac16df\otimes df\), Wylie’s compact \(\mathrm{CD}(0,1)\) theorem for maximal \(b_1\) also implies the qualitative \(T^4\) rigidity and obstruction. Maldacena–Núñez (2001) gives earlier integrated no-go results under restrictions on supergravity sources. The result here is the elementary harmonic-form proof with an exact signed stress identity and its quantitative application to the published first-zero fixed-path kinetic action. [Negative effective dimensions](https://doi.org/10.21468/SciPostPhys.15.2.039) · [Frame scaling](https://doi.org/10.1007/JHEP12(2021)217) · [Wylie, Theorem 1.5(2)](https://doi.org/10.1090/tran/7003) · [Maldacena–Núñez](https://doi.org/10.1142/S0217751X01003935)

This is a written continuum proof for a smooth static compactification with the Einstein equation and the stated stress symmetry. The second question still requires a dynamical three-family selection and an interacting chiral lattice measure. The fourth still requires a discrete-to-Lorentzian spin-two limit, absolute Newton normalization, and a radiatively stable positive cosmological term from the same action. For this particular Einstein completion the effective stress must meet (3), including any quantum, marker or other contributions, or the proposed continuum ansatz must change. The obstruction concerns the prescribed torus completion. General discrete AF-GUT geometries, time-dependent compactifications and corrections to the two-derivative metric equation require their own analysis. The common no-fit count is \(0/4\). [Original Chapter 39 questions](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [Detailed second and fourth questions](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q2-interacting-chiral-lattice)
