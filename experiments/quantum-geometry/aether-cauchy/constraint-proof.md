# Propagation of the sourced tetrad constraints

At the parameters of the two-mode matter fixture, the constraint-added Sarbach tetrad equations and the first-order doublet equations propagate their constraints near the Minkowski frame. The result applies to local evolution of sufficiently regular data satisfying the sourced constraints on a common initial hypersurface, with the coordinate and triad gauges of the tetrad reduction fixed. The argument uses Sarbach, Barausse and Preciado-López, Eqs. (26)–(49) and (78)–(80), and the curvature decomposition of Bardeen, Sarbach and Buchman, Appendix B. We apply the latter decomposition about the æther leg, which can be tilted relative to the slice. [Einstein–æther tetrad reduction](https://arxiv.org/abs/1902.05130) · [Tetrad Cartan and Bianchi identities](https://arxiv.org/abs/1101.5479) · [Lab issue #1564](https://github.com/the-omega-institute/trureturing-experiments/issues/1564)

## The sourced reduction

Use signature $(-+++)$ and $u=e_0$. Let $\nabla$ denote the evolved metric-compatible connection, with connection one-form $\Gamma$, torsion $\mathcal T$, and curvature $R^\alpha{}_{\beta\mu\nu}$. Take $\epsilon_{123}=1$ and $D_\alpha=e_\alpha$ when acting on a frame component. Extend the physical field equations off the constraint surface by using $\nabla$ in place of the Levi-Civita derivative. Write $T$ for the full symmetric stress on the right of the Einstein equation, including the æther multiplier. Write $\mathcal A$ for the æther residual in Sarbach Eq. (48), and $\mathcal F$ for the scalar Euler residual in the same action units. Choose the multiplier so that $\mathcal A_0=0$.

Let $Z_\alpha=e_\alpha\Phi$ on the scalar constraint surface. With $8\pi G_{\ae}$ absorbed into the sources, the variations give
$$
 \mathscr L_m=\tfrac12\left(Z_0^\top Z_0-\sum_a Z_a^\top C Z_a-\Phi^\top M^2\Phi\right),\qquad
 T^m_{\alpha\beta}=\eta_{\alpha\beta}\mathscr L_m+Z_\alpha^\top C Z_\beta,\qquad
 \mathcal A^m_\alpha=Z_0^\top(I-C)Z_\alpha.
$$
The metric variation keeps the contravariant $u$ fixed. Since $u_0=-1$, the multiplier selected by $\mathcal A_0=0$ includes $+\mathcal A^m_0$. Define
$$
 \widetilde T_{\alpha\beta}
 =T_{\alpha\beta}-u_\alpha\mathcal A_\beta-\mathcal A_\alpha u_\beta .
$$
In the æther frame $\widetilde T_{0a}=T_{0a}+\mathcal A_a$. The derivative part of Sarbach Eq. (6) in this component is
$$
 -D_0 J^0{}_a+\tfrac12 D_b(J^a{}_b-J^b{}_a)
 =-D_\alpha J^\alpha{}_a+\tfrac12 D_b(J^a{}_b+J^b{}_a).
$$
Thus the modification implements the elimination in their Eq. (35), including the sourced term. The matter terms in the resulting $00$, $0a$ and $ab$ components are $Z_0^\top Z_0-\mathscr L_m$, $Z_0^\top Z_a$ and $\delta_{ab}\mathscr L_m+Z_a^\top C Z_b$, respectively. The $\mathcal A^m_a$ term also enters the æther evolution. These terms are algebraic in the first-order variables.

Regard $Z$ as a coordinate covector for each scalar. Use $u(\Phi)=Z(u)$ and $\iota_u dZ=0$ together with the scalar flux-divergence equation. Its divergence can use $\nabla$ since the difference from the Levi-Civita divergence is algebraic in torsion. The scalar curl equations in the frame are $\nabla_0Z_a-\nabla_aZ_0=0$ because the tetrad equations impose $\iota_u\mathcal T=0$. For $W=Z-d\Phi$, Cartan's formula gives $\mathcal L_u W=0$. Thus exact scalar gradients propagate, and the reduced scalar divergence gives $\mathcal F=0$ for the off-constraint extension used below.

## Curvature projections

In the chosen frame set
$$
 \overline R^\alpha{}_{\beta\mu\nu}=R^\alpha{}_{\beta\mu\nu}
             -\Gamma^\alpha{}_{\beta\gamma}\mathcal T^\gamma{}_{\mu\nu},
 \qquad X=\overline R-S(\widetilde T),
$$
where
$$
 S(T)_{\alpha\beta\gamma\delta}
 =\tfrac12(\eta_{\alpha\gamma}T_{\beta\delta}
           -\eta_{\alpha\delta}T_{\beta\gamma}
           -\eta_{\beta\gamma}T_{\alpha\delta}
           +\eta_{\beta\delta}T_{\alpha\gamma})
 -\tfrac13(\eta_{\alpha\gamma}\eta_{\beta\delta}
           -\eta_{\alpha\delta}\eta_{\beta\gamma})\operatorname{tr}_\eta T.
$$
The subtraction in $\overline R$ replaces the actual frame commutator in $R$ by the commutator predicted by the connection. This gives the curvature expressions in the independent frame variables. The Schouten lift $S(T)$ has all algebraic curvature symmetries and Einstein contraction $T$.

Use the four double-two-form blocks
$$
 X_{0a0b}=E_{ab},\qquad X_{0aij}=\epsilon_{ijb}B_{ab},\qquad
 X_{ij0b}=\epsilon_{ija}H_{ab},\qquad
 X_{ijkl}=-\epsilon_{ija}D_{ab}\epsilon_{bkl}.
$$
Define the evolution residuals $\mu=E-D$ and $\nu=B-H$ and the curvature constraints
$$
 m=-\operatorname{tr}D,\qquad p_a=\epsilon_{abc}B_{bc},
 \qquad q_a=\epsilon_{abc}D_{bc},\qquad z=-\operatorname{tr}B.
$$
These are Sarbach's Hamiltonian, momentum, rotation-divergence and connection constraints (40)–(43), in the order $m,p,z,q$, with $z$ twice the rotation-divergence residual. In particular, with $c=c_2$, the derivative terms are
$$
 \begin{aligned}
 m&=\epsilon_{abc} D_aN_{bc}-\Delta D_a a_a+\text{terms without derivatives},\\
 p_b&=D_a K_{ba}-(1+c)D_b\operatorname{tr}K+\text{terms without derivatives},\\
 q_b&=D_a N_{ba}-D_b\operatorname{tr}N+\text{terms without derivatives},\\
 z&=\epsilon_{abc}D_a K_{bc}+\text{terms without derivatives}.
 \end{aligned}
$$
The Schouten contributions are $-\widetilde T_{00}$ and $-\widetilde T_{0a}$ in $m,p_a$ and zero in $q,z$. The geometric derivatives in $\mu_{ab}$ are $-D_0K_{ba}+D_b a_a+\epsilon_{bcd}D_cN_{da}$. Those in $\nu_{ab}$ are $-D_0N_{ba}-\epsilon_{bcd}D_cK_{da}-D_b\omega_a$. The respective source corrections are $+\widetilde T_{ab}-\delta_{ab}(\widetilde T_{00}+\operatorname{tr}_{\rm sp}\widetilde T)/2$ and $-\epsilon_{abc}\widetilde T_{0c}$. This gives the placements and signs in Eqs. (32)–(33). The curvature projections specify the full lower-order terms.

Set the exact sourced evolution to
$$
 \iota_u\mathcal T=0,\qquad
 \nu=0,\qquad
 \mu_{ab}=-\tfrac12\Delta\sigma\,\delta_{ab}m,\qquad
 \mathcal A_a=-c_1p_a .
$$
Temporal torsion gives Eqs. (38)–(39) with prescribed coordinate and triad gauges. The $\mu$ equation adds $+\Delta\sigma\,m\,\delta_{ab}/(2+3c)$ to the solved $K$ evolution, since the unrearranged trace factor is $1+3c/2$. The æther addition uses $c_3=-c_1$ to eliminate $D_a K_{ba}$ with the momentum constraint, giving Eq. (80). The additions use the sourced $m$ and $p$.

If $m,p,q,z$ vanish, then $D,B$ are symmetric and traceless, $E=D$ and $H=B$. These are the algebraic Weyl conditions. Thus the algebraic curvature symmetry defect of $R$ is linear in $m,p,q,z,\mathcal T$ for solutions of the chosen evolution.

## Noether identity for the evolved connection

With the Levi-Civita connection, diffeomorphism invariance gives, upon imposing the multiplier equation,
$$
 \nabla_\mu(-G^\mu{}_\nu+T^\mu{}_\nu-u^\mu\mathcal A_\nu)
  =\mathcal A_\mu\nabla_\nu u^\mu+\mathcal F_A\partial_\nu\Phi^A .
$$
Use $\delta g_{\mu\nu}=2\nabla_{(\mu}\xi_{\nu)}$, $\delta u^\mu=[\xi,u]^\mu$, and $\delta\Phi^A=\xi^\mu\partial_\mu\Phi^A$ in the action and integrate by parts. With unit Einstein coefficient, the variations in $u,\Phi$ appear with twice the Euler residuals $\mathcal A,\mathcal F$ in this normalization.

The part of $T^\mu{}_\nu-u^\mu\mathcal A_\nu$ with derivatives of $J$ is $\nabla_\alpha L^{\alpha\mu}{}_\nu$ up to algebraic terms, where
$$
 L^{\alpha\mu}{}_\nu
 =\tfrac12[(J^{\alpha\mu}-J^{\mu\alpha})u_\nu
           +(J^\mu{}_\nu+J_\nu{}^\mu)u^\alpha
           -(J^\alpha{}_\nu+J_\nu{}^\alpha)u^\mu].
$$
The multiplier cancels from this current. Antisymmetry of $L$ in $\alpha,\mu$ gives $\nabla_\mu\nabla_\alpha L^{\alpha\mu}{}_\nu=[\nabla_\mu,\nabla_\alpha]L^{\alpha\mu}{}_\nu/2$, with the derivative indices treated covariantly before contraction. For a metric-compatible connection the commutator is a curvature action plus $-\mathcal T^\rho{}_{\mu\alpha}\nabla_\rho L^{\alpha\mu}{}_\nu$. The remaining current depends algebraically on $u,U=\nabla u,\Phi,Z$. Its divergence uses only $\nabla U,\nabla Z$ in addition to those variables.

At each point compare to a formal Levi-Civita jet with the same metric, $u,U,\Phi,Z$, the same symmetric covariant derivatives $\nabla_{(\mu}U_{\alpha)}{}^\beta$ and $\nabla_{(\mu}Z_{\alpha)}$, and algebraic Riemann curvature $\widehat R$. Choose $\widehat R=S(\widetilde T)$ plus the Weyl projection of $X$. Then $R-\widehat R$ is a linear combination of the constraints and torsion. A metric jet realizing $\widehat R$ can be prescribed by its quadratic coefficient in normal coordinates. The symmetric second covariant derivatives of the scalar and vector can be assigned by their quadratic Taylor coefficients. For the vector the unit norm fixes the parallel component by $u_\beta\nabla_{(\mu}U_{\alpha)}{}^\beta=-U_{(\mu}{}^\beta U_{\alpha)\beta}$, already satisfied by metric compatibility. Skew covariant derivatives in the evolved connection obey
$$
 \begin{aligned}
 \nabla_\mu U_\alpha{}^\beta-\nabla_\alpha U_\mu{}^\beta
 &=R^\beta{}_{\gamma\mu\alpha}u^\gamma-\mathcal T^\rho{}_{\mu\alpha}U_\rho{}^\beta,\\
 \nabla_\mu Z_\alpha-\nabla_\alpha Z_\mu&=-\mathcal T^\rho{}_{\mu\alpha}Z_\rho .
 \end{aligned}
$$
Thus the source identity at the comparison jet differs from the evolved expression by terms linear in the constraints with coefficients depending on the solution and its first derivatives. The commutator reduction avoids second derivatives of $U$ and differentiated torsion. The same comparison applies to the residuals on the right of the identity. On the reduced solution $\mathcal F=0$ and $\mathcal A$ is algebraic in $p$. Using $\widetilde T^\mu{}_\nu=T^\mu{}_\nu-u^\mu\mathcal A_\nu-\mathcal A^\mu u_\nu$ gives
$$
 \nabla_\mu\widetilde T^\mu{}_\nu
 =-u_\nu\nabla_\mu\mathcal A^\mu+\text{homogeneous terms without constraint derivatives}.
$$

## The subsidiary system

The first Cartan Bianchi identity expresses $\nabla_{[\mu}\mathcal T^\alpha{}_{\nu\rho]}$ in terms of $R^\alpha{}_{[\mu\nu\rho]}$ and terms quadratic in torsion. Since $\iota_u\mathcal T=0$, the $(0,a,b)$ components give $D_0\mathcal T^\alpha{}_{ab}$ as a linear combination of the constraints without constraint derivatives. The second Cartan Bianchi identity gives the cyclic derivative of $R$ as $R$ times torsion. For $\overline R$, differentiating $\Gamma(\mathcal T)$ adds $\nabla\Gamma$ times torsion and $\Gamma$ times a cyclic derivative of torsion. Substitute the first Bianchi identity in the latter term. The cyclic curvature is linear in the constraints and torsion because $\widehat R$ satisfies the algebraic Bianchi identity. This gives the homogeneous cyclic derivative of $\overline R$ and accounts for the cancellation in Appendix B, Eqs. (B7)–(B8).

For a double-two-form $Y$, its mixed Einstein contraction is
$$
 \mathcal E(Y)^\alpha{}_\beta
 =\eta^{\alpha\mu}Y^\gamma{}_{\mu\gamma\beta}
   -\tfrac12\delta^\alpha{}_\beta\eta^{\rho\mu}Y^\gamma{}_{\mu\gamma\rho}.
$$
Write $\mathord{*}Y$ for the left dual with $\epsilon_{0123}=1$. The two contractions of the cyclic derivative give the divergences of $\mathcal E(\overline R)$ and $\mathcal E(\mathord{*}\overline R)$ as terms homogeneous in the constraints without their derivatives. These are the contractions in Eqs. (B12)–(B13) before imposing any conservation of stress. Since $\mathcal E(S(\widetilde T))=\widetilde T$ and $\mathcal E(\mathord{*}S(\widetilde T))=0$, the two divergences for $X$ are $u_\nu\nabla_\mu\mathcal A^\mu$ plus homogeneous terms, and homogeneous terms alone, respectively.

With the prescribed $\mu,\nu$, the mixed contractions are
$$
 \begin{array}{c|cccc}
 &0,\ 0&0,\ b&a,\ 0&a,\ b\\ \hline
 \mathcal E(X)&-m&-p_b&-p_a&-\epsilon_{abc}q_c-(1+\Delta\sigma)m\,\delta_{ab}\\
 \mathcal E(\mathord{*}X)&-z&q_b&q_a&-\epsilon_{abc}p_c-z\,\delta_{ab}.
 \end{array}
$$
Using $\mathcal A_0=0$ and $\mathcal A_a=-c_1p_a$ gives the principal subsidiary equations
$$
 \begin{aligned}
 D_0 m&=-(1+c_1)\operatorname{div} p,\\
 D_0 p&=\operatorname{curl}q-(1+\Delta\sigma)\operatorname{grad}m,\\
 D_0 q&=-\operatorname{curl}p+\operatorname{grad}z,\\
 D_0 z&=\operatorname{div}q .
 \end{aligned}
$$
The unshown terms are linear in $m,p,q,z,\mathcal T$, with solution-dependent coefficients and no constraint derivatives. The time transport equations for $\mathcal T^\alpha{}_{ab}$ have the same lower-order property. The subsidiary symmetrizer has weights $(1+\Delta\sigma)/(1+c_1),1,1,1$ on $m,p,q,z$ and any positive Euclidean weight on the spatial torsion components. At the fixture parameters and $\sigma=2/9$, the weight of $m$ is $8/9$ and the longitudinal $m,p$ speed is $\sqrt{(1+\Delta\sigma)(1+c_1)}=5/(3\sqrt 2)$. A time conormal sufficiently close to the æther covector is positive for the subsidiary and the block evolution. The linear symmetric-hyperbolic energy estimate forces zero initial residuals to stay zero locally.

## Initial constraints and scope

Let \(i\) be the inclusion of the initial slice. In both formulations impose \(i^*Z=d_\Sigma\Phi\) for each species, with \(Z(u)\) supplied independently. The evolution equation for \(\Phi\) gives \(\iota_u W=0\). Since \(u\) is transverse and the initial pullback of \(W\) is zero, \(W=0\) on the initial slice. The transport equation \(\mathcal L_uW=0\) then gives \(Z=d\Phi\) throughout the local evolution, as used in the formal-jet comparison.

One may supply compatible tetrad data and impose $m,p,q,z$ and spatial torsion on the initial slice, evaluating frame time derivatives by the reduction. Equivalently, for small tilt one may impose zero pullback of torsion and the four coordinate conditions
$$
 (dt)_\mu(-G^\mu{}_\nu+T^\mu{}_\nu-u^\mu\mathcal A_\nu)=0 .
$$
The Einstein term is determined by hypersurface Gauss–Codazzi. The derivative part of the source current reduces to the divergence of $(dt)_\mu L^{\alpha\mu}{}_\nu$, since the Hessian of $t$ is symmetric in the Levi-Civita connection. This vector in the index $\alpha$ is tangent to the slice. The other source-current terms are algebraic in the first-order variables. Hence these are initial conditions once the initial frame, connection, scalar gradients and prescribed gauges are specified.

To check equivalence, temporal torsion and zero pullback of torsion imply $\mathcal T=0$ on the slice. The tangential first Bianchi identity then gives zero pullback of $R^\alpha{}_\beta\wedge\theta^\beta$. At zero tilt its four components are nonzero constant multiples of $q_1,q_2,q_3,z$, by the block formulas and the cyclic symmetry of $S$.

The coordinate current can be evaluated with the evolved connection in its time-conormal component on that slice. For the source contribution this follows from the tangential divergence above. For the Einstein term, use an orthonormal frame adapted to the slice normal. The Einstein contraction with the time conormal uses only curvature with the last pair tangent to the slice, even for a double-two-form without pair exchange symmetry. The contorsion vanishes along the slice, so the evolved and Levi-Civita curvatures agree on this tangential pair. Also $\overline R=R$ there. The coordinate conditions are therefore the four components of $(dt)_\mu[-\mathcal E(X)^\mu{}_\nu+\mathcal A^\mu u_\nu]$. At zero tilt these are nonzero constant multiples of $m,p_1,p_2,p_3$. For a general tilt put \(w_a=(dt)_a/(dt)_0\) in the æther frame. In a frame adapted to the initial normal the tangential curvature condition is the time-conormal contraction of \(\mathcal E(\mathord{*}X)\). Using the two contraction rows in the æther frame then gives
$$
 m+(1+c_1)w\cdot p=0,\quad p+(1+\Delta\sigma)wm-w\times q=0,\qquad
 z-w\cdot q=0,\quad q-zw+w\times p=0 .
$$
Splitting along and across \(w\) yields the determinant
\((1-|w|^2)^3[1-(1+c_1)(1+\Delta\sigma)|w|^2]\) up to ordering sign. In particular the two initial formulations are equivalent when the initial normal is positive for the joint evolution and subsidiary system.

The symmetric-hyperbolic existence theorem and the homogeneous subsidiary system therefore give a local solution of the full equations for sufficiently regular, supplied constraint-satisfying data in the fixed gauge. Conversely, a full solution in this gauge satisfies the reduction and inherits fixed-gauge uniqueness. Solving the initial constraints globally and determining the sharp physical domain of dependence are separate problems. The reduction and subsidiary cones may extend beyond the metric null cone.
