# The volume-clock obstruction in the curved radiation development

At a separating cusp, the periodic conformal Einstein–Euler development constructed with the marked radiation solver has the signed flat double rarefaction as an essentially uniform small-time comparison. Its inverse material coordinate has first derivatives close to the flat comparison in essential supremum. On a fixed small material interval, every positive spacelike \(C^1\) graph with constant physical volume density has a positive lower bound on its height. In particular a family of such graphs cannot approach the exact initial slice uniformly. The conclusion holds at each fixed finite input of the marked slice in the cited development. [Curved marked development](https://github.com/the-omega-institute/trureturing-experiments/pull/2809) · [Flat volume-clock calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/2813)

## Initial traces and comparison

Use lifted conformal coordinates \((t,x)\) with the cusp at \(x=0\). Write \(G=\alpha+2\beta\), \(G_c=G(0,0)\), \(k=1/3\), \(c=\sqrt{k}\), \(a=1/(1+k)\), and \(b=c/(1+k)\). The initial traces have common proper energy density \(\rho_1>0\), signed velocities \(-v_0,+v_0\) with \(0<v_0<1\), and common specific entropy. The metric potentials are Lipschitz. The coordinate particle density \(D=e^G n\gamma\) initially equals the constant \(D_0\), with \(D_0=e^{G_c}n_1\gamma_0\) at the cusp. The conserved material coordinate satisfies \(Z_x=D/D_0\), \(Z_t=-vD/D_0\) almost everywhere and \(Z(0,x)=x\). Denote the flat Riemann comparison by bars. Use the same \(D_0\) and freeze the conformal volume factor at \(e^{G_c}\). Thus \(\bar D=e^{G_c}(\bar\rho/C_{\rm mat})^a\bar\gamma\) and \(\bar Z(0,x)=x\). The two rarefactions have constant \(C_{\rm mat}\), and \(\bar\rho\le\rho_1\), \(|\bar v|\le v_0\). Their profiles are Lipschitz functions of \(x/t\), constant outside the fan.

Below a sufficiently small coordinate box and its enlarged backward cones lie in one periodic lift. All fluid states and comparison states lie in fixed compact physical ranges. Let \(\omega(r)\) bound the essential oscillation of the initial fluid variables from the corresponding one-sided traces on \((-r,0)\) and \((0,r)\). Let \(\Omega(r)\) be the sum of their one-sided total variations in \((\log\rho,\operatorname{artanh}v,\widehat\Sigma)\), where \(\widehat\Sigma=\log\rho-(1+k)\log(D/\gamma)\). Both moduli tend to zero. Their bounds and the estimates below are at a fixed input.

## Relative entropy at the cusp

Set \(U=({\cal E},{\cal J})\) with flux \(F(U)=({\cal J},{\cal P})\) and bounded conformal source \(T\). Define
\[
 Q=\rho^a\gamma,\qquad \eta=-Q,\qquad q_\eta=v\eta,\qquad A=a\rho^{a-1}\gamma.
\]
The effective entropy inequality of the marked development reads \(\eta_t+(q_\eta)_x\le -(G_t+vG_x)\eta=\nabla\eta(U)\cdot T\). Indeed \(d{\cal E}-v\,d{\cal J}=d\rho+(1+k)\rho\,d\log\gamma\), so \(\nabla\eta=(-A,Av)\). The stress equations for the homogeneous system give \(\nabla q_\eta=\nabla\eta\,DF\). In the primitive increments \(r=d\log\rho\) and \(u=d\operatorname{artanh}v\), the Hessian quadratic form pulled back from \(U\) is
\[
 \frac{dU^\top D^2\eta\,dU}{A\rho}
     = \frac{k}{1+k}r^2+2kvru+(1+k)u^2.
\]
Its determinant is \(k(1-kv^2)>0\). The pressure flux at \(k=1/3\) is \({\cal P}=\tfrac53{\cal E}-\tfrac23\sqrt{4{\cal E}^2-3{\cal J}^2}\), with Hessian quadratic form
\[
 \frac{8({\cal J}\,d{\cal E}-{\cal E}\,d{\cal J})^2}
 {(4{\cal E}^2-3{\cal J}^2)^{3/2}}\ge0 .
\]
On the left and right fan, respectively, \(\partial_x\log\bar\rho=\mp b^{-1}\partial_x\operatorname{artanh}\bar v\), with \(\partial_x\operatorname{artanh}\bar v\ge0\). Hence \(\partial_x(\bar A\bar v)=\bar A(1\pm c\bar v)\partial_x\operatorname{artanh}\bar v\ge0\) there. Both factors are positive for \(|\bar v|<1\). The fan is continuous at its edges, and this derivative is zero on the constant pieces.

Write \(e=\eta(U\mid\bar U)\) and \(j=q_\eta(U\mid\bar U)\) for the Taylor remainders, using \(\nabla\eta(\bar U)\) to subtract the linearized flux in \(j\). Uniform convexity on the compact convex hull gives \(e\asymp |U-\bar U|^2\). On a positive-time slab the relative entropy identity and inequality give
\[
 e_t+j_x\le(\nabla\eta(U)-\nabla\eta(\bar U))\cdot T
          - \partial_x(\bar A\bar v)\,{\cal P}(U\mid\bar U)
       \le C\sqrt e.
\]
Here the homogeneous comparison solves its equations almost everywhere and has Lipschitz regularity on the slab. Testing the weak stress balance against \(\nabla\eta(\bar U)\) times a compact test is justified there by smooth approximation. The linear first flux component has zero remainder. Convexity of the second flux and the displayed fan sign give a nonpositive term even as the fan gradient grows at small time. [Relative entropy identity and rarefaction stability](https://link.springer.com/article/10.1007/s00205-022-01813-0#Sec4)

There is a cone estimate at speed one. The variables \(W_\pm=U\pm F(U)\) have first component \(\rho(1\pm kv)/(1\mp v)\) and ratio of second to first component \((v\pm k)/(1\pm kv)\). Each map is a smooth bijection of the physical region onto \(\{(X,Y):X>|Y|\}\). In these variables the derivative of \(\eta\pm q_\eta\) is \(\nabla\eta\), so the Hessian is \(D^2\eta(I\pm DF)^{-1}\). It is symmetric positive because \(D^2\eta\) symmetrizes \(DF\) and the two acoustic speeds lie strictly in \((-1,1)\). Taylor remainders in \(W_\pm\) are exactly \(e\pm j\), giving \(|j|\le e\). Integrate on a backward cone whose terminal interval has length of order \(t\) and whose lateral edges move at speed one. The lateral contribution is nonpositive. If \(Y\) is the entropy mass on a section and the maximum section length is \(\ell\), integration gives \(\sqrt{Y(t)}\le\sqrt{Y(0)}+C t\sqrt\ell\), by Cauchy–Schwarz and the integral inequality for \(\sqrt{Y+\varepsilon}\). One can first cut the cone off at positive time. The uniform boundedness of the states and their \(L^1\) initial traces give the initial mass in the limit. For the comparison this trace also follows because the fan differs from its initial step only on a shrinking interval.

In particular, for \(0<t\le R\) and \(|x_0|\le R\), take the terminal interval \((x_0-2t,x_0+2t)\). Its backward base is within \([-4R,4R]\), where the flat step differs from the data by at most \(C\omega(4R)\) almost everywhere. Consequently
\[
 \frac{1}{t}\int_{x_0-2t}^{x_0+2t}|U(t,x)-\bar U(t,x)|^2\,dx
      \le C\big[\omega(4R)^2+t^2\big].
\]
The estimate applies also outside the fan, with the same comparison. The inequalities can be evaluated on almost every time slice. Continuity of the states in local \(L^1\) also lets one use continuous time representatives in the integral estimate.

## From averaged control to the material coordinate

Use the nonnegative directed fluid wave cost of the marked Glimm scheme. Between two ordered states it sums acoustic shock strengths, subtracts a small fixed multiple of their entropy increment magnitudes, and adds that multiple of the absolute contact strength. Each shock contributes at least half its strength, each rarefaction has zero cost, and the interaction inequalities give the directed triangle inequality. In particular, costs on portions of noninteracting fans are bounded by the full fan costs. These properties follow from the finite-strength radiation estimate used in the curved development. [Wissman, Propositions 3, 4 and 8](https://www.math.ucdavis.edu/~temple/WissmanCMP.pdf)

Restrict the cost to an interval \(I\). The homogeneous update has incoming domain enlarged by the time step because all speeds have magnitude at most one. Sampling adds at most two spatial mesh spacings on each side. A source kick adds at most \(C\Delta t\) times the full-state variation on the enlarged interval, since the source increments are Lipschitz in differences on the compact range. The global variation bound from the periodic construction makes this error at most \(C\Delta t\), including metric terms. Use the *fluid* cost for this iteration. Iterating at fixed Courant ratio gives a uniform enlargement of \(I\) by at most \(\sigma t+O(\Delta x)\) on each side for fixed \(\sigma\). On the initial list, split a possible crossing pair through the two cusp traces. The pair of traces has zero fluid cost, since the exact jump solves with two rarefactions and no contact. Therefore the cost on \((-4R,4R)\) up to time \(R\) is bounded by \(C[\Omega(CR)+R+\Delta x]\) for sufficiently fine meshes. Constants can be enlarged to cover intermediate homogeneous times and the initial mesh reset.

In an ordered acoustic rarefaction, one of \(y-bq,y+bq\), with \(y=\operatorname{artanh}v\) and \(q=\log\rho\), increases and the other stays constant. Their negative variations are bounded by the directed cost, as is the total variation of \(\widehat\Sigma\). For an arbitrary jump this follows by decomposing it into its two acoustic waves and contact. Sum over ordered partitions and pass to the limit by lower semicontinuity of negative and total variation under spatial \(L^1\) convergence on almost every time slice. Both negative variations and the entropy variation on \((-4R,4R)\) are therefore at most \(C[\Omega(CR)+R]\).

To use this one-sided bound, consider either invariant \(h\) at a spatial Lebesgue point \(x\) with \(|x|\le R\). If \(h-\bar h\) is positive there, choose a point in \((x,x+\delta t)\) whose error in absolute value is at most \(C\delta^{-1/2}(\omega(4R)+t)\), using the cone estimate. The variation bound controls the possible decrease from \(x\) to the chosen point. For negative error choose the left interval and bound the possible decrease towards \(x\). The corresponding change in \(\bar h\) is at most \(C\delta\) by its profile Lipschitz bound. Taking \(\delta=(\omega(4R)+R)^{2/3}\) at sufficiently small \(R\) gives
\[
 \|v-\bar v\|_{L^\infty(B_R)}
 +\|\rho-\bar\rho\|_{L^\infty(B_R)}
 \le C\big[(\omega(CR)+R)^{2/3}+\Omega(CR)+R\big],
 \qquad B_R=\{0<t\le R,\ |x|\le R\}.
\]
All supremum norms in this estimate are essential.

The entropy variation controls differences in \(\widehat\Sigma\) but leaves its level to be identified. Fix a small terminal time \(t_*\) and test the current equation by a nonnegative smooth bump of width \(t_*\) moving at velocity \(v_0\), centered initially at \(K t_*\) with fixed sufficiently large \(K\). Its support remains in the right flat exterior for all \(0\le t\le t_*\). In that region the uniform velocity estimate is \(v=v_0+o(1)\) as the box shrinks. Time integration bounds the change of the bump-weighted particle number by \(C t_*\operatorname{ess\,sup}|v-v_0|\), since the spatial derivative of the bump has bounded \(L^1\) norm independent of its width. The initial weighted integral equals \(D_0\) times the bump integral. At terminal time it follows that the weighted average of \(D\) is \(D_0+o(1)\). In this same exterior, \(Q\) is essentially uniformly close to \(\rho_1^a\gamma_0\). The small spatial variation of \(\widehat\Sigma\) across the enlarged box and \(D=e^{-a\widehat\Sigma}Q\) pin the level of \(\widehat\Sigma\) to its common initial trace up to the same error. This works for almost every \(t_*\le R\), using the estimates on a fixed multiple of \(B_R\). That trace is constant in the entire flat comparison. Hence \(D-\bar D\) tends essentially uniformly to zero in \(B_R\), with the same type of modulus. Write \(\varepsilon(R)\to0\) for a common bound on these coefficient errors, including \(\|G-G_c\|_{L^\infty(B_R)}\).

At fixed \(x\), integrate \(Z_t-\bar Z_t=-(vD-\bar v\bar D)/D_0\) from zero. By continuity, \(|Z-\bar Z|\le Ct\varepsilon(R)\) throughout \(B_R\). Both spatial label maps have derivatives bounded above and below by positive constants, so their inverses satisfy \(|x(t,Z)-\bar x(t,Z)|\le Ct\varepsilon(CR)\) on a smaller material box. The inverse derivative pairs are \((x_t,x_Z)=(v,D_0/D)\), and similarly for the comparison. They are within \(C\varepsilon(CR)\) in essential supremum on the material box, because the flat profiles are Lipschitz in \(x/t\) and the position error is \(O(t\varepsilon(CR))\). The label change is bi-Lipschitz, which preserves the almost-everywhere statements in this comparison. Thus \(x-\bar x\) is \(C\varepsilon(CR)\)-Lipschitz there, including the initial side by continuity.

## Positive height on every small regular graph

Fix a sufficiently small interval \([-L,L]\) in the material box, and restrict to graphs \(t=f(Z)>0\) that stay in the box. The height is \(H=\sup_{[-L,L]}f\). Put \(X(Z)=x(f(Z),Z)\) and \(\bar X(Z)=\bar x(f(Z),Z)\). For each such graph, the estimate on the Lipschitz difference of the inverse coordinates gives
\[
 |X'-\bar X'|\le C\varepsilon(CR)(1+|f'|),\qquad
 \bar X'=\bar m+\bar v f',\qquad \bar m=\bar x_Z .
\]
The first inequality holds almost everywhere along the individual graph by the ordinary composition bound. The second is pointwise since the flat comparison has continuous first derivatives at positive time. The estimate uses Lipschitz functions on the graph and applies even to an individual leaf meeting a jump of the fluid variables.

Spacelikeness implies \(|f'|<|X'|\) almost everywhere. With \(|\bar v|\le v_0<1\) and bounded \(\bar m\), this bounds \(|f'|\) uniformly for small \(R\). The continuous physical metric gives the induced volume density by \(V^2=e^{2G(f,X)}(X'^2-f'^2)\). Therefore if \(V>0\) is constant and \(W=e^{-G_c}V\), then
\[
 \left| W^2-\big(\bar m^2+2\bar m\bar v f'-(1-\bar v^2)(f')^2\big)\right|
       \le C\varepsilon(CR).
\]
The reference polynomial is continuous along the graph, so this inequality holds everywhere. Its maximizer in the slope is \(\bar m\bar v/(1-\bar v^2)\) and its maximum is \((\bar m\bar\gamma)^2\ge\gamma_0^2\) since \(\bar n\le n_1\).

Choose \(1<W_*<\gamma_0\) and take the error smaller than half of both \(\gamma_0^2-W_*^2\) and \(W_*^2-1\). If \(W\le W_*\), the continuous slope minus the continuous maximizer is nowhere zero and has fixed sign. In the right reference exterior a positive sign implies \(f'\ge\gamma_0^2v_0\). In the left exterior a negative sign implies \(f'\le-\gamma_0^2v_0\). If \(W>W_*\), the right reference exterior satisfies \(W^2\le1+2v_0f'+C\varepsilon(CR)\), implying \(f'\ge(W_*^2-1)/(4v_0)\). These cases give one adverse exterior interval and a uniform positive magnitude \(a_* =\min\{\gamma_0^2v_0,(W_*^2-1)/(4v_0)\}\).

Let \(\zeta_e=c(1-v_0^2)/(1+cv_0)\) be the flat exterior edge in the material similarity variable. If \(\zeta_e H<L\), the intervals beyond \(\pm\zeta_e H\) lie in the respective reference exteriors. Integration on the adverse interval gives \(H\ge a_*(L-\zeta_e H)\). When \(\zeta_e H\ge L\) the same bound follows immediately. Thus every such graph obeys
\[
                       H\ge \frac{L a_*}{1+\zeta_e a_*}>0 .
\]
This excludes any regular homogeneous-volume foliation approaching the initial marked slice, also when the positive constant volume can vary by leaf. The flat Lipschitz family has a corner and lies outside the regularity hypothesis. Existence of exact-volume Lipschitz leaves in the curved development is a further question.

## Replay

The standard-library script pins the two source experiments. It checks the Hessian pullbacks and null stress variables with exact rational arithmetic, and exercises both exterior volume cases at \(v_0=3/5\). The spacetime and volume estimates above give the proof for the curved development.

~~~sh
python3 ch39-radiation-curved-volume-clock-obstruction.py
~~~

Use `--sources PATH` if the source experiments are outside the sibling directories.
