# Weak Higgs ground states with a dynamical determinant

Fix the smooth bundles and determinant trivialization of the fixed-determinant source, \(W\simeq A^3\oplus{\bf1}\), \(V=A^{-1}\otimes\mathbb C^3\), \(c_1(A)=e_{13}\), and \(\det V\otimes\det W\simeq{\bf1}\). Give \(T^4\) either of the source's two diagonal flat metrics of volume one, the square metric or the metric with \(12:34\) area ratio \(1:3\). The \(13\) torus \(C\) and its \(24\) complement each have area one. The two oriented orthonormal directions on \(C\) define its complex structure. Use the source's Hermitian curvature convention \(D=d-ia\) and \([D_i,D_j]=-iF_{ij}\), with \(c_1=(2\pi)^{-1}[\operatorname{tr}F]\). Write \(\eta=e_{13}\), the oriented unit physical two-form on \(C\), and \(b=3\pi\). The flavour-neutral Higgs is one section \(H\) of \(W\), with \(n=|H|^2\) and \(T=HH^\dagger-\tfrac n2 I_2\). Couplings, metric, bundle sector, and scalar parameters are fixed model inputs. [Fixed-determinant source](https://github.com/the-omega-institute/trureturing-experiments/blob/9a41f86532639d920249cb02f7defc802e7d4d64/experiments/ch39-omega-research/replay/ch39-central-weak-vortex.md)

## Constrained curvature energy

In the source's weak normalization, extend the action by the color term \((2g_c^2)^{-1}\int\sum_{i<j}\operatorname{tr}(F_{V,ij}^2)\), for \(0<g_c<\infty\). The weak coefficient is \(1/(2g^2)\), with \(g>0\). The remaining terms in this sector are \(\int(|D_WH|^2+\lambda_H(n-v^2)^2)\), with \(\lambda_H>0\) and \(v^2\ge0\). There is no mixed kinetic term besides the determinant constraint. The flavor action and metric assumptions are those of the pinned antecedent when the two actions are added. [Flavor action and metric](https://github.com/the-omega-institute/trureturing-experiments/blob/9edb59975631295c9f001a9a7f455b77d8dd8e75/experiments/ch39-omega-research/replay/ch39-three-condensate-vortex-shape.md)

Set \(f=\tfrac12\operatorname{tr}F_W\). The condition on determinant connections implies
\[
F_W=K+fI_2,\qquad F_V=J-\tfrac23f I_3,\qquad \operatorname{tr}K=\operatorname{tr}J=0.
\]
Thus the color center contributes \(\frac{2}{3g_c^2}|f|^2=\frac1{6g_c^2}|\operatorname{tr}F_W|^2\), and the total central coefficient of \(|f|^2\) is \(a=g^{-2}+2/(3g_c^2)\). Write \(h=1/a\). For any weak connection, the inverse determinant connection on \(\det V=A^{-3}\) is attainable with \(J=0\). Start with a line connection on \(A^{-1}\) and add one third of the global real one-form giving the difference between the desired determinant connection and the cube of the starting connection. Tensor the resulting line connection with the trivial flat color connection. This preserves the specified connection on the trivial product determinant, including holonomy. For a fixed holomorphic determinant line on \(C\), one may likewise choose a cube root of its inverse in \(\operatorname{Pic}^{-1}(C)\) because multiplication by three on \(\operatorname{Pic}^0(C)\) is surjective. In the symmetric magnetic background \(f=b\eta,\ K=J=H=0\), the energy is \(E_0=ab^2+\lambda_H v^4\).

The flux gives \(\int(f-b\eta,\eta)=0\). The covariant integration by parts identity on the \(13\) planes has cross term \(H^\dagger F_{W,13}H=f_{13}n+\operatorname{tr}(K_{13}T)\). Also \(\operatorname{tr}T^2=n^2/2\). If \(D_+=D_1+iD_3\) uses the physical frame, put \(\mu=2\lambda_Hv^2-b\) and \(\lambda_c=(g^2+h)/4\). The exact identity is
\[
\begin{split}
E-E_0=\int\bigg[&
a\left|f-b\eta+\tfrac h2 n\eta\right|^2
+\tfrac{1}{2g^2}|K+g^2T\eta|_{\rm tr}^2
+\tfrac{1}{2g_c^2}|J|_{\rm tr}^2\\
&+|D_+H|^2+|D_2H|^2+|D_4H|^2
-\mu n+(\lambda_H-\lambda_c)n^2\bigg].
\end{split}
\]
Here \(|K|_{\rm tr}^2=\sum_{i<j}\operatorname{tr}(K_{ij}^2)\) and likewise for \(J\). In particular the critical coupling for this full first-order completion is \(\lambda_H=\lambda_c\). With a common rank-five trace coefficient \(g_c=g\), it is \(2g^2/5\). All formulas concern fixed finite couplings. Taking \(g_c\to0\) sends \(h\to0\), whereas externally prescribing the harmonic color determinant directly imposes \(f=b\eta\) and removes its square completion. The latter recovers the fixed-determinant quartic \(g^2/4\) and its original symmetric criterion.

## First-order equations

At \(\lambda_H=\lambda_c\), let \(\tau=2\lambda_cv^2\) and \(s=2(\tau-b)/h\). Replace \(n\) by \(n-s\) in the central square above and remove the linear term. The difference between \(E\) and the resulting sum of six nonnegative squares is \(E_0-(\tau-b)^2/h\). Their simultaneous vanishing is
\[
D_+H=D_2H=D_4H=0,\qquad J=0,\qquad
K=-g^2T\eta,\qquad f=(\tau-\tfrac h2 n)\eta.
\]
On \(C\) this is \(\bar\partial_W H=0\) and
\[
F_{W,13}=\tau I_2-g^2HH^\dagger+\tfrac{g^2-h}{2}nI_2,\qquad \int_C n=s.
\]
The integrated trace makes \(s\ge0\) necessary. Equality \(s=0\) gives the irreducible projectively flat weak connection and \(H=0\), with the determinant holomorphic structure free. Each solution on \(C\) lifts by pullback to \(T^4\), with the determinant-compatible color construction above. Conversely any four-dimensional saturator restricts to such a solution on each \(C\) slice. Its vanishing mixed and transverse curvatures and covariantly constant transverse Higgs make the slices related by flat parallel transport in the transverse directions. The transverse Wilson holonomies must preserve the restricted solution. Trivial transverse holonomies suffice for all examples here.

On a first-order solution the integrated trace energy, including both gauge factors, is
\[
a\int_C |f|^2=ab^2+\frac h4\int_C(n-s)^2.
\]
The color center alone contributes \(\frac{2}{3g_c^2}\big[b^2+\frac{h^2}{4}\int_C(n-s)^2\big]\). This follows from \(f-b\eta=-\frac h2(n-s)\eta\) and the integrated flux. The curvature norm uses the orthonormal frame and the \(L^2\) integrals are over area one.

## Stability and existence

Suppose \(s>0\), and define \(\alpha=g^2s/(4\pi)\). In a holomorphic pair \((W_C,H)\) of rank two and degree three on \(C\), take \(H\ne0\) and write \(L_H\) for the saturated holomorphic image line of \(H\). It is the only saturated line containing \(H\), and \(d_H=\deg L_H\) is the degree of the zero divisor of \(H\). The strict conditions are
\[
\deg L<\tfrac32+\alpha\quad\hbox{for every holomorphic line subbundle }L,\qquad
d_H<\tfrac32-\alpha.
\]
For the necessary inequalities, if \(P_L\) is the orthogonal projection, the subbundle curvature formula subtracts the squared second fundamental form from \(\int_C\operatorname{tr}(P_L F_{W,13})\) in computing \(2\pi\deg L\). The integral of the latter is \(b+\tfrac{g^2}2s-g^2\int_C|P_LH|^2\). For \(L=L_H\) the last integral is \(s\). Equality in either bound requires a parallel orthogonal splitting. Equality in the larger bound also requires \(P_LH=0\), so \(H\) lies in the smaller summand. These conditions force \((\deg L_H,\deg(W_C/L_H))=(\tfrac32-\alpha,\tfrac32+\alpha)\) for an equality solution.

For sufficiency at arbitrary positive \(h,g^2\), apply the Lübke–Teleman correspondence for the standard \(GL_2(\mathbb C)\) action on \(\mathbb C^2\), with trivial quotient group and invariant Hermitian-matrix pairing
\[
\mathcal B(X,Y)=g^{-2}\operatorname{tr}(X_0Y_0)+h^{-1}\operatorname{tr}(X_{\rm cen}Y_{\rm cen}).
\]
Its complex bilinear extension is of Euclidean type in their Definition 2.5. The flat fiber metric is scaled so the dual quadratic moment map is \(X\mapsto H^\dagger XH\). Shift its central value by \(-\tau I_2\) under \(\mathcal B\). A linear flow \(\exp(tX)\) on the fiber has finite energy exactly when all growing components of the starting vector vanish, in which case it converges. This gives energy completeness. The Hermitian–Einstein equation under this pairing is precisely the displayed matrix equation because \(\mathcal B(g^2T+\tfrac h2 nI_2,X)=H^\dagger XH\).

For the numerical criterion, let the weights of \(X\) be \(x\le y\), with the lower line \(L\) of degree \(d\). The degree paired with \(X\), minus the shift, is
\[
2\pi\mathcal B(\operatorname{diag}(d,3-d),\operatorname{diag}(x,y))
-\mathcal B(\tau I_2,\operatorname{diag}(x,y))
=\tfrac{2\pi}{g^2}(\tfrac32-d)(y-x)-\tfrac{s}{2}(x+y).
\]
By the linear maximal weight formula, a positive eigenvalue on a nonzero component of \(H\) gives infinite weight. If \(H\) lies in \(L\), the finite cone \(x\le0,\ x\le y\) has rays \((-1,-1),(0,1)\). The first has weight \(s>0\), and the second gives \(d<\tfrac32-\alpha\). For \(H\) outside \(L\), the finite cone \(x\le y\le0\) has rays \((-1,-1),(-1,0)\), with the second giving \(d<\tfrac32+\alpha\). A scalar test is accounted for by the first ray. Meromorphic reductions on a smooth curve yield saturated line subbundles after extension. The strict inequalities make the infinitesimal stabilizer zero. In fact an endomorphism annihilating \(H\) has determinant zero and constant trace. If its trace is nonzero, it splits \(W_C\) into \(L_H\) and a complementary eigenline, violating the degree inequalities whose upper bounds sum to three. If its trace is zero, it is nilpotent and factors through a map \(W_C/L_H\to L_H\). This map vanishes because the corresponding line has degree \(2d_H-3<0\). Thus strict stability implies polystability under Definition 2.18. Theorem 4.2 gives the desired Hermitian–Einstein metric and Theorem 3.3 describes strict solutions as irreducible pairs. The argument works for every real ratio \(h/g^2>0\). [Lübke–Teleman, §1.3.1, Definitions 2.5, 2.13 and 2.18, Theorems 3.3 and 4.2](https://arxiv.org/abs/math/0402341v4)

If equality is possible, the holomorphic splitting \(W_C=L_H\oplus M\) is also sufficient. On \(L_H\) solve the ordinary scalar vortex with prescribed holomorphic section \(H\) and curvature \(\tau-(g^2+h)n/2\). Its strict integrated criterion is \(\tau>2\pi d_H\), since \(\tau-2\pi d_H=(g^2+h)s/2>0\). The scalar vortex theorem on a compact curve permits zeros of the section. Choose a metric on \(M\) with curvature \(\tau+(g^2-h)n/2\) by solving a Poisson equation with integral \(2\pi(3-d_H)\). At the upper wall \(L_H\) is trivial and this solution has constant \(n=s=v^2\) and \(D_WH=0\). At the lower wall the divisor has degree one. [Bradlow, compact Kähler line vortices](https://doi.org/10.1007/BF02097654)

| \(\alpha\) at critical coupling | All nonzero BPS pairs on \(C\) |
| --- | --- |
| \(0<\alpha<1/2\) | A slope-stable degree-three \(W_C\) with any nonzero section. |
| \(\alpha=1/2\) | A slope-stable \(W_C\) with a nowhere-zero section, or a split pair of degrees \(1,2\) with \(H\) on the degree-one line. |
| \(1/2<\alpha<3/2\) | Exactly the pairs with \(H\) nowhere zero and every line of degree at most two. Any underlying bundle containing a line of degree two is split since the extension group \(H^1(L_2L_1^{-1})\) vanishes on \(C\). In this degree-\((2,1)\) split case \(H\) must still be nowhere zero as a section of the entire bundle. |
| \(\alpha=3/2\) | Exactly the split pair of degrees \(0,3\), with \(H\) a nonzero section of the trivial summand. |
| \(\alpha>3/2\) | No full BPS solution, since \(d_H\ge0\). |

Slope-stable \(W_C\) exist with each prescribed degree-three holomorphic determinant. The explicit projectively flat connection of the fixed-determinant source gives such a bundle by the subbundle curvature inequality, since each line then has degree at most one. Tensor it with a topologically trivial line whose square changes the determinant by the prescribed degree-zero factor. On an elliptic curve this tensor operation preserves slope stability, and Riemann–Roch and Serre duality give \(h^0(W_C)=3\), \(h^0(W_C(-p))=1\), since the two dual bundles have negative slopes. Thus evaluation at every \(p\) is onto. For fixed stable \(W_C\), the nonzero sections modulo scalar bundle automorphisms form \(\mathbb P^2\). The lines of sections vanishing at some point form the image of the projectivized evaluation kernel over \(C\), a curve in \(\mathbb P^2\). Its complement gives nowhere-zero sections and yields strictly stable pairs throughout \(0<\alpha<3/2\), including \(\alpha=1/2\). For a degree-\((2,1)\) split bundle take a nonzero degree-one section and take a degree-two section nonvanishing at its sole zero. Existence of the latter follows from Riemann–Roch applied before and after subtracting that point. The split cases are available for any prescribed holomorphic determinant by choosing the complementary line. The fixed-\(v^2\) critical walls are \(2b/(g^2+h)\), \((2b+2\pi h/g^2)/(g^2+h)\), and \(2b/g^2\). For example \(g_c^2=g^2=1\) gives \(15\pi/4,\,9\pi/2,\,6\pi\).

Strictly stable pairs have no nonidentity unitary parallel weak automorphism fixing \(H\). Such a unitary automorphism would have an eigenline containing \(H\) and a different complementary eigenline, giving a parallel splitting with equality in the subbundle bounds. Therefore their transverse weak Wilson holonomies are trivial. A nowhere-zero section reduces the weak group pointwise to the circle fixing it. The parallel residual weak circle occurs at the two split walls, where the two transverse weak Wilson holonomies may be arbitrary phases on the complementary summand. For the split pair at \(\alpha=1/2\) the Higgs vanishes above its degree-one divisor. At the upper wall it is everywhere parallel. For the zero-Higgs projectively flat solution, the two transverse weak holonomies may be arbitrary unitary scalars.

For any of these permitted weak lifts, fix a line with connection \(N\) whose cube is the inverse weak determinant with connection. Every color solution with \(J=0\) is \(V=N\otimes U_{\rm flat}\), with a flat \(SU(3)\) bundle \(U_{\rm flat}\). Conversely every such twist is allowed. The four holonomies of \(U_{\rm flat}\) commute and can be simultaneously diagonalized. A different choice of \(N\) changes the description by a flat cube-trivial line twist. In the scalar color realization the weak–color stabilizer of a split pair is \(\{(U,\operatorname{diag}(1,u)):\det U\,u=1\}\simeq U(3)\). With general color holonomies \(U\) must also commute with them.

In fact every BPS solution with \(0<\alpha<3/2\) has nonconstant \(f\). A positive constant Higgs norm would make \(L_H\) trivial and the induced Chern connection on its unit frame \(H/\sqrt{s}\) trivial. The off-diagonal second fundamental form \(\beta\) is of type \((1,0)\) by holomorphicity of this line, and \(\bar\partial_M\beta=0\) by the vanishing off-diagonal curvature. Hence \(\beta\) is a holomorphic section of \(K_C\otimes M\) of degree three. The Bochner identity at constant norm gives \(|D_WH|^2=(b-g^2s/2)s>0\) in this range, so \(\beta\) would be nowhere zero. This contradicts its positive degree. It follows that the induced color trace modulation is essential for these critical solutions.

## Other fixed parameters

For all \(\lambda_H\ge\lambda_c\), a symmetric absolute minimum exists exactly when \(2\lambda_Hv^2\le b\). For the forward bound, the energy identity forces \(H=0\) for strict inequality, or at equality with \(\lambda_H>\lambda_c\). At equality with \(\lambda_H=\lambda_c\), the integrated central square forces \(s=0\) and \(H=0\) as well. Every such minimizing weak connection has central harmonic curvature, and the color projective curvature vanishes. Conversely, the reference central weak connection on \(C\) has a nonzero holomorphic section by Riemann–Roch. Taking \(H=\varepsilon H_0\) in it gives energy change \((b-2\lambda_Hv^2)\varepsilon^2\|H_0\|_2^2+O(\varepsilon^4)\), strictly negative at small nonzero amplitude for \(2\lambda_Hv^2>b\). This implication holds for every \(\lambda_H>0\).

A smooth minimizing pair exists for each fixed parameter choice. On \(C\) minimize with color already eliminated by \(J=0\). Bounded energy controls weak curvature in \(L^2\), \(D_WH\) in \(L^2\), and \(H\) in \(L^4\). Surface Uhlenbeck compactness gives locally Coulomb-gauged \(W^{1,2}\) connections, strongly compact in every finite \(L^p\). Then \(dH=D_WH+iaH\) is locally \(L^2\)-bounded by the \(L^4\) bounds, with the same strong compactness for \(H\). Lower semicontinuity gives a minimizer on the fixed smooth bundle. In Coulomb gauges the weak Euler–Lagrange equations are elliptic, with first-derivative products in \(L^p\) for every \(p<2\) and zero-derivative products in every finite \(L^p\). Elliptic estimates improve the integrability of the first derivatives and then bootstrap to smoothness. Integrating the surface lower bound over the transverse slices bounds the four-dimensional energy below by the same minimum, since all omitted terms are squared transverse derivatives or curvature components. A pullback attains that minimum. Thus the strict instability above the quadratic threshold is a broken ground state even when the full BPS equations have no solution.

There is an exact parallel split ground state in the range \(v^2\ge 2b/g^2\), \(\lambda_H\ge r^2\lambda_c\), where \(r=2b/(g^2v^2)\). To see this, apply the magnetic-plane integration by parts identity to the fraction \(r\) of its Higgs kinetic term and keep the complementary fraction of the original kinetic term. Complete the central square with \(f-b\eta+\tfrac{rh}2(n-v^2)\eta\) and the traceless square with \(K+rg^2T\eta\). The remaining potential is \((\lambda_H-r^2\lambda_c)(n-v^2)^2\), and the flux constant is \(ab^2+b^2/g^2\). The trivial Higgs line of norm \(v^2\) and degree-three complement with curvature \(2b\eta\) set every square to zero. At the critical coupling this continues the broken ground state beyond the upper BPS wall.

In this range, if \(r<1\), the complementary kinetic square forces \(D_WH=0\) in every ground state and the integrated central square gives \(n=v^2\). The curvature on the Higgs line is zero. Its orthogonal complement has curvature \(2b\eta\), so \(f=b\eta\) and \(J=0\). If \(r=1\), integration of the central square still gives mean \(v^2\). The endpoint classification at \(\alpha=3/2\) at critical coupling, or the remaining positive potential square above it, gives the same splitting. The degree-three complementary line retains its flat holonomies, subject to the corresponding inverse color determinant.

In particular at \(\lambda_H=\lambda_c\), write \(x=v^2\), \(x_0=2b/(g^2+h)\), \(x_*=2b/g^2\). The absolute weak–color minimum for all \(x\ge0\) is
\[
E_{\min}(x)=
\begin{cases}
ab^2+\lambda_c x^2,&0\le x\le x_0,\\
ab^2+\lambda_c x^2-(2\lambda_c x-b)^2/h,&x_0\le x\le x_*,\\
ab^2+b^2/g^2,&x\ge x_*.
\end{cases}
\]
Its derivative is \(2\lambda_c x\), \(2\lambda_c(x-s)\), and \(0\), respectively. The slopes match at \(x_0\) because \(s=0\) there and at \(x_*\) because \(s=x_*\) there. The condensate mean grows with slope \(4\lambda_c/h\) between these endpoints. The \(\alpha=1/2\) wall changes the admissible holomorphic pairs while the same energy formula holds across it. The upper endpoint has total trace energy \(ab^2\), traceless weak energy \(b^2/g^2\), and zero Higgs energy.

Along the volume-one diagonal area path \((e^t,e^{-t})\) for the \(12\) and \(34\) areas, the same weak–color minimum at critical coupling has zero shape derivative. The \(13\) area remains one, and all the elliptic-curve existence arguments apply to its rectangular complex structure at each \(t\). Thus the additive flavor action supplies the shape slope on this path. In the flavor example \(\kappa=13\) at the square point it is \(78\) in the source's energy units \(4\pi^2/e^2\). [Flavor energy and slope](https://github.com/the-omega-institute/trureturing-experiments/blob/9edb59975631295c9f001a9a7f455b77d8dd8e75/experiments/ch39-omega-research/replay/ch39-three-condensate-vortex-shape.md)

For subcritical \(\lambda_H<\lambda_c\), applying the same kinetic decomposition about the symmetric connection with \(r=\sqrt{\lambda_H/\lambda_c}<1\) and completing with \(f-b\eta+\tfrac{rh}2n\eta\) gives symmetry for \(2\lambda_Hv^2\le rb\). Equality in this bound still forces \(H=0\) upon integrating the central square. In the intermediate range the quadratic threshold alone is insufficient. For example at \(\lambda_H<g^2/4\) the parallel split trial has energy difference \(b^2/g^2-\lambda_H v^4<0\) if \(v^2>b/\sqrt{\lambda_H g^2}\), which can occur with \(2\lambda_Hv^2<b\). These subcritical bounds give sufficient chambers and leave the exact intermediate transition undetermined.

## Chiral probes and scope

The determinant constraint retains \(c_1(V)=-c_1(W)=-3e_{13}\). With \(z=e_{12}+3e_{34}\), the fixed smooth bundles, \(z^2[T^4]=6\) and \(ze_{13}=e_{13}^2=0\), the five complete chiral indices stay \((18,6,9,9,3)\). A connection deformation leaves those indices invariant. The old proof of the exact kernel multiplicities applies directly to the symmetric central backgrounds. The following additional estimate gives exact multiplicities for a nonempty broken BPS chamber next to the threshold, with the pinned theta triple and no Yukawa operator. [Theta triple and reference Dirac gaps](https://github.com/the-omega-institute/trureturing-experiments/blob/9edb59975631295c9f001a9a7f455b77d8dd8e75/experiments/ch39-omega-research/replay/ch39-theta-triple-all-couplings.md)

On the base torus \(\Delta n=2|D_WH|^2-2(\tau-(g^2+h)n/2)n\ge-2\tau n\) with the nonpositive-spectrum Laplacian. Positivity of its heat kernel at time one gives \(\|n\|_\infty\le e^{2\tau}\sup K_1\,s <2e^{2\tau}s\). For the two rectangular metrics, \(\sup K_1\) is bounded by \(\sum_{k,l\in\mathbb Z}e^{-18(k^2+l^2)}<2\), using \(L_i^2\le\sqrt{3}\) for the squared periods on \(C\) and the geometric majorant \(k^2\ge |k|\). Let \(C_*=2e^{2\tau}\).

With constant flavor reference curvature, the five gauge curvatures differ from the central reference by a decomposable unit two-form \(\eta\) times a Hermitian matrix of norm at most
\[
M(s)=\big(\tfrac{g^2}{2}C_*+h(1+C_*)\big)s.
\]
Indeed the deviations are \(K+\tfrac13(f-b\eta)I\) for \(Q\), the dual of \(K+(f-b\eta)I\) for \(L\), and central multiples \(-4/3,2/3,2\) of \(f-b\eta\) for the singlets. In a rotated physical orthonormal frame the two positive central magnetic blocks of the reference give the covariant Laplacian lower bound \(B_1+B_2-2M\) by integration by parts, since each block coefficient of \(\eta\) has magnitude at most one. Its opposite-chirality spin-curvature term has reference lower bound \(-|B_1-B_2|\) and perturbation bounded by \(M\), since Clifford multiplication by a unit decomposable two-form has norm one. Thus the opposite-chirality square bound is \(c_{\rm shape}-3M\), with the source's \(c_{\rm square}=2\pi(5-\sqrt{13})>8\), \(c_{1:3}=2\pi(\sqrt{21}-3)>9\). Restoring the pinned flavor vortex decreases the singular-value bound by at most \(14/6\) or \(12/6\), respectively, from its reference connection displacement under unit charge. Consequently if \(M(s)<23/27\), both opposite-chirality kernels are zero, and the five desired positive dimensions follow from the index. Fixed finite couplings admit a nonempty interval satisfying this sufficient condition since \(M(s)\to0\) with \(s\). The bound does not cover arbitrary large condensates or coupled Yukawa spectra.

The exact local \(U(1)_X\) charge selection rule of the three flavor sections survives with the same hypotheses because the weak Higgs is flavor neutral. Quantum use of the rule still requires gauge symmetry and the antecedent's heavy-mass and anomaly conditions. If the topological constraint itself is relaxed and the zero-flux trivial \(V,W\) sector is admitted at the same metric, flat connections and a constant Higgs at its vacuum norm have zero energy in this weak–color action. Nonzero weak determinant flux carries a strictly positive harmonic Maxwell cost. The variational result therefore depends on the supplied flux sector. [Three-family topological and anomaly conditions](https://github.com/the-omega-institute/trureturing-experiments/blob/9edb59975631295c9f001a9a7f455b77d8dd8e75/experiments/ch39-omega-research/replay/ch39-three-family-flux-proton-remnant-mass-obstruction.md)

The four Chapter 39 questions require a single microscopic action using actual zeros and the nineteen-point shell. For question 1, the result supplies a classical weak–color/Higgs ground state for a prescribed effective action. A microscopic derivation of that action, its flux sector and scales, gauge matching and the physical Higgs mass remains open. For question 2, the indices and near-onset bounds supply the chiral probe multiplicities in the chosen flux sector. A quantum lattice Weyl construction and dynamical selection of exactly three families remain open. For question 3, the local flavor charge rule is conditional as above. The Yukawa spectra, mixing, neutrino operator and an all-orders quantum baryon selection rule remain open. For question 4, the shape slope is a static derivative at fixed volume. Lorentzian helicity-two propagation, Newton normalization and a non-circular vacuum scale remain open.

## Reproduction

Run `python3 -B ch39-weak-dynamical-determinant.py` in the replay directory. The standard-library program verifies the pinned source digests, checks the energy expansion at 512 rational inputs, checks the five sampled stability cases and their equality degrees, and verifies the arithmetic for the walls, endpoint slopes, trace energy and chiral curvature bound. The analytic statements use the square identities, the cited correspondence and the estimates above. [Replay output](ch39-weak-dynamical-determinant.json)
