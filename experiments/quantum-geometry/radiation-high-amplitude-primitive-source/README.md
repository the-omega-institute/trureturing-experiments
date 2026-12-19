# Uniform primitive-source estimates at the four-standing exponential time scale

On the large-amplitude four-standing rays with a nondegenerate negative shape minimum, the local conformal Einstein–Euler construction can be continued through any fixed multiple of the exponentially small conformal time associated with the minimum. The accumulated acoustic source increment in the logarithm of density and in rapidity is uniformly small on this interval. The negative variation of each acoustic Riemann invariant in a cone about the separating cusp also tends to zero.

## Initial data and scale

Let the amplitude be \(\lambda\to\infty\). The slice shape \(u=\lambda U\) has \(U(0)<0\), \(U'(0)=0\), \(U''(0)>0\). Fix one of the rays covered by the exact viscosity trace and energy asymptotic. Use
\[
 \epsilon=e^{\lambda U(0)},\qquad
 L=\lambda U''(0),\qquad B=\sqrt{XL}/\epsilon .
\]
The reference parameters \(X,a_{\rm ref},H,D_0\) are fixed positive constants. A fixed longitudinal coordinate rescaling independent of \(\lambda\) only changes constants in the estimates. Throughout, \(C\) denotes a constant independent of \(\lambda\) and of the Glimm mesh, allowed to depend on these fixed data and the chosen multiples of \(\epsilon\).

The trace magnitude, here denoted \(Y_\lambda^{\rm raw}\), has \(Y_\lambda^{\rm raw}(\theta)/B\) converging locally uniformly in \(\sqrt L\theta\) to a continuous positive profile at zero. Its derivative is bounded in modulus by \(CB\sqrt L\) on fixed rescaled compact intervals. This follows from the exact pressure row and the local Lipschitz bound in the trace asymptotic. In the physical cusp window \(|x|\le C\epsilon\), the potential \(V\) of the normalized trace equation has \(V/B^2\to-3\) uniformly and \(|\partial_x V|\le CB^2\sqrt L\). Hence the radiation term \(R=(Y_\lambda^{\rm raw})^2-V\) is comparable to \(B^2\) throughout this window, with weak derivative bounded by \(CB^2\sqrt L\). [Exact trace asymptotic](https://github.com/the-omega-institute/trureturing-experiments/blob/f220415ac78849f9e463026904a826eb2ef9549b/experiments/quantum-geometry/radiation-four-standing-energy-asymptotic/README.md)

Write \(\ell\ge1\) for the constitutive rest variable, \(R=12\ell-3\ell^{-2}\). Thus \(\ell\asymp B^2\) here and \(|(\log\ell)_x|\le C\sqrt\lambda\). The exact physical initial rest density and speed satisfy
\[
 \rho=3M^2H^2\ell^{-2},\qquad
 |v|=\sqrt{1-\ell^{-3}} .
\]
Writing \(q=\log\rho\) and \(y=\operatorname{artanh} v\), the one-sided values at the reflection cusp are \(q_0,\mp\mu\), where
\[
 q_0=-4\log B+O(1),\qquad
 \mu=3\log B+O(1),\qquad
 \operatorname{TV}_{(-C\epsilon,0),(0,C\epsilon)}(q,y)
 \le C\sqrt\lambda\,\epsilon .
\]
Indeed differentiation of the rapidity magnitude gives \(\partial_\ell\operatorname{artanh}\sqrt{1-\ell^{-3}}=3/(2|v|\ell)\). The derivative \(w_x\) of the primitive defining the viscosity trace has constant magnitude sign on each side of the cusp sufficiently near zero, since the positive \(R\asymp B^2\) excludes contact and the viscosity solution permits only a downward corner in \(w\). Reflection and the physical Eulerian velocity sign give the separating pair. [Initial stress and curvature normalization](https://github.com/the-omega-institute/trureturing-experiments/blob/37d5a7b52511954bf984a2b7a21b8255cc72fc2f/experiments/quantum-geometry/radiation-planar-areal-development/README.md)

In conformal orbit coordinates write
\[
 (A,B_1,P,Q,R_1,J_1)=(\alpha_t,\alpha_x,\beta_t,\beta_x,\Gamma_t,\Gamma_x),
 \quad E=e^{2\alpha}.
\]
The two \(B\)'s are distinct quantities. In the initial cusp window \(E\asymp\epsilon^2\), and the six metric first derivatives are bounded by \(C\sqrt\lambda\), with their variation bounded by \(C\lambda\epsilon\). This follows from the exact conformal data \(A=e^\alpha H(Y_\lambda^{\rm raw}+2p)/3\), \(P=e^\alpha H(Y_\lambda^{\rm raw}-p)/3\), \(B_1=u_x\), \(Q=-u_x/2\), \(\Gamma_t=\Gamma_x=0\). For example \(e^\alpha Y_\lambda^{\rm raw}=O(\sqrt\lambda)\) and its weak spatial derivative is \(O(\lambda)\). The normalized metric factor \(E/\epsilon^2\) and its reciprocal are bounded.

## Invariant ranges and uniform source

Set \(k=1/3\), \(c=\sqrt{k}\), \(b=c/(1+k)=\sqrt3/4\). The acoustic invariants are \(r=y-bq\) and \(s=y+bq\). The flat acoustic Riemann solver joins the left state to an intermediate state by a 1-wave, and then to the right state by a 3-wave, with a contact leaving \((q,y)\) fixed. A 1-rarefaction increases \(r\) with \(s\) fixed, and a 3-rarefaction increases \(s\) with \(r\) fixed. Both shocks decrease both invariants. The latter follows also from the explicit shock rapidity function \(F(d)=\operatorname{arsinh}(2b\sinh(d/2))\), since \(F'(d)\ge b\). Thus every state of the entire ordered Riemann solution satisfies
\[
 r\ge\min(r_L,r_R),\qquad s\le\max(s_L,s_R).
\]
For \(r\), the first wave either decreases to the intermediate value or increases from the left value, and the second wave can only decrease or leave it fixed. The largest value of \(s\) is attained on one of the two exterior sides by the reverse argument. This reasoning applies to all mixed shock and rarefaction choices and to the interiors of the fans. [Smoller–Temple acoustic geometry, Wissman Lemma 2 and Theorem 2](https://www.math.ucdavis.edu/~temple/WissmanCMP.pdf)

On the source-only part of conformal splitting, the exact radiation stress balance gives
\[
\begin{split}
 \dot q&=-\frac{(1+k)[(1-v^2)A+2(P+vQ)]}{1-kv^2},\\
 \dot y&=\frac{-v(1-k)A-(1-kv^2)B_1+2kv(P+vQ)}{1-kv^2},
 \qquad v=\tanh y .
\end{split}
\]
These formulas follow by substituting the normal energy and momentum into the conformal sources and inverting the two-dimensional primitive Jacobian. They are linear in the metric first derivatives. Because \(1-kv^2\ge1-k>0\) and \(dv/dy=1-v^2\), their coefficients and first derivatives with respect to \(y\) have a global bound independent of density and rapidity. With all metric first derivatives bounded by \(C_1\sqrt\lambda\), both invariant source increments are bounded by \(C\sqrt\lambda\Delta t\). This estimate covers arbitrarily large initial rapidities. [Conformal stress sources, equations (3.18)–(3.19)](https://pure.mpg.de/rest/items/item_151283_1/component/file_151282/content)

For a fixed \(T_*>0\), consider \(0\le t\le T_*\epsilon\) on a Glimm dependence cone about zero. Choose a fixed Courant ratio strictly below one, so that its discrete dependence cone has fixed speed \(C_*>1\). Enlarge the original data window by a fixed multiple of \(T_*\epsilon\). It suffices to construct on an auxiliary periodic interval of length \(C\epsilon\), containing that enlarged window. Return from the right endpoint values to the left values outside it by a piecewise Lipschitz interpolation in primitive and first metric variables. The interpolation preserves the initial lower bound of \(r\), the upper bound of \(s\), the upper metric bounds, and positivity and comparability of \(E\). For example, use affine interpolation in \((q,y,\log E)\). This preserves those linear bounds and has acoustic variation \(O(1+\lambda)\). The metric variables can be interpolated in their linear wave coordinates. The completed auxiliary data may be used for the first-order wave and stress problem. The constraint reconstruction is needed on the physical cone where the initial data are the prescribed marked data.

Under the metric bound \(C_1\sqrt\lambda\) on this interval, homogeneous solves and ordered row resets preserve the propagated lower bound on \(r\) and upper bound on \(s\). Source updates change them by at most \(C\sqrt\lambda\,t\). Initially the respective bounds are \(-\mu-bq_0-O(\sqrt\lambda\epsilon)\) and \(\mu+bq_0+O(\sqrt\lambda\epsilon)\). Thus at every homogeneous intermediate state and every state during the source solve,
\[
 q=\frac{s-r}{2b}\le q_0+\mu/b+C\sqrt\lambda\,\epsilon .
\]
Consequently
\[
 \rho\le CB^{\,d},\qquad d=4\sqrt3-4<3.
\]
This upper bound follows solely from the two indicated one-sided invariant bounds. The actual central density of the flat Riemann solution is much smaller.

The exact first-order geometry has linear homogeneous wave pairs with speeds \(\pm1\) and the factor \(E\) with speed zero. Its source terms for the six derivative variables are quadratic in those variables, plus fixed multiples of \(E\rho\) in the two sourced wave equations. This uses the radiation combinations of stress in the conformal equations, which cancel the Lorentz factor. The scalar source is \(E_t=2AE\). Normalize \(E\) by \(\epsilon^2\). In a metric bootstrap with upper bounds \(C_1\sqrt\lambda\) and \(C_2\) for the derivative variables in their wave coordinates and for \(E/\epsilon^2\), respectively, the latter source gives multiplicative change at most \(\exp(C\sqrt\lambda T_*\epsilon)\). For the derivative variables the integrated source is bounded by
\[
 C T_*\epsilon(\lambda+\epsilon^2 B^d)
 =C T_*\left(\lambda\epsilon+
        \lambda^{d/2}\epsilon^{3-d}\right)=o(1).
\]
Here \(3-d=7-4\sqrt3>0\). Homogeneous linear wave solves and row samples preserve each wave-coordinate sup norm. Choosing \(C_1,C_2\) with slack above the initial bounds closes the bootstrap for all sufficiently large \(\lambda\), through all slabs and source solves up to \(T_*\epsilon\). The scalar factor stays comparable to \(\epsilon^2\). All these bounds are independent of the spatial mesh. In particular
\[
 \sup|\dot q|_{\rm source}+\sup|\dot y|_{\rm source}
 \le C\sqrt\lambda,\qquad
 \int_0^{T_*\epsilon}\sup(|\dot q|+|\dot y|)_{\rm source}\,dt
 \le C\sqrt\lambda\,\epsilon .
\]

## Variation estimates and local construction

The sum of the principal acoustic shock strengths gives a nonnegative directed cost on pairs of primitive states, with the triangle inequality from the acoustic interaction estimate. It is invariant under translation in \((q,y)\). Its Lipschitz constant in pair differences is uniform on the entire acoustic region. To verify this, the two log-density changes \(d_1,d_3\) sum to the endpoint difference in \(q\). The equation determining the total rapidity difference has derivative with respect to \(d_1\) bounded above by \(-2b\) and bounded below by \(-1\), by \(b\le F'\le1/2\) and the constant rarefaction slopes. The inverse equation therefore gives a uniform Lipschitz estimate for the wave parameters and then for their principal shock strengths. The cost subdivides additively along a fan and decreases under ordered sampling. These statements use the homogeneous interaction inequality, with no source term. [Wissman Propositions 3, 5 and 6](https://www.math.ucdavis.edu/~temple/WissmanCMP.pdf)

Let \(V_j\) denote the sum of this cost over the whole auxiliary cyclic row and the ordinary total variation of the independent metric wave coordinates, with \(E/\epsilon^2\) used in the latter sum. On any cyclic row, the sum of all signed jumps of each invariant is zero. Across a rarefaction one invariant increases while the other is fixed, and across shocks the negative change in the nonprincipal invariant is bounded by its principal shock strength. The full variation of \((q,y)\) on a row, including any intervening fans, is therefore bounded by \(C V_j\). The homogeneous evolution and row sampling do not increase \(V_j\).

On the proven upper density and metric range the primitive source map in \((q,y,E/\epsilon^2,A,B_1,P,Q,R_1,J_1)\) has derivative bounded by
\[
 K_\lambda=C(1+\sqrt\lambda+\epsilon^2 B^d).
\]
For the geometric sources this follows by differentiating the quadratic terms and \(\epsilon^2(E/\epsilon^2)e^q\). For the primitive acoustic sources use the global derivative bound above. The ranges for this bound can be enlarged to convex ranges by enlarging the fixed sup norm constants; the density enters through \(q\le d\log B+C\). The time-step ODE difference estimate gives a source increment that is Lipschitz with constant at most \(C K_\lambda \Delta t\), since \(K_\lambda T_*\epsilon=o(1)\). This applies to the difference of source increments at both endpoints of any pair, which is the input to the directed-cost Lipschitz estimate. Thus
\[
 V_{j+1}\le(1+C K_\lambda\Delta t)V_j,\qquad
 \sup_j V_j=O(1+\lambda).
\]
The initial bound holds for the auxiliary interpolation described above. The time steps for this argument may depend on \(\lambda\), and their limit is taken at fixed amplitude.

The bounds also give a compact physical state range at each fixed finite amplitude. To see this without an amplitude-uniform lower density premise, use \(E_{\rm ac}\pm J_{\rm ac}=\rho(1\pm kv)/(1\mp v)>0\), where \(E_{\rm ac},J_{\rm ac}\) denote the two acoustic conserved components. Each coordinate integral is preserved by a homogeneous periodic step, and its source changes by at most a relative factor \(\exp(C\sqrt\lambda\Delta t)\). The variation in its logarithm is controlled by \(V_j\), since the logarithmic derivatives in \((q,y)\) are globally bounded. For any positive periodic profile \(f\) on an interval of length \(l_0\), one has \(\operatorname{TV}(f)\le e^{\operatorname{TV}(\log f)}\operatorname{TV}(\log f)\, l_0^{-1}\int f\). It follows that ordered point sampling at row reset changes either integral by a factor between \(1-C_\lambda\Delta x/l_0\) and \(1+C_\lambda\Delta x/l_0\). The constants may now depend on the fixed amplitude, and the lower factors are positive for sufficiently fine mesh. The number of steps times \(\Delta x/l_0\) is bounded at the chosen fixed Courant ratio. Therefore each integral has a positive lower bound and finite upper bound independent of mesh. Together with its log variation, this proves pointwise lower and upper bounds on the two positive null energies. Their ratio determines \(v\) in a compact subinterval of \((-1,1)\), and their magnitudes determine a compact positive density range. The same argument applies at intermediate homogeneous and source times.

To construct the material current as well, extend the initial effective logarithmic rest coefficient \(\widehat\Sigma=\log\rho-(1+k)\log(D/\gamma)\) as a bounded periodic function. It is constant on the physical initial window because \(D=D_0\) and the initial volume is fixed. Work now at fixed \(\lambda\), on the compact acoustic range just established. The marked entropy interaction inequality of Wissman bounds the directed marked cost with its contact contribution. Its constants are finite on this range. The marked variable enters neither the stress nor the first-order geometry sources. Thus these additional finite-amplitude estimates do not shorten the acoustic or geometric interval. The source change of \(\widehat\Sigma\) is \(-(1+k)(G_t+vG_x)\) and is independent of its absolute level. The source difference is bounded by a finite Lipschitz constant times the pair difference of the first-order state, and the same row-cost estimate gives finite total variation of \(\widehat\Sigma\) up to \(T_*\epsilon\). As in the marked development proof, bounds on the positive mean of \(D\) and on \(\operatorname{TV}(\log D)\) then give positive lower and finite upper bounds for \(D\) independent of mesh at that amplitude. Compactness, the random-row consistency estimates, and the entropy inequality are the ones of the finite-amplitude split construction. In the reconstructed metric the weighted constraints propagate at speed one, so they hold throughout the physical dependence cone from the exact data. This establishes a local marked weak development on the indicated exponential time scale for each sufficiently large amplitude. [Conserved current and periodic split construction](https://github.com/the-omega-institute/trureturing-experiments/blob/eabe0a9eb7c6087934071e8b21eb6da5aaab7d0d/experiments/quantum-geometry/radiation-planar-marked-development/README.md)

There is also a sharper local acoustic variation estimate. Restrict a shrinking dependence cone to initial data wholly in the physical window, so that it excludes the auxiliary return interpolation. The initial acoustic directed cost there is \(O(\sqrt\lambda\epsilon)\), since the central jump from \((q_0,-\mu)\) to \((q_0,\mu)\) consists of two rarefactions and contributes zero shock cost. The homogeneous triangle inequality bounds the cost on each later cone section by the preceding inside cost, with no entering waves at the chosen discrete dependence speed. For the acoustic component of a source step, its source vector field has derivative bounded by \(C\sqrt\lambda\) on the enlarged state range. The full-state step has pairwise Lipschitz bound \(e^{K_\lambda\Delta t}\). Integrating the acoustic component of the source along this full-state step therefore bounds the difference of its increments between endpoints by
\[
 C\sqrt\lambda\,\Delta t\,e^{K_\lambda\Delta t}
 \left|\Delta(q,y,E/\epsilon^2,W)\right|,
\]
where \(W\) denotes the six first derivative variables. The direct acoustic vector field is independent of \(E\) and the density level, and the full-state difference estimate incorporates the indirect dependence through the evolving geometry. The total variation bound \(V_j=O(\lambda)\) controls the sum of these increments over the cone section. Summing in time gives a local directed cost bound \(C\lambda^{3/2}\epsilon\), up to vanishing mesh end-cell errors. Passing to the weak development along the strongly converging fixed-amplitude Glimm subsequence, lower semicontinuity of negative variation gives, on each smaller cone interval at almost every time,
\[
 \operatorname{TV}^-(r)+\operatorname{TV}^-(s)
 \le C\lambda^{3/2}\epsilon .
\]
The bound tests the orientation of the acoustic invariants at the same time scale as the integrated conformal source.

## Remaining fan comparison

The relation \(B^6(1-v_0^2)\to C_\delta>0\) fixes the ultra-relativistic cusp deficit. In the flat separating double rarefaction the central rapidity is zero and its proper particle density divided by the original untilted particle density is
\[
 \sigma=\frac{2u_0^{1+\sqrt3}}{1+u_0^2},
 \qquad u_0=e^{-\mu},\qquad
 \sigma\asymp B^{-3(1+\sqrt3)}.
\]
The source-only primitive increments proven here tend to zero in absolute logarithmic density and rapidity units, on times comparable with the conformal minimum. The estimate for the full nonlinear acoustic evolution controls its negative variation and upper density range. An additional stability argument controlling the locations of the two evolving acoustic waves and the logarithmic density over their central intersection would be needed to identify the flat normalized profile or its lapse concentration in the joint limit. The fixed-amplitude cusp comparison proves convergence with constants depending on the admissible state range. The above upper-density bound alone gives neither a comparable central density lower bound nor a uniform constant in that previous relative-entropy comparison. [Fixed-amplitude curved cusp comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/752b5c3ad8d10ef34e39689b528c4412096d967d/experiments/quantum-geometry/radiation-curved-volume-clock-obstruction/README.md)

## Exact replay

Run from the experiment directory with the four cited source documents present as sibling experiments at their pinned contents.

```sh
python3 ch39-radiation-high-amplitude-primitive-source.py
```

The standard-library replay checks the four source SHA-256 digests, the primitive Jacobian, the cancellation of Lorentz factors in the geometry source, the exact primitive stress-source inversion, the null-energy source rates and the uniform pointwise source bounds at rational states including very high rapidity. It also checks the exact rational enclosure for the positive exponent \(7-4\sqrt3\) and the rational squared shock-slope inequality. The finite identities support the written general estimates.

```text
PASS 4 pinned source documents
PASS 1800 rational stress, primitive source and uniform coefficient checks
PASS 10 rational exponent and shock-slope checks
```
