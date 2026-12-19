# Inner and outer occupation bounds before the four-standing threshold

The first four-standing critical reading has a weak endpoint with an infinite-dimensional kernel. The exact evolution of a kernel state loses all probability in an occupation window reaching a fixed positive multiple of \(\log(1/(c-t))/(c-t)\). For any fixed initial state, probability remains tight in a larger window of order \(1/(c-t)^2\). At the outer spatial scale the same estimate forces phase-space concentration close to the two certified critical rays. These bounds concern the actual coupled polynomial.

Use the positive analytic drift clock and the four-standing Hamiltonian \(A(t)\) in this clock, including the scalar addition that gives the positive derivative. Denote its critical reading by \(c\), set \(h=c-t>0\), and write \(W=1+\sum_{j=1}^4 N_j\) for the physical occupation weight. The strictly precritical propagator \(U(t,s)\) is unitary and has common generator domain \(D(W^2)\) on each compact strictly precritical interval. Fix a precritical \(t_0\) close enough to \(c\) for the drift bounds. [Four-standing threshold certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md)

The discounted physical drift supplies \(A'(t)\ge c_0 W^2\) in form sense on the interval used below. [Four-standing drift certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/2603adebb73a584af8c06a4dc137710ed907ce18/experiments/quantum-geometry/radiation-four-standing-positive-drift/README.md)

## Outer occupation tightness

Let \(p_c\) denote the nonnegative homogeneous quartic symbol of \(-A(c)\). It vanishes exactly on the two critical projective rays. The fixed-quadrature drift certificate gives \(\partial_t A_4(t,z)\ge d |z|^4\) for the homogeneous degree-four symbol, on a real interval across \(c\), with \(d>0\). Hence in the same physical Cartesian coordinates
\[
        -A_4(c-h,z)\ge p_c(z)+d h|z|^4 .                        \tag{1}
\]
With \(E_h=-h^3 A(c-h)\), write its polynomial Weyl symbol as an anti-Wick operator by the finite inverse Gaussian expansion \(e^{-\Delta/4}\). Beyond the degree-four terms there are only bounded-coefficient rows of degrees at most three before the \(h^3\) factor. This includes the actual cubic, free row, all ordering corrections and scalar addition. Uniformly in \(h\), their absolute value is at most
\[
 C h^3(1+|z|^3)\le \tfrac d2 h^4 |z|^4+C_0 .
\]
For example put \(r=h|z|\) and use \(C r^3\le (d/2)r^4+C'\). Thus positivity of anti-Wick quantization yields the quadratic form bound
\[
    E_h+C_0\ge h^3\operatorname{AW}(p_c)+\tfrac d2 h^4
                                        \operatorname{AW}(|z|^4).       \tag{2}
\]
The last operator in four oscillator pairs is \(4(N+4)(N+5)\), \(N=\sum_j N_j\). This follows from the second moment of the radial coherent-state Gamma density of shape \(N+4\).

Normalize a fixed datum \(f\in D(W^2)\), and put \(\psi(t)=U(t,t_0)f\). On compact strictly precritical intervals the common-domain graph continuity and the Hilbert product rule give
\[
 \frac{d}{dt}\langle\psi(t),E_h\psi(t)\rangle
  =-\frac3h\langle\psi(t),E_h\psi(t)\rangle-h^3\langle\psi(t),A'(t)\psi(t)\rangle .
                                                                    \tag{3}
\]
For the time differentiation, expand the difference quotient of the sesquilinear pairing using graph continuity of \(\psi\) and norm differentiability \(\psi'=-iA(t)\psi\). The two terms from differentiating the vector vanish because \(E_h\psi=-h^3 A(t)\psi\). This uses only the first action of \(A(t)\) on a domain vector. The derivative \(A'(t):D(W^2)\to H\) is continuous by the polynomial coefficient bounds. Equivalently, the unscaled expectation of \(-A(t)\) is nonincreasing since the derivative form of \(A(t)\) is positive. Equation (3) implies that \(\langle E_h\rangle\) is uniformly bounded above, since \(h^{-3}\langle E_h\rangle\) is nonincreasing. Equation (2) then proves
\[
 \sup_{t_0\le t<c}
 \left(h^4\|W\psi(t)\|^2
        + h^3\langle\psi(t),\operatorname{AW}(p_c)\psi(t)\rangle\right)
      \le C_f .                                                     \tag{4}
\]
The constant can depend on the fixed datum.

Write \(\mu_{\psi}\) for the finite positive phase-space measure of coherent-state squared overlaps, normalized so that \(\int d\mu_\psi=\|\psi\|^2\). For every fixed Hilbert vector \(f\), (4) implies
\[
 \lim_{L\to\infty}\sup_{t_0\le t<c}
 \left(
 \|\mathbf 1_{\{h^2 W>L\}}\psi(t)\|
 + \mu_{\psi(t)}\{h^3 p_c>L\}^{1/2}\right)=0 .                         \tag{5}
\]
For graph data the first term is \(O_f(L^{-1})\) and the second is \(O_f(L^{-1/2})\), by the spectral theorem and the coherent-state integral. For a general fixed datum approximate by graph data with error uniform in strict time by unitarity. The second term is the norm of a measurable restriction of the coherent-state isometry, so the density argument is valid for its square root. No moment bound for the original vector is required.

The ray geometry gives a further consequence. On the sphere, \(p_c\) is bounded below by a positive constant times the squared angular distance from the four oriented unit directions of the two null lines. This follows from their definite projective Hessians and compactness outside pairwise disjoint angular neighborhoods. Thus on \(\{|hz|\ge a_*,\ \operatorname{dist}(z/|z|,\{\text{oriented rays}\})\ge b_*\}\) we have \(h^3 p_c(z)\ge C a_*^4 b_*^2/h\). For every fixed \(a_*,b_*>0\), (5) forces the probability of this set to vanish as \(h\downarrow0\). More quantitatively graph data give the upper bound \(C_f h/(a_*^4 b_*^2)\). In a fixed ray cone with canonical coordinate \(x\) and normal coordinates \(\zeta\), \(p_c\ge c x^2|\zeta|^2\). On \(|h x|\ge a_*\), (5) also gives tightness of \(\sqrt h\,\zeta\) in that cone, since \(h^3 p_c\ge c a_*^2 h|\zeta|^2\). Outside the ray cones \(p_c\ge c|z|^4\) gives tightness of \(h^{3/4} z\). All these statements use the same coherent-state measure in the original oscillator coordinates with a fixed linear change of variables for each cone.

## Uniform exclusion of the inner oscillator window

Define the isometry \(T_h=\operatorname{s\!-\!lim}_{t\uparrow c}U(c-h,t)\). It exists by the fixed-core source derivative estimate for the actual precritical family. Its orthogonal range complement has projection \(K_h=1-T_hT_h^*\). For every fixed \(C>0\),
\[
               \lim_{h\downarrow0}\|K_h\,\mathbf1_{\{W\le C/h\}}\|=0 .
                                                                    \tag{6}
\]
This is a uniform statement on the complete oscillator window. It does not assume a decomposition of the kernel into the constructed escaping-well states.

To prove (6), use the isotropic scaling \(\Omega=\sqrt h\, z\) and \(\tau=(t-(c-h))/h\in[0,1)\). In its unitary Schrödinger representation all four pairs have Weyl parameter \(h\); the exact generator in \(ih\partial_\tau\) is \(h^2 A(c-h+h\tau,z)\). As a polynomial in \(\Omega\) it converges with every fixed derivative on compact phase sets to \(-p_c(\Omega)\), uniformly for \(0\le\tau\le1\). The opening variation is \(O(h)\) and the full cubic term has size \(O(\sqrt h)\) in such a compact set. The affine scalar does not affect the limit.

The Hamilton flow of \(p_c\) is complete. On each oriented ray cone take fixed linear canonical coordinates \((x,\zeta)\), where \(\zeta\) collects the other seven variables, including the conjugate momentum. The exact degree-four polynomial has no \(x^4\) or \(x^3\zeta\) terms there and satisfies \(p_c\ge c(x^2|\zeta|^2+|\zeta|^4)\) on a smaller cone. This lower bound follows from the definite Hessian at the ray and the fixed cone width. At fixed energy \(E\ge0\), both \(|\zeta|\) and \(|x\zeta|\) are bounded in the cone. In particular the longitudinal velocity is at most \(C_E(1+|x|)\), by differentiating the terms \(x^2\zeta^2,x\zeta^3,\zeta^4\) with respect to the longitudinal momentum. Outside the four smaller cones the same energy bound implies bounded \(|\Omega|\), since \(p_c\) has a positive angular gap there. A trajectory can enter or exit a cone only at bounded radius. The linear velocity bound prevents blowup within each cone on finite time intervals. With uniformly bounded initial radius and energy the same estimates give one compact containing all trajectories on \([0,1]\), in either sign of time. This argument also covers the zero energy rays, on which the Hamilton vector vanishes by stationarity. Uniform ordinary differential equation dependence then puts the actual scaled flow for initial data in a fixed compact in a slightly larger compact throughout \([0,1]\), for small \(h\).

Take a smooth compact phase-space cutoff equal to one on a neighborhood of the oscillator region \(\{h W\le C\}\), meaning the corresponding scaled classical quadratic region with a fixed positive margin. Its Weyl operator acts as identity on the stated spectral window up to arbitrary powers of \(h\), in each fixed oscillator graph norm. One direct verification uses the elliptic quadratic symbol \(w_h(\Omega)\) of \(h W\) and its eigenvalue equation. On the support of \(1-\chi(\Omega)\), \(w_h-\lambda\) has a fixed elliptic lower bound uniformly for \(\lambda\le C\). Divide there by \(w_h-\lambda\) in the Weyl product and iterate on the remaining symbol error. Each successive correction is supported outside a slightly smaller plateau and gains a factor of \(h\). At infinity the inverse of the quadratic improves its order, giving the same estimates with any fixed polynomial graph weights after a sufficiently long expansion. This proves the readout estimate on every eigenfunction uniformly. The number of eigenfunctions in this spectral window is \(O(h^{-4})\) by counting four occupation indices. Increasing the expansion order absorbs the square root of this count for arbitrary vectors in the window.

Extend the exact scaled real symbol by a fixed smooth compact cutoff equal to one on a larger neighborhood of the above flow tube, and use its unitary evolution up to \(\tau=1\). The nested transported Weyl cutoffs for this globally compact extension keep the initial compact localization, with arbitrary-power leakage in every fixed semiclassical weighted norm. Explicitly, their leading symbols are transported by its finite-time Hamilton flow, and successive symbol corrections solve linear transport equations with source terms from the Weyl expansion. The coefficients and supports on the enlarged compact tube have uniformly bounded derivatives. After any finite number of steps the Weyl error is \(O(h^m)\) for the chosen \(m\). Polynomial graph factors are absorbed by taking more steps and using the separated outer guards. The extended evolution preserves the requisite semiclassical graph weights by the commutator bound for its compact symbol, so the transported cutoff estimates hold after integration. The unitary extension trajectory consequently has arbitrarily small divided residual for the full actual generator on \(0\le\tau<1\), as a bounded operator from the initial oscillator window to the Hilbert space. This follows because the difference from the true polynomial is supported outside the enlarged tube and its polynomial coefficients have fixed order. The initial modification can be taken smaller than any chosen power in the same operator norm. At each fixed \(h\) the extension trajectory is Schwartz on this window and has a terminal value at \(\tau=1\).

The variation formula on strictly precritical intervals now shows that, for every input in the spectral window, \(U(t,c-h)f\) stays within \(o(1)\|f\|\) of the extension trajectory uniformly up to \(c\). Its norm is therefore within \(o(1)\|f\|\) of the extension's terminal norm \(\|f\|+o(1)\|f\|\). More precisely take the weak limit \(T_h^* f\) of the exact trajectory and the strong terminal limit of the extension trajectory. Lower semicontinuity of the norm of their difference gives \(\|T_h^*f\|\ge(1-o(1))\|f\|\), uniformly on the spectral window. Since \(T_h\) is an isometry, \(\|K_h f\|^2=\|f\|^2-\|T_h^* f\|^2\). This proves (6).

For a fixed state in the weak endpoint kernel at \(t_0\), the exact bulk state \(\psi(c-h)\) belongs to \(\operatorname{Ran}K_h\) by strict composition and the definition of the endpoint. Taking adjoints in (6) proves
\[
         \|\mathbf 1_{\{W\le C/h\}}\psi(c-h)\|\longrightarrow0
                      \qquad\text{for every fixed }C>0 .              \tag{7}
\]
Equations (5) and (7) constrain every fixed element of the weak endpoint kernel. Its outer-scale states can concentrate only along the known two-ray geometry. A proof that the two corrected oscillator families exhaust the kernel still requires control on the intermediate scales or a finer localization in the high-radius moving wells.

## A logarithmically growing excluded window

The fixed-window estimate strengthens to an operator-norm exclusion on a larger occupation window. For some \(\nu_*>0\), independent of the order of the estimate,
\[
 \left\|K_h\,\mathbf1_{\{W\le \nu_*h^{-1}\log(1/h)\}}\right\|
                    \le C_m h^m\quad\text{for every fixed }m>0.       \tag{8}
\]
The growing-time argument uses an energy component in the variational equation. It works through zero transverse amplitude and with both critical rays. The two-standing logarithmic theorem used a polar coordinate for its one transverse pair. [Two-standing logarithmic exclusion](https://github.com/the-omega-institute/trureturing-experiments/blob/f8562607e2727037f975783a35aae9efe4290cc3/experiments/quantum-geometry/radiation-critical-logarithmic-scale/README.md)

Set \(T=\nu\log(1/h)\), \(R^2=T/h\), and \(\hbar=R^{-2}\), with \(\nu\) to be fixed small. Scale every physical canonical letter by \(R\) and write \(s=R^2(t-c+h)\). In \(i\hbar\partial_s\) on \(0\le s\le T\), the exact scaled symbol is \(P_h(s,Z)=R^{-4}A(c-h+\hbar s,RZ)\). It equals \(-p_c(Z)\) plus quartic coefficients \(O(h)\), cubic coefficients \(O(\sqrt\hbar)\), and lower coefficients \(O(\hbar)\), \(O(\hbar^{3/2})\), \(O(\hbar^2)\). Its coefficient derivatives in \(s\) have the same bounds and an extra \(\hbar\) for each derivative of the original smooth coefficient. The derivative of the quartic difference in \(s\) is \(O(\hbar)\).

Fix an initial compact phase-space set, slightly larger than the scaled occupation support, and a bound \(E_0\) for its nonnegative critical energy \(p_c\). On each sufficiently small cone about a critical oriented ray, \(p_c\asymp |Z|^2|\zeta|^2\) and \(|\nabla p_c|\le C |Z|^2|\zeta|\), where \(\zeta\) is normal to the ray in its linear coordinates. The gradient estimate is termwise because the critical polynomial has at least two normal letters in each term. Off these cones the angular gap gives \(p_c\ge c |Z|^4\). Consequently \(|\nabla p_c|\le C|Z|\sqrt{p_c}\) globally. Use a compact extension equal to the full \(P_h\) on the ball of radius \(L_h/2\), where \(L_h=L_0e^{C_0T}\). On a possible first-exit interval assume \(p_c\le E_0+1\) and \(|Z|\le L_h/2\). The actual perturbation to the vector field on this ball is bounded by
\[
 C(hL_h^3+\sqrt\hbar L_h^2+\hbar L_h+\hbar^{3/2}).
\]
The critical energy derivative is bounded by this expression times \(CL_h\), by cancellation of the critical Hamilton bracket. If \(4C_0\nu<1\) and \(3C_0\nu<1/2\), its integral over \(T\) tends to zero. The velocity is at most \(C(1+|Z|)\) on the same bootstrap interval. Take \(L_0,C_0\) large enough for the resulting exponential radius estimate to stay below \(L_h/2\), then decrease \(\nu\) as required. Both inequalities are strict, so the flow from the larger initial compact is within the unmodified actual symbol and \(p_c\) stays bounded throughout the interval.

### Variational estimate without polar coordinates

Within each of the four large-radius end cones, choose its fixed linear symplectic chart and reflect \((x,\eta)\) if necessary to take \(x>0\). The Hessian completion fixes the ray and removes the critical \(x^2\eta U\) row. Write \(q=\log x,\ p=x\eta,\ V=xU\), and express the complete scaled symbol as
\[
 {\cal H}(s,q,p,U)=A_0(s,q,p)+I(s,q,p,V),
 \qquad I=B_0(V)+E(s,q,p,V).
\]
Here \(A_0\) collects all terms independent of \(V\), and \(B_0\) is the critical transverse quadratic for the forward sign. Its negative is positive definite. On the energy tube \(p,V\) are uniformly bounded, and the derivatives of every fixed order in \(q,p\) of \(A_0\) are bounded. The pure critical longitudinal terms are \(a_0p^2+a_1x^{-2}p^3+a_2x^{-4}p^4\). The other pure terms have the larger of the bounds \(O(hx^4)\) and \(O(\sqrt\hbar x^3)\), which are uniformly small. At bounded \(p,V\) in the cone, every fixed derivative of \(E\) in \(q,p,V\), including its first explicit \(s\) derivative and derivatives of that, obeys
\[
                        |\partial^\alpha E|\le C_\alpha x^{-2}.
\]
Indeed the possibly large quartic \(x^3U\) row has coefficient \(O(h)\) and becomes \(O(hx^2 V)\). The critical \(x^2\eta U\) row vanishes and its variation costs \(O(hpV)\). The \(x^2 U^2\) variation costs \(O(h|V|^2)\), and the remaining critical quartic terms with \(U\) have at most one \(x\), hence cost \(O(x^{-2})\). The largest cubic term with transverse dependence is \(O(\sqrt\hbar x^2 U)=O(\sqrt\hbar x V)\). The lower transverse terms are smaller. These bounds, and their stated derivatives, follow from \(hL_h^4+\sqrt\hbar L_h^3\to0\) and \(\hbar\le h\) for \(T\ge1\). No transverse parity is used.

The finite-dimensional equations are exact on this chart:
\[
 \begin{split}
 q' &= A_{0,p}+ I_p,\\
 p' &=-A_{0,q}-2I+e_1,\qquad e_1=-I_q-V\cdot I_V+2I,\\
 V' &=q'V+x^2\mathbb J I_V,\\
 I' &=2q'I+e_2,\qquad
 e_2=I_s+I_q q'+I_p p'+q'(V\cdot I_V-2I).
 \end{split}                                                       \tag{9}
\]
The \(I'\) formula uses \(I_V\cdot\mathbb J I_V=0\) before taking derivatives. Both \(e_1,e_2\) satisfy the same differentiated \(O(x^{-2})\) bounds as \(E\). In the second formula the \(q\) differentiation is at fixed \(p,V\). The term \(V\cdot I_V\) accounts for differentiating \(V=xU\) at fixed \(U\).

Consider the variation norm obtained from the Euclidean norm of \((\delta q,\delta p,\delta I)\) and the norm of \(x^{-2}\delta V\) in the fixed positive definite matrix of \(-B_0\). This is a norm on the actual physical tangent vector, although \(\delta I\) is expressed in terms of \(\delta q,\delta p,\delta V\). It is uniformly equivalent to the Euclidean tangent norm up to factors \(C(1+x)\) in both directions. In fact \(\delta V=x\,\delta U+U\,\delta x\), \(\delta q=\delta x/x\), and \(\delta p=x\,\delta\eta+\eta\,\delta x\); use bounded \(p,V\), \(I_q,I_p=O(x^{-2})\), and bounded \(I_V\). In the inverse conversion \(\delta U=x^{-1}\delta V-U\delta q\), giving the largest factor \(x\), and the other two inversions have that bound as well.

The first, second and fourth equations in (9) bound the derivatives of the first three tangent components by a fixed constant times the variation norm. For the \(V\) derivatives of their residuals use \(O(x^{-2})\), exactly the inverse of the weighted tangent factor. In differentiating the last component \(x^{-2}\delta V\), the large term \(x^2\mathbb J\operatorname{Hess} B_0\) acting on that component is skew for the chosen positive definite matrix. It gives zero in the squared norm derivative. All other coefficients there are bounded. The term \(x^2\mathbb J E_{VV}\) is \(O(1)\). A \(\delta q\) derivative of the factor \(x^2\) becomes \(2\mathbb J I_V\delta q\) after the weight, and is bounded. The derivatives of the scalar \(q'\) have the bounds just proved, and differentiating \(x^{-2}\) contributes \(-2q'\) to its relative derivative. Thus the squared variation norm has time derivative in absolute value at most a fixed constant times itself, uniformly in each cone. This proves the tangent estimate including \(V=0\).

At large radius the energy bound prevents reaching any conical transition, since the complement of slightly smaller cones has a positive angular gap. Blend the cone norms with the Euclidean norm using fixed smooth cutoffs in radius and angle. On the actual tube their transitions occur in a fixed bounded phase region, where the norms, their derivatives along the flow and the ordinary linearized coefficients are uniformly bounded. The four cones are disjoint there or their norms have uniformly bounded overlap in the bounded region. The blended norm therefore has the same differential estimate globally on the tube. Conversion at the two endpoints costs at most \(C(1+L_h)^2\), so the first variational fundamental and its inverse are bounded by \(C e^{A_1 T}\).

Higher derivatives of the original vector field on the whole tube are bounded by \(C_j e^{A_2T}\), with a single \(A_2\), since the field is polynomial of degree at most three and the compact extension agrees with it on an open neighborhood of the tube. The \(k\)-th variational equation uses the same homogeneous fundamental. Its source terms contain a higher field derivative and a product of \(\ell\ge2\) lower variations of total order \(k\). If the lower variations cost \(e^{A(2j-1)T}\), the product costs at most \(e^{A(2k-2)T}\). Absorb the field derivative, the fundamental and the length \(T\) by taking \(A\ge A_1+A_2+1\). Induction gives
\[
                      \|D^k\Phi_h(s,r)\|\le C_k e^{A(2k-1)T}.
\]
The estimate holds for both time orders. The rate \(A\) is independent of the fixed derivative order \(k\).

### Transport and the operator estimate

Transport nested scalar cutoffs along this compactly extended actual flow. Their derivative bounds have the form \(|\partial^\alpha\chi_h|\le C_\alpha h^{-\theta|\alpha|}\), with \(\theta=2A\nu\). The extended generator symbol has bounds \(C_\alpha h^{-\mu}\) on every fixed derivative with \(\mu=4C_0\nu\). Choose \(\nu\) small enough also for \(6\theta+\mu<1\). Under the common phase-space dilation by \(h^\theta\) the Weyl products use the parameter \(\hbar h^{-2\theta}\). The finite Weyl expansion thus has arbitrarily high-order remainders by adding terms, and its separated-support products remain arbitrarily small even with a finite number of fixed polynomial graph factors.

For a transported exterior cutoff \(b_\ell=1-\chi_\ell\), the leading Poisson derivative cancels exactly. The first divided Weyl error is of size \(O(h^\gamma)\), where \(\gamma=2-6\theta-\mu>1\). All retained terms of the Heisenberg derivative of \(b_\ell^{w*}b_\ell^w\) are supported on the transition where the preceding exterior cutoff is one. To justify this assertion, start with the Weyl expansion for the divided derivative of \(b_\ell^w\), whose terms contain a positive-order derivative of \(b_\ell\). Multiply by \(b_\ell^w\) and its adjoint using the finite product with the same derivative class. Every retained term still contains such a derivative. Insert cutoffs before and after these terms that are equal to one on a neighborhood of the transition and supported where \(b_{\ell-1}=1\). The finite separated terms vanish identically and the remaining errors are arbitrary-order. It follows that, for the compact extended unitary evolved state \(w(s)\),
\[
 \left|\tfrac{d}{ds}\|b_\ell^w(s)w(s)\|^2\right|
  \le C_\ell h^\gamma\|b_{\ell-1}^w(s)w(s)\|^2
                                +O(h^M)\|w(0)\|^2 .
\]
The nesting and its margins are transported along the diffeomorphism. Transport an intermediate smooth guard between each transition and the outer edge of its plateau. The transported guard has gradient bounded by \(C h^{-	heta}\), so points on its zero and one plateaus have separation at least \(c h^	heta\). The initial exterior action is arbitrary-order small on the localized input. Iterating this inequality over length \(T\) gives any desired final norm power by taking a finite number of layers. The same holds in a fixed graph norm by interpolation. Indeed fixed powers of the scaled oscillator have polynomial-in-\(h^{-1}\) bounds along the extended evolution, from their finite commutator expansion with its compact symbol and variation of constants. The exterior observables preserve those graph norms with polynomial bounds as well. A sufficiently high unweighted power and a higher fixed moment give the desired weighted estimate. This proves the compact transport statement at this growing time with constants uniform on the entire initial low-occupation subspace.

The initial spectral window \(W\le\nu_*h^{-1}\log(1/h)\) lies in one fixed scaled compact support with a positive plateau margin, by taking \(\nu_*>0\) proportional to \(\nu\). The initial oscillator elliptic localization used in (6) applies with parameter \(\hbar\). Its eigenfunction count \(O(\hbar^{-4})\) is absorbed by taking enough terms. The extended unitary trajectory has arbitrary-order residual for the full generator in divided norm, since that generator and the compact extension coincide on a neighborhood of the final transported inside cutoffs. For this multiplication, the polynomial generator has a finite Weyl expansion and the compact extension has an arbitrarily long one. Their difference on an inside cutoff has all coefficients through that order zero. Outside the tube use the weighted exterior estimate. The factors \(\hbar^{-1}\) and interval length \(T\) only consume fixed powers. Thus Duhamel on strict precritical intervals and the actual weak endpoint give \(\|T_h^*f\|\ge (1-C_M h^M)\|f\|\) for each desired \(M\), uniformly on this spectral window. The exact projection identity of (6) yields (8) after increasing \(M\). This argument uses the full real polynomial with bounded coefficients and its actual unitary evolution. The remaining occupation region extends up to order \(h^{-2}\) by (5).

## Replay

The standard-library verifier reconstructs the actual quartic and validates a strict quantitative lower margin for its critical Gram and four discounted-drift controls. It subtracts \(10^{-6}\) times the identity from each Gram and uses exact rational interval elimination. The critical Gram retains every product of either ray axis coordinate with its normal coordinates, as required by the mixed Hessian estimate. It also checks the radial moments and the weighted powers of every monomial row in the logarithmic-time argument. The occupation estimates follow from the written energy and transport proofs.

```sh
python ch39-radiation-four-standing-precritical-localization.py \
  --drift ../radiation-four-standing-positive-drift/ch39-radiation-four-standing-positive-drift.py \
  --critical ../radiation-three-standing-critical-geometry/ch39-radiation-three-standing-critical-geometry.py \
  --two ../radiation-two-standing-drift/ch39-radiation-two-standing-drift.py \
  --threshold ../radiation-four-standing-threshold/ch39-radiation-four-standing-threshold.py \
  --root-seed ../radiation-four-standing-threshold/root-seed.json \
  --gram-seed ../radiation-four-standing-threshold/gram-seed.json \
  --drift-seeds ../radiation-four-standing-positive-drift/drift-seeds.json
```
