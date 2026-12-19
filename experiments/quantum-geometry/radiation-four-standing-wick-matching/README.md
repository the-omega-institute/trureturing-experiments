# Small-amplitude Wick expansion of the completed four-standing dynamics

The completed four-standing coherent-state model has a positive realization whose small-amplitude expansion reproduces the radiation Wick cubic and quartic in the curvature oscillator convention. A compact correction implements that ordering and leaves the high-amplitude exact cones intact after rescaling. On finite Hermite inputs the exact propagator, after removal of the homogeneous phase, has a controlled expansion through second order in the interaction amplitude.

## Fixed canonical coordinates and the two ordering rules

Use the fixed raw canonical chart \(z\in\mathbb R^8\) and the completed exact symbols \(F_t\) of the unitary crossing construction, with the conformal clock on a compact interval \(I\) containing the four-standing threshold. The fixed coherent states have unit oscillator covariance. The completion is positive, has a uniform exponential upper bound, and is relatively Lipschitz in time:
\[
  F_t\ge c>0,\qquad F_t(z)\le C e^{B|z|},\qquad
  |F_t(z)-F_s(z)|\le C|t-s|F_s(z).
\]
It agrees with the exact ADM energy on a fixed neighborhood of the origin and on four smaller cones at sufficiently large radii. [Completed exact-symbol unitary crossing](https://github.com/the-omega-institute/trureturing-experiments/blob/3cb1bd582e7d147e1857047ec72d237c165127b8/experiments/quantum-geometry/radiation-four-standing-coherent-crossing/README.md)

Write \(P_{k,t}\) for the raw homogeneous Hamiltonian coefficients through degree four. The exact small-trace construction and the finite Fourier residual give, uniformly for \(t\in I\) and sufficiently small \(w\),
\[
    F_t(w)=\sum_{k=0}^4P_{k,t}(w)+O(|w|^5).
\]
In detail, substitute the four-degree trace polynomial in the exact density. On a fixed small ball of finite-mode coefficients the resulting residual is \(O(|w|^5)\) in the uniform norm. At extrema of the difference from the exact trace the slopes coincide, and the trace derivative of the exact constraint is bounded away from zero there. This bounds the trace error and hence the integrated energy. The coefficients are smooth in \(t\) by their finite recurrence. The first-order trace has zero spatial mean in the retained nonzero standing modes, so \(P_{1,t}=0\). [Quartic constraint and uniform Taylor residual](https://github.com/the-omega-institute/trureturing-experiments/blob/3c5167241d8781eb5fc4d76409361b7f7b03894c/experiments/quantum-geometry/marked-radiation-quartic-jet/README.md) · [Four-standing coefficients](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md)

Let \(z=S_t\zeta\) denote the linear symplectic identification from the curvature oscillator variables \(\zeta\) to the raw variables. It is smooth on \(I\). Wick below means the normal ordering in \(\zeta\) used for the four-standing cubic and quartic. With \(G_t=S_t S_t^{\mathsf T}\), put \(\Delta_{G_t}=\sum_{i,j}(G_t)_{ij}\partial_{z_i}\partial_{z_j}\). Transporting Wick ordering to the raw representation gives Weyl symbol \(e^{-\Delta_{G_t}/4}P_{k,t}\). Indeed the polynomial normal-order contractions in unit quadratures have Weyl symbol \(e^{-\Delta/4}(P_{k,t}\circ S_t)\), and Weyl quantization is metaplectically covariant. In the raw coherent-state rule, an anti-Wick symbol \(B\) of polynomial growth has Weyl symbol \(e^{\Delta/4}B\) by Gaussian convolution. All heat expressions on polynomials here are finite sums. Thus the raw anti-Wick polynomial that realizes the target Wick operator has symbol
\[
             E_{k,t}=e^{-(\Delta+\Delta_{G_t})/4}P_{k,t}.
\]
[Curvature oscillator coordinates and their quadratic connection](https://github.com/the-omega-institute/trureturing-experiments/blob/2603adebb73a584af8c06a4dc137710ed907ce18/experiments/quantum-geometry/radiation-four-standing-positive-drift/README.md)

## Positive generator and a uniform occupation estimate

Take a fixed real cutoff \(0\le\chi\le1\) supported inside the raw reference neighborhood, equal to one on \(|w|\le r_0\). For sufficiently small amplitude \(\epsilon>0\) define
\[
  F_{\epsilon,t}(z)=F_t(\epsilon z)+
      \chi(\epsilon z)\sum_{k=2}^4\epsilon^k(E_{k,t}-P_{k,t})(z).
\]
The correction and its time derivative are \(O(\epsilon^2)\) uniformly in \(z,t\). For each term with \(j\ge1\) contractions, homogeneity rewrites its coefficient as \(\epsilon^{2j}\) times a fixed polynomial in \(\epsilon z\), with uniformly bounded coefficients and time derivatives on the cutoff support. Thus \(F_{\epsilon,t}\ge c/2\) and obeys the common-domain and relative time bounds of the exact crossing construction for each fixed \(\epsilon\). It matches \(F_t(\epsilon z)\) wherever \(\epsilon z\) is outside the cutoff support, including all four agreeing high-amplitude cones. Amplitude rescaling is an explicit change of the classical symbol in these fixed coordinates.

Write \(A_\epsilon(t)\) for its positive form operator, \(\mathcal C\) for the coherent-state transform, and \(Q_k(t)=(e^{-\Delta_{G_t}/4}P_{k,t})^w\). The difference of symbol rows
\[
 \mathcal R_{\epsilon,t}(z)=F_{\epsilon,t}(z)-\sum_{k=0}^4\epsilon^k E_{k,t}(z)
\]
is bounded by \(C\epsilon^5|z|^5\) for \(|z|\le r_0/\epsilon\). Outside this region it has the bound \(C(1+|z|^4)e^{B\epsilon |z|}\) for \(0<\epsilon\le1\). On finite Hermite vectors the operator remainder is \(\mathcal C^*\mathcal R_{\epsilon,t}\mathcal C\), with multiplication by the symbol between the two coherent-state maps.

Let \(\Pi_N\) be the raw oscillator projection onto total occupation at most \(N\). The radial coherent measure of each normalized total-occupation \(n\) state gives the Gamma law of shape \(n+4\) and scale one for \(x=|z|^2/2\). This follows by writing the coherent coefficient as a homogeneous degree-\(n\) Bargmann polynomial times the Gaussian and taking radial integrals. The angular integral makes the radial form diagonal in total occupation. Therefore \(\int |z|^{10}|\mathcal C\Pi_N f|^2\,d\mu\le 32(N+4)(N+5)(N+6)(N+7)(N+8)\|f\|^2\). For the exterior estimate use \(|\mathcal R_{\epsilon,t}|^2\le C e^{x/4}\) and on \(x\ge r_0^2/(2\epsilon^2)\) majorize this by \(C e^{-r_0^2/(8\epsilon^2)}e^{x/2}\). Its Gamma expectation is bounded by \(C e^{-r_0^2/(8\epsilon^2)}2^{N+4}\). Thus there are constants \(d,d'>0\) such that for \(N\le d\epsilon^{-2}\),
\[
 \left\|\left(A_\epsilon(t)-\sum_{k=0}^4\epsilon^k Q_k(t)\right)\Pi_N\right\|
 \le C\epsilon^5(1+N)^{5/2}+C e^{-d'/\epsilon^2}.
\]
The estimate is uniform for \(t\in I\) and tends to zero whenever \(\epsilon^2(1+N)\to0\).

## Propagation through order two in the interaction

Remove \(P_{0,t}\) and divide the Hamiltonian by \(\epsilon^2\). Let \(\mathcal U_\epsilon(t,s)\) be the resulting unitary, defined by the same form evolution with an added scalar phase. In the raw representation the retained generators are \(Q_2(t)+\epsilon Q_3(t)+\epsilon^2 Q_4(t)\). The quadratic \(Q_2(t)\) differs from the Weyl quantization of \(P_{2,t}\) by a scalar. It has a unitary propagator \(\mathcal U_2\) given by the metaplectic lift of its time-dependent linear Hamiltonian flow and that scalar phase. In the curvature oscillator representation the time-dependent metaplectic change adds the usual quadratic connection. Together with \(P_{2,t}\) this yields the free sound Hamiltonian. A possible scalar difference from the chosen free normal ordering only changes the overall phase. The \(\epsilon Q_3,\epsilon^2 Q_4\) rows become exactly the stated cubic and quartic Wick interactions under the same change. [Free sound generator and Wick prescription](https://github.com/the-omega-institute/trureturing-experiments/blob/e7a7c0e4e949e9ef99af357225b099f3849e362d/experiments/quantum-geometry/radiation-two-standing-drift/README.md)

For a fixed finite Hermite vector \(f\), set
\[
 \begin{aligned}
 v_0(t,s)&=\mathcal U_2(t,s)f,\\
 v_1(t,s)&=-i\int_s^t\mathcal U_2(t,r)Q_3(r)v_0(r,s)\,dr,\\
 v_2(t,s)&=-i\int_s^t\mathcal U_2(t,r)
                  \bigl(Q_3(r)v_1(r,s)+Q_4(r)v_0(r,s)\bigr)\,dr.
 \end{aligned}
\]
These formulas use oriented integrals for either order of \(s,t\). To bound the trial profiles, conjugate the polynomial factors to time \(s\) by \(\mathcal U_2\). Each remains a finite polynomial in the raw quadratures of degree at most its original degree, with uniformly bounded coefficients on \(I\), by metaplectic covariance and boundedness of the classical linear flow. Hence each \(v_j\) is \(\mathcal U_2(t,s)\) applied to a finite Hermite vector of bounded occupation and bounded coefficients. The coherent coefficients of these finitely excited Gaussian vectors are bounded uniformly in \(s,t\) by a polynomial times \(e^{-c'|z|^2}\). Indeed the compact family of linear symplectic maps sends the ground Gaussian to Gaussians of uniformly positive phase-space decay in their coherent overlaps. Differentiation or the finite creation operators gives the polynomial factors. The full symbol-error proof on this trial family then gives an \(O_f(\epsilon^5)\) bound in Hilbert norm on the unscaled generator error, by Gaussian dominance inside and outside the radius \(r_0/\epsilon\).

The derivative of \(v_0+\epsilon v_1+\epsilon^2 v_2\) cancels all terms through order two in the retained generators. The uncanceled products include \(\epsilon^3 Q_3v_2,\epsilon^3 Q_4v_1,\epsilon^4 Q_4v_2\), uniformly bounded by \(C_f\epsilon^3\), and the divided full symbol error has the same order. Each trial vector belongs to the operator domain, since multiplication of its coherent coefficient by the full exponential symbol is square integrable. Thus the tested Schrödinger equation and unitarity give the integrated residual estimate. In detail, pair the trial with an exact backward form-domain trajectory and differentiate the pairing in the common form space and its dual. The derivative is the Hilbert pairing against the bounded residual, so integration and density give Duhamel's bound. Consequently
\[
       \sup_{t,s\in I}
       \|\mathcal U_\epsilon(t,s)f-v_0(t,s)-\epsilon v_1(t,s)
                           -\epsilon^2v_2(t,s)\|
                          \le C_f\epsilon^3 .
\]
The controlled expansion is for the positive completed dynamics in the amplitude limit. It determines the perturbative cubic and quartic contributions without assigning a global propagator to the truncated polynomial.

## Replay

The standard-library replay checks the two Gaussian ordering rules on monomials, the four-mode occupation moment and the finite time-ordered cancellation through degree two. The operator and propagation estimates follow from the written proof.

`python3 ch39-radiation-four-standing-wick-matching.py`
