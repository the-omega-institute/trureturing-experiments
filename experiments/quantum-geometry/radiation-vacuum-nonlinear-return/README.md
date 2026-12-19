# Exact compact conformal returns in the radiation vacuum

Consider the spatially flat radiation metric \(g_0=(At)^2(-dt^2+dx^2)\), \(A>0\), in three spatial dimensions. Here \(t>0\) is conformal time. Let \(g=a(t,x)^2(-dt^2+dx^2)\), with \(a>0\) smooth and \(a-At\) compactly supported in \((a_1,b_1)\times\mathbb R^3\), \(0<a_1<b_1\). Transport the incoming conformal vacuum of the real massless minimally coupled field in each metric, with the same renormalization prescription. For \(t>b_1\), let \(\Delta\rho(t,x)\) be the difference of their renormalized energy densities measured by the same comoving observer. Then
\[
 \lim_{t\to\infty}\int_{\mathbb R^3}(At)^4\Delta\rho(t,x)\,dx
 =\hbar\int_{\mathbb R^3}\int_{\mathbb R^3}|p|\,|\beta(p,k)|^2\,dk\,dp .
\]
The right-hand side is finite and is strictly positive for every nonzero pulse \(a-At\). In particular, equality of the total comoving energy on an unbounded sequence of late slices forces \(a=At\) everywhere. This compares two transported vacua on metrics with the same late geometry. The previously derived first-variation result uses all-space readouts and applies at any infinite set of late times. [Linearized vacuum observation problem](https://github.com/the-omega-institute/trureturing-experiments/blob/af357c7056087a3f74aa5fb062b4603c4fdb3b46/experiments/quantum-geometry/radiation-spatial-trace-return/README.md)

## Scattering and mode bounds

Set \(\chi=a\phi\), \(P=\partial_t^2-\Delta\), and \(Q=(Pa)/a\). The equation for \(\chi\) is \((P-Q)\chi=0\), where \(Q\) extends smoothly by zero to all Minkowski time. Incoming and outgoing free waves are normalized by \(((2\pi)^3 2|k|)^{-1/2}\). Denote the outgoing positive and negative frequency blocks of Cauchy scattering from incoming positive frequency by \(\alpha\) and \(\beta\), using the equivalent annihilation-operator convention for the covariance formulas below. Complex conjugation and momentum relabeling between these conventions preserve all the estimates and \(\int |p||\beta(p,k)|^2\,dp\,dk\). Finite-time evolution is bounded on the free one-particle Cauchy space \(\dot H^{1/2}\oplus\dot H^{-1/2}\). Indeed the three-dimensional Sobolev embedding \(\dot H^{1/2}\hookrightarrow L^3\) gives \(|\int Qfg|\le\|Q\|_3\|f\|_3\|g\|_3\), and Duhamel's formula with Grönwall gives the bound in both time directions.

Write \(p_0=|p|\), \(k_0=|k|\). For every \(N\) there is \(C_N\) such that
\[
 \begin{aligned}
 |\beta(p,k)|&\le \frac{C_N}{\sqrt{p_0 k_0}}(1+p_0+k_0)^{-N},\\
 |(\alpha-I)(p,k)|&\le \frac{C_N}{\sqrt{p_0 k_0}}(1+|p_0-k_0|)^{-N},
 \qquad p_0,k_0>0.
 \end{aligned}
\]
To obtain these bounds, let \(U_k\) solve \((P-Q)U_k=0\) with the unnormalized incoming wave \(e^{i(k\cdot x-k_0t)}\). On the compact interaction region, expand \(U_k\) for \(k_0\ge1\) as this plane wave times \(1+\sum_{j=1}^J k_0^{-j}v_j\), plus a remainder. The transport equations cancel successive powers, with \((\partial_t+\widehat k\cdot\nabla)v_j=(P-Q)v_{j-1}/(2i)\) and zero incoming data for \(v_j\), \(v_0=1\). On the fixed interaction time interval, \(v_j\) with \(j\ge1\) have uniformly bounded spatial support and bounded derivatives uniformly in \(\widehat k\). The approximate wave has compact residual with \(C^m\) norm \(O(k_0^{m-J})\). The inhomogeneous Cauchy energy estimate, spatial Sobolev embedding and the equation for time derivatives give a remainder \(O(k_0^{C_m-J})\) for a fixed \(C_m\) in \(C^m\) on the interaction region. The fixed extra derivative count suffices since \(J\) is arbitrary. For \(k_0\le1\), solve for \(U_k\) minus its incident wave with bounded compact forcing \(Qe^{i(k\cdot x-k_0 t)}\); each fixed \(C^m\) norm is uniformly bounded there.

The Duhamel kernel for each scattered block is a constant phase times \((p_0 k_0)^{-1/2}\) times the integral of \(Q U_k\) against an unnormalized flat outgoing test wave. In the transport approximation, the time phases in that integral have frequencies \(p_0+k_0\) for \(\beta\) and \(p_0-k_0\) for \(\alpha-I\). Integration by parts in time gives the stated decay for these terms. For the remainder with \(p_0\le 2k_0\), its zeroth derivative bound suffices when \(J\) is large. With \(p_0>2k_0\), integrate the outgoing time exponential by parts \(N\) times and use the remainder's \(C^N\) bound with \(J\) larger than the fixed derivative loss. The same integrations use the uniform bounds for \(k_0\le1\). This proves both estimates, including an explicit integrable infrared weight in three dimensions. In particular \(\beta\) is Hilbert–Schmidt and \(|p|^{1/2}\beta\) is Hilbert–Schmidt. The first assertion also permits use of the free outgoing Fock representation via the bosonic implementability criterion. [Implementability for compact external interactions](https://doi.org/10.1016/0003-4916(79)90135-0)

## The integrated comoving energy

Use annihilation kernels \(n(p,p')=\langle b^\dagger(p')b(p)\rangle\) and \(m(p,p')=\langle b(p)b(p')\rangle\) in the transported incoming vacuum. These are \(\beta\beta^*\) and \(\alpha\beta^{\mathsf T}\). In the latter use \(\alpha=I+(\alpha-I)\). Each kernel is continuous away from the zero momenta and bounded by \(C_N(p_0p_0')^{-1/2}(1+p_0)^{-N}(1+p_0')^{-N}\) for every \(N\). For \(m\) this follows from the block bounds, the inequality \(1+p_0\le(1+|p_0-k_0|)(1+k_0)\), and local integrability of \(k_0^{-1}\,dk\). For \(n\) both factors already have rapid decay. All weights used below give integrable diagonal restrictions.

Let \(Z(t)=\int\Delta\langle\chi(t,x)^2\rangle\,dx\) with vacuum subtraction in the flat outgoing region. Changing the renormalized stress by any common local geometric terms has zero effect on its difference there. The observer's energy density comes from \(\tfrac12[(\partial_t\chi-\chi/t)^2+|\nabla\chi|^2]\) after multiplying by \((At)^4\). Therefore
\[
 \int (At)^4\Delta\rho(t,x)\,dx
  =H_{\mathrm{out}}-\frac{1}{2t}Z'(t)+\frac{1}{2t^2}Z(t).
\]
The integrated free energy \(H_{\mathrm{out}}=\hbar\int p_0 n(p,p)\,dp\) is time independent. In the plane-wave expansion the anomalous pair term in the free energy is proportional to \(-p_0 p_0'-p\cdot p'\), which vanishes on the diagonal \(p'=-p\) selected by spatial integration. The normal covariance gives \(p'=p\) and the stated positive energy. The Wick response is
\[
 Z(t)=\hbar\int_{\mathbb R^3}
     \frac{n(p,p)+\operatorname{Re}[e^{-2ip_0t}m(p,-p)]}{p_0}\,dp .
\]
The infrared bound for this integrand is \(O(p_0^{-2})\), and a time derivative gives an extra power of \(p_0\). Both \(Z\) and \(Z'\) are uniformly bounded at late times. This gives the stated limit without any pointwise time averaging.

For these spatial identities one may first integrate against \(e^{-|x|^2/R^2}\). In momentum variables this is an approximate identity at \(p'=p\) and \(p'=-p\). Each kernel after the free-field factors and the derivatives in the identity is bounded by \(C_N g(p)g(p')\) with \(g(p)=p_0^{-1}(1+p_0)^{-N}\in L^2\) for large \(N\). Removing a neighborhood of zero momentum and the large-momentum tail gives errors uniformly controlled by Young's inequality and Cauchy–Schwarz. The continuous kernels on the remaining compact annulus converge to their diagonal integrals. In position space the smooth diagonal and its local derivatives vanish outside the causal expansion of the interaction support at each fixed late time, since the local interacting and free fields coincide there by finite propagation. The cutoff therefore tends to the ordinary spatial integral.

## Vanishing particle production determines the metric

The nonnegative free energy can vanish only when \(\beta=0\) almost everywhere. The scattered kernels are continuous away from zero momenta by the Cauchy solution and the compact Duhamel pairing, so \(\beta\) then vanishes for all nonzero \(p,k\).

For each fixed incident \(k\ne0\) and unit outgoing direction \(\theta\), use the unnormalized pairing
\[
  G(\zeta)=\int e^{-i\zeta(t-\theta\cdot x)} Q(t,x)U_k(t,x)\,dt\,dx .
\]
It is entire in \(\zeta\) by compact spacetime support. For \(\zeta>0\), its value is the negative-frequency scattering amplitude at direction \(\theta\) up to the nonzero free-wave normalization. Thus \(G=0\) on a positive real interval and hence everywhere. At \(\zeta<0\) this same pairing gives the positive-frequency scattered amplitude, with the incident wave contribution already removed by the use of \(Q U_k\). This shows \(\alpha-I=0\), so the full real classical Cauchy scattering map agrees with free scattering. The zero-frequency point carries no extra component in the Cauchy Hilbert space, and the smooth compact Duhamel expression adds no zero-frequency distribution.

Apply Stefanov's uniqueness theorem for time-dependent scalar potentials to \(-Q\) and the zero potential. They have common bounded spatial support and satisfy the time growth assumptions because \(Q\) is compactly supported in time. The finite-time scattering operator exists, and its generalized scattering kernel in the translation representation is the kernel of the scattering operator minus identity. Thus the theorem gives \(Q=0\). Since \(P(a-At)=0\) and the incoming Cauchy data for \(a-At\) vanish, \(a=At\). [Stefanov, Theorem 1.1 and Proposition 3.2](https://www.math.purdue.edu/~stefanop/publications/Time_dependent_potentials.pdf)

If two semiclassical solutions are compared under these vacuum and geometric hypotheses, equality of their late classical total comoving energy on an unbounded sequence would make the quantum difference vanish there by the energy constraint. The limit then rules out a compact conformal return in this comparison, regardless of how a pulse depends on an amplitude parameter. The incoming vacuum on unadjusted radiation need not solve the unforced semiclassical system. The exact mixed Gaussian background has a different incoming particle covariance, so the positive outgoing vacuum energy used here does not establish a return obstruction for that state.

## Replay

The standard-library replay checks the off-pulse energy identity and the cancellation of anomalous free-energy terms for opposite spatial momenta. It then computes a nonzero first derivative of the pair-creation amplitude independently in two integral forms for a compact conformal pulse. Smooth Cauchy dependence implies that this fixture produces pairs at sufficiently small nonzero amplitude. The proof above controls arbitrary finite amplitude by scattering uniqueness.

For the fixture take \(a=At[1+\lambda f(t)h(x)]\), with a real nonnegative compact spatial bump \(h\) of integral one and \(f=\exp[-1/((t-2)(3-t))]\) on \((2,3)\), extended by zero. At opposite spatial momenta of magnitude \(1/8\), the spatial integral of \(\Delta h\) is zero, and the time pairing for the first derivative is \(\int e^{-i\omega t}(f''+2f'/t)\,dt\), \(\omega=1/4\). Its real part is strictly positive by integration by parts. The resulting real integrand is \(f[(-\omega^2+2/t^2)\cos(\omega t)+(2\omega/t)\sin(\omega t)]\), with both terms positive on \((2,3)\). The quadrature replays this coefficient.

Supply the pinned vacuum stress README as the input.

```sh
python3 ch39-radiation-vacuum-nonlinear-return.py vacuum.md
```
