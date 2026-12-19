# Demodulated shell traces and the dynamic hard-occupation wall

Use the actual one-standing-mode quartic of the inversion-even marked ADM radiation model in its fixed linear curvature oscillator chart, with the positive free oscillator and pure degree-four Wick term at nonzero real coupling. Work on a compact interval strictly in the first postcritical regime, sufficiently close to its first threshold \(X_1\). As in the earlier occupation-wall analysis, each parity recurrence has two simple unit roots and, in the width-two case, a nonunit reciprocal-conjugate pair. The derivative of the gap between the two unit-root angles is bounded away from zero on the chosen interval. The bandwidth is fixed there. [Quartic classification](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md) · [Occupation-wall analysis](https://github.com/the-omega-institute/trureturing-experiments/blob/b90a5b6188ce1cc11461768253736d0da2fe96ce/experiments/quantum-geometry/radiation-occupation-wall/README.md) · [Uniform frozen wall and temporal averaging](https://github.com/the-omega-institute/trureturing-experiments/issues/2461) · [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2465)

The dynamic boundary distributions of any joint weak Galerkin limit can be recovered from moving-root demodulated occupation-shell averages. The actual finite hard wall relates its incoming and outgoing linear boundary quantities by a rapidly moving phase, modulo a distributional error tending to zero. For width two, a localized, phase-modulated growing-root test removes the fast component from the two-row wall relation. Its exponent cancels the order of the time-dependent modulation in its Schrödinger residual.

If the outgoing finite-wall quantities are precompact in local \(L^1\) in time, the rapidly moving phase makes the limiting incoming distribution vanish. This is a sufficient condition on the actual hard occupation sections. The required compactness and the resulting relation to the squared norm flux remain open.

## The moving occupation tests

Use one parity sector \(n=2k+\varepsilon\), \(\varepsilon\in\{0,1\}\), with recurrence
\[
 (J(t)u)_k=\sum_{j=-m}^m A_j(t,k)u_{k+j},\qquad
 A_{-j}(t,k)=\overline{A_j(t,k-j)},\qquad m=1\ \text{or}\ 2 .
\]
The quartic monomials give uniformly on the given compact time interval \(I\)
\[
 A_j(t,k)=\alpha_j(t)k^2+\beta_j(t)k+O(1).
\]
These expansions and their fixed-order time derivatives follow by expanding the finite products of square roots of shifted occupation integers in the matrix entries. The functions \(\alpha_j,\beta_j\) are smooth. Put
\[
 P_t(\rho)=\sum_j\alpha_j\rho^j,\qquad
 Q_t(\rho)=\sum_j\beta_j\rho^j,\qquad p_t(\theta)=P_t(e^{i\theta}).
\]
The angular function is real, and its derivatives at the two unit roots have opposite signs. Let \(\rho_o=e^{i\theta_o}\) and \(\rho_i=e^{i\theta_i}\) denote the outgoing and incoming roots respectively, with \(p_t'(\theta_o)>0\) and \(p_t'(\theta_i)<0\). A prime on \(p_t\) means differentiation in the angular variable. The sign convention follows from the probability balance, in which a unit-root branch \(c\rho^k k^{-1+i\mu}\) contributes \(-p_t'(\theta)|c|^2\) to the derivative of the partial mass at its upper edge.

The coefficients of the recurrence and its smooth unit-root lifts have bounded derivatives on \(I\). The angular-gap derivative is bounded away from zero after choosing \(I\) sufficiently near \(X_1\) on its postcritical side. Indeed the two real projective slopes are born as a simple square-root splitting and the angular variable on each parity is twice the oscillator quadrature angle. The actual analytic principal coefficients allow a fixed-width interval with nonvanishing extreme coefficient, using width one when the extreme harmonic vanishes identically. All root separations, and the nonunit modulus gaps in width two, are then uniform on \(I\).

For \(j=o,i\) use the dynamic exponents and tests of the preceding boundary-distribution result
\[
 \mu_j=-\frac{\operatorname{Re}Q_t(\rho_j)}{p_t'(\theta_j)},
 \qquad
 \nu_j=\mu_j-\frac{\dot\theta_j}{p_t'(\theta_j)},
 \qquad
 \varphi_j(t,k)=\chi_0(k)\rho_j(t)^k k^{-1+i\nu_j(t)} .
\]
Here \(\chi_0\) is a fixed cutoff vanishing on a finite initial block and equal to one on the tail. Matrix symmetry gives
\(Q_t(\rho_j)-\overline{Q_t(\rho_j)}=2\rho_jP_t'(\rho_j)=-2ip_t'(\theta_j)\), so the exponent \(-1+i\nu_j\) makes the order \(k\) relative coefficient of the spatial recurrence equal to \(-k\dot\theta_j\), just as in \(i\partial_t\varphi_j\). The exact residual \(r_j=(J-i\partial_t)\varphi_j\) consequently satisfies the uniform tail estimate \(C(1+\log k)/k\). Both \(\varphi_j(t)\) and \(r_j(t)\) are continuous \(\ell^2\)-valued functions. [Dynamic boundary distributions](https://github.com/the-omega-institute/trureturing-experiments/issues/2463)

Let \(P_K\) project onto parity indices \(0,\ldots,K\). For a retained solution \(u_K\) of \(i\partial_tu_K=P_KJ(t)P_Ku_K\), with uniformly bounded norm, put
\[
 m_{j,K}=P_KJ(t)(1-P_K)\varphi_j,\qquad
 B_{j,K}(t)=\langle m_{j,K}(t),u_K(t)\rangle .
\]
The Hilbert product is antilinear in its first argument. The missing action \(m_{j,K}\) is supported on the last \(m\) retained rows. The exact finite identity is
\[
 i\partial_t\langle P_K\varphi_j,u_K\rangle
       =\langle P_Kr_j,u_K\rangle-B_{j,K}.
\]
All expressions in this identity are well defined using finite-band action, even when the individual full vectors \(J\varphi_j\) and \(\partial_t\varphi_j\) are outside \(\ell^2\).

Along any selected joint weak Galerkin subsequence, with fixed source vector and source time and weak trajectory \(u(t)\), this implies convergence of \(B_{j,K}\) in distributions to
\[
 B_j(t)=\langle r_j(t),u(t)\rangle-
                  i\partial_t\langle\varphi_j(t),u(t)\rangle.
\]
Indeed the pairings with \(\varphi_j(t)\) and \(r_j(t)\) converge uniformly by their compact continuous images in Hilbert space and the uniform weak convergence on fixed tests. The limiting trajectory is bounded and satisfies the forward Schrödinger equation against every finite occupation test. The construction uses only that weak limiting trajectory and these explicit tests. [Joint weak Galerkin dynamics](https://github.com/the-omega-institute/trureturing-experiments/blob/8e2d6b19d20e75f27d520b28017335cd6b963721/experiments/quantum-geometry/radiation-galerkin-weak-dynamics/README.md)

## Demodulated shell reconstruction

Choose a real smooth nonincreasing occupation cutoff \(\chi\) which equals one on \([0,1]\) and zero on \([2,\infty)\). Put \(\chi_L(k)=\chi(k/L)\). For a bounded weak finite-test solution \(u(t)\), define the demodulated shell mean for either unit root by
\[
 C_{j,L}(t)=
   \frac1L\sum_{k\ge1}[-\chi'(k/L)]\,
     k^{1-i\nu_j(t)}e^{-ik\theta_j(t)}u_k(t).
\]
The derivative \(\chi'\) is that of the fixed scalar cutoff function. If a vector had the single normalized leading dynamic tail \(c(t)\rho_j^k k^{-1+i\nu_j(t)}\), this shell mean would tend to \(c(t)\) because the integral of \(-\chi'\) is one.

The actual weak identity on the smoothly truncated test \(\chi_L\varphi_j\) gives
\[
 i\partial_t\langle\chi_L\varphi_j,u\rangle
   =\langle\chi_L r_j,u\rangle+\langle[J,\chi_L]\varphi_j,u\rangle .
\]
The commutator in this equation has a direct asymptotic expression. Its nonzero rows are confined to a bounded bandwidth enlargement of \([L,2L]\). On these rows expand
\[
 \chi_L(k+l)-\chi_L(k)=\frac{l}{L}\chi'(k/L)+O(L^{-2}),
 \qquad
 \varphi_j(k+l)=\rho_j^l\varphi_j(k)(1+O(L^{-1}))
\]
for the finitely many shifts \(l\). The leading commutator row is
\[
 ([J,\chi_L]\varphi_j)_k
   =-i p_t'(\theta_j)\chi'(k/L)
                \frac{k}{L}\rho_j^k k^{i\nu_j}
       +O(L^{-1}) .
\]
Here \(\sum_l l\alpha_l\rho_j^l=\rho_j P_t'(\rho_j)=-ip_t'(\theta_j)\). For the error bound, each correction to the matrix entries is \(O(L)\) instead of \(O(L^2)\), each correction to the cutoff difference is \(O(L^{-2})\) instead of \(O(L^{-1})\), and each correction to the complex tail ratio is \(O(L^{-1})\) relative to the leading ratio. The tail itself is \(O(L^{-1})\). Therefore each row error is \(O(L^{-1})\) uniformly in time. The support has \(O(L)\) rows, so its \(\ell^2\) norm is \(O(L^{-1/2})\).

The antilinear first slot changes the sign of the \(i\) in this expression. Thus
\[
 \langle[J,\chi_L]\varphi_j,u\rangle
      =-i p_t'(\theta_j) C_{j,L}(t)+O(L^{-1/2})
\]
uniformly for the bounded weak solution. The truncation errors for the two tests satisfy
\[
 \|(1-\chi_L)\varphi_j\|\le C L^{-1/2},\qquad
 \|(1-\chi_L)r_j\|\le C(1+\log L)L^{-1/2}.
\]
These follow by summing the squared tail bounds \(C/k\) and \(C(1+\log k)/k\). Subtract the finite test identity from the definition of \(B_j\). It follows that
\[
 C_{j,L}\longrightarrow\frac{B_j}{i p_t'(\theta_j)}
                    \quad\text{in }\mathcal D'(I^\circ)
\]
as \(L\to\infty\). More quantitatively, after multiplication by \(i p_t'(\theta_j)\), the distributional pairing of the difference with a compactly supported smooth time test is bounded by
\[
 C L^{-1/2}(1+\log L)\|f\|_{L^1}
          +C L^{-1/2}\|f'\|_{L^1}.
\]
This uses the uniform Hilbert norm bound of the weak solution in the commutator and tail estimates and integrates the derivative of the scalar truncation error by parts. The factor \(p_t'(\theta_j)\) is smooth and bounded away from zero, so division by it is legitimate on distributions.

In particular the boundary distributions can be recovered by an actual shell measurement with the moving phase and logarithmic exponent. If additionally the scaled shell mass is bounded in time integral, then these distributions are functions of time with improved regularity. Cauchy-Schwarz on the shell gives
\[
 |C_{j,L}(t)|^2
          \le C L\sum_{L\le k\le2L}|u_k(t)|^2 .
\]
If the right-hand side has uniformly bounded integral along any sequence \(L\to\infty\), the shell means along that sequence have weakly convergent subsequences in \(L^2(I)\). Their distributional limit is the already identified \(B_j/(ip_t'(\theta_j))\), which therefore lies in \(L^2(I^\circ)\). This is a conditional boundary regularity criterion on the selected weak trajectory.

## The hard wall in width two

We now relate the actual two terminal rows of the finite occupation section. Write \(M=K+1\) and
\[
 d_j(t,K)=\rho_j(t)^M K^{i\nu_j(t)},\qquad j=o,i .
\]
For all sufficiently large \(K\), where \(\chi_0\) is already one, the missing-action rows are exactly
\[
 \begin{aligned}
 m_{j,K}(K-1)&=A_2(t,K-1)\varphi_j(t,M),\\
 m_{j,K}(K)&=A_1(t,K)\varphi_j(t,M)
                  +A_2(t,K)\varphi_j(t,M+1).
 \end{aligned}
\]
Factoring \(K d_j\) from these two rows gives the two-vector
\[
 V_{j,K}=\frac{m_{j,K}}{K d_j}
          =\binom{\alpha_2}{\alpha_1+\alpha_2\rho_j}
                      +O_{C^1(I)}(K^{-1}).
\]
In this formula the missing-action vector is identified with its last two entries. The coefficient at \(M\) divided by \(d_j/K\) is \((M/K)^{-1+i\nu_j}\), and the coefficient at \(M+1\) divided by \(d_j/K\) is \(\rho_j((M+1)/K)^{-1+i\nu_j}\). These identities and the entry expansions justify both the value and differentiated remainder. The factored vectors have no rapidly varying \(K\theta_j\) phase.

Let \(g(t)\) be the growing root of \(P_t\), with \(|g|>1\) uniformly on \(I\). It is simple and smoothly varying. Construct a localized auxiliary moving test which has the absolute phase \(d_i(t,K)\) of the incoming wall row. Define
\[
 \zeta(t)=-\frac{Q_t(g(t))+\dot\theta_i(t)}
                       {g(t)P_t'(g(t))},
\]
which may be complex. Choose a real smooth cutoff \(\chi_{\rm f}(x)\) that is zero for \(x\le1/2\) and one for \(x\ge3/4\). On the retained rows and their bandwidth enlargement define
\[
 \eta_{i,K}(t,k)=
   K^{-1} d_i(t,K)\,\chi_{\rm f}(k/K)\,
           g(t)^{\,k-M}(k/K)^{\zeta(t)},\qquad k\le K+2 .
\]
Set the initial zero values directly, and only use the displayed formula up to the last omitted rows needed for the retained recurrence. All its shifts in \(P_KJ\eta_{i,K}\) are therefore specified. Its retained norm is \(O(K^{-1})\), because the factor \(|g|^{k-M}\) decays geometrically into the retained bulk. The cutoff removes dependence on small indices.

The exponent \(\zeta\) cancels the derivative of the absolute incoming wall phase in the localized Schrödinger residual. For rows \(k\ge3K/4+2\) with \(k\le K\), the cutoff is one on every shifted entry. Since \(P_t(g)=0\), the standard recurrence expansion gives the relative spatial contribution
\[
 k\big(Q_t(g)+\zeta\,gP_t'(g)\big)+O(1)
              =-k\dot\theta_i+O(1).
\]
This expansion holds uniformly, including shifts up to \(K+2\), since all indices are comparable to \(K\). The relative time derivative of the auxiliary factor is
\[
 \frac{i\partial_t\eta_{i,K}}{\eta_{i,K}}
       =-M\dot\theta_i-\dot\nu_i\log K
          +i(k-M)\frac{\dot g}{g}
          +i\dot\zeta\log(k/K).
\]
The difference of the two relative leading terms is bounded by \(C(1+|k-M|+\log K)\). It follows that on these rows the absolute residual satisfies
\[
 |(J-i\partial_t)\eta_{i,K}(t,k)|
       \le \frac C K(1+|k-M|+\log K)e^{-c(M-k)}
\]
with \(c>0\) uniform. This is summable in squared norm with bound \(C(1+\log K)/K\). In the cutoff transition region \(K/2-2\le k\le3K/4+2\), every nonzero shifted tail value is exponentially small in \(K\). Matrix entries there grow at most quadratically, and time differentiation grows at most by a factor \(C(K+\log K)\), so the residual norm there is exponentially small as well (a fixed polynomial factor is absorbed into a smaller exponential rate). For the lower rows all terms vanish. Consequently
\[
 \|P_K\eta_{i,K}\|\le C K^{-1},\qquad
 \|P_K(J-i\partial_t)\eta_{i,K}\|
                    \le C(1+\log K)K^{-1}.
\]
In particular the modulation \(d_i(t,K)\), whose derivative can be of order \(K\), is included in the residual calculation.

Let \(m_{{\rm f},K}=P_KJ(t)(1-P_K)\eta_{i,K}\) be its missing-action vector. The two exact rows obey the same formulas as before using \(\eta_{i,K}(M),\eta_{i,K}(M+1)\) in place of the unit test. The first omitted value divided by \(d_i/K\) is \((M/K)^\zeta\), and the second is \(g((M+1)/K)^\zeta\). Thus
\[
 V_{{\rm f},K}=\frac{m_{{\rm f},K}}{K d_i}
     =\binom{\alpha_2}{\alpha_1+\alpha_2 g}+O_{C^1(I)}(K^{-1}).
\]
The limiting determinant of the outgoing and auxiliary columns is \(\alpha_2^2(g-\rho_o)\), bounded away from zero in modulus on \(I\). Hence they are independent for all sufficiently large \(K\). Solve the exact two-dimensional relation
\[
 V_{i,K}=\lambda_K V_{o,K}+\sigma_K V_{{\rm f},K}.
\]
The coefficients are uniformly bounded in \(C^1(I)\) by the matrix inversion formula and the uniform determinant bound. Their limiting values follow by comparing the two rows:
\[
 \lambda_K\longrightarrow\lambda(t)=\frac{g-\rho_i}{g-\rho_o},
 \qquad
 \sigma_K\longrightarrow\sigma(t)=\frac{\rho_i-\rho_o}{g-\rho_o}
\]
with uniform \(C^1\) error \(O(K^{-1})\). Thus the actual missing-action vectors have the exact relation
\[
 m_{i,K}=\lambda_K\,\frac{d_i}{d_o}\,m_{o,K}
                        +\sigma_K m_{{\rm f},K}.
\]
The limiting modulus of \(\lambda_K\) is nonzero because the growing root stays separated from both real rays.

The contribution of the auxiliary column to the boundary quantity tends to zero in distributions. Indeed using the exact finite Schrödinger identity with the moving test \(\sigma_K\eta_{i,K}\) gives
\[
 \begin{split}
 \overline{\sigma_K}\langle m_{{\rm f},K},u_K\rangle
   ={}&\langle P_K(J-i\partial_t)(\sigma_K\eta_{i,K}),u_K\rangle\\
      &{}-i\partial_t\langle P_K\sigma_K\eta_{i,K},u_K\rangle .
 \end{split}
\]
The derivative of \(\sigma_K\) is uniformly bounded, so the residual norm of the product is \(O((1+\log K)/K)\), and the retained test norm is \(O(K^{-1})\). The state has uniformly bounded norm. Integrating against any fixed compactly supported smooth time test proves an error of order \(O((1+\log K)/K)\) in local \(H^{-1}\) (equivalently, its pairings are bounded by this order times the time test's \(H^1\) norm on compact support). Combining with the antilinear missing-action relation gives
\[
 B_{i,K}-
 \overline{\lambda_K\frac{d_i}{d_o}} B_{o,K}
             \ \longrightarrow\ 0
             \quad\text{in }\mathcal D'(I^\circ).
\]
The explicit bound above also holds for this difference. The modulation of the auxiliary test is necessary for this estimate, because an unmodulated distributional fast-column estimate would have to survive multiplication by a phase whose derivative is of order \(K\).

For width one the only missing-action row is \(m_{j,K}(K)=A_1(t,K)\varphi_j(M)\). Factoring \(K d_j\) gives the scalar \(V_{j,K}=\alpha_1+O_{C^1}(K^{-1})\). Since \(\alpha_1\) is bounded away from zero in modulus, the exact relation is \(m_{i,K}=\lambda_K(d_i/d_o)m_{o,K}\) with \(\lambda_K=V_{i,K}/V_{o,K}\to1\) in \(C^1\). The boundary distribution relation then holds with zero error. Both bandwidths therefore have the asserted dynamic wall relation.

## A sufficient condition for zero incoming distribution

For either bandwidth the phase ratio in the exact relation is
\[
 \frac{d_i}{d_o}
   =\exp\!\left(iM(\theta_i-\theta_o)
                   +i(\nu_i-\nu_o)\log K\right).
\]
The derivative of its real phase has magnitude bounded below by \(cK\) for large \(K\) on \(I\), from the unit-root angular gap derivative. All coefficients have bounded derivatives on this compact strictly postcritical interval, and the phase has second derivative \(O(K)\). For every fixed \(L^1\) time amplitude of compact support, integration by parts for smooth approximations and then \(L^1\) density yield vanishing integrals against this phase or its complex conjugate.

Suppose, along the selected weak Galerkin subsequence, the outgoing linear boundary quantities \(B_{o,K}\) are precompact in \(L^1_{\rm loc}(I^\circ)\). On each fixed compact time support any further subsequence then has a subsubsequence with strong \(L^1\) convergence. Its limit represents \(B_o\) there by the already established distributional convergence. The corresponding \(\lambda_K\) factor converges uniformly, and the nonstationary phase lemma applied to the fixed limiting \(L^1\) amplitude shows
\[
 \overline{\lambda_K d_i/d_o}\,B_{o,K}
                      \longrightarrow0\quad\text{in }\mathcal D'(I^\circ).
\]
Indeed the replacement of \(B_{o,K}\) by its strong \(L^1\) limit contributes a vanishing error against any fixed bounded test. The same argument holds for every subsequence by precompactness. The dynamic wall relation thus forces \(B_i=0\) for that weak limiting trajectory.

The compactness condition is stronger than the negative Sobolev bounds previously proved for the individual finite-wall distributions. Distributional convergence of a sequence and nonstationarity of an independent multiplying phase cannot by themselves control the product when the sequence also oscillates. For instance a cutoff times the inverse of the moving phase can converge distributionally to zero, while multiplication by the phase restores the nonzero cutoff. The modulated growing-root construction controls its auxiliary contribution in distributions, while the unit-root phase product still requires additional time compactness or comparable information on the actual finite-wall quantities.

The conclusions apply directly to each parity sector of the radiation quartic. They identify dynamic traces from shell averages and a limiting one-way linear boundary condition under an explicit precompactness hypothesis. Determining that precompactness for the actual hard sections, connecting zero incoming distribution to the quadratic occupation flux, and proving the existence and uniqueness of the resulting nonautonomous limiting dynamics remain open.

## Replay

Run `python3 ch39-radiation-dynamic-wall-relation.py` with mpmath and the preceding dynamic-boundary-distribution replay in the sibling experiment directory. An optional path selects the same pinned source file. The script uses the actual Wick coefficients at $N_{\rm wave}=1$, canonical overall quartic factor $1/2$, and $t=0.3335$. It solves the two-row wall relation for both parity sectors and evaluates the residual in the last 100 retained rows of the exponentially localized auxiliary tail. Between parity cutoffs 1000 and 100000, the maximum difference of the two wall coefficients from their limiting expressions decreases from approximately 0.4840 to 0.004213. The localized residual norm decreases from approximately 418.4 to 6.901. The exact two-vector solve is checked at 60 decimal digit precision. The analytic estimate controls the full retained residual, including the cutoff transition, and gives its vanishing limit.
