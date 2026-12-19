# One-way dynamic boundary trace and its dissipation bound for radiation occupation dynamics

Consider the one-standing-mode radiation Hamiltonian of the inversion-even marked ADM model in its fixed curvature oscillator chart at nonzero real coupling. Its first postcritical regime contains two simple real projective characteristic directions. We work on a compact interval strictly inside the short postcritical region of the positive drift estimate. For every fixed source and Hilbert-space input let \(u(t)=V(t,s)\psi\) be the unique real weak Galerkin trajectory, and let \(\mu\) be its positive lower-shift dissipation measure. The preceding angular localization and orientation results imply that the scaled occupation defect measures are supported on the outgoing characteristic direction. [Complex-shift uniqueness](https://github.com/the-omega-institute/trureturing-experiments/issues/2476) · [Dissipation measure](https://github.com/the-omega-institute/trureturing-experiments/issues/2478) · [Angular localization](https://github.com/the-omega-institute/trureturing-experiments/issues/2481) · [Outgoing orientation](https://github.com/the-omega-institute/trureturing-experiments/issues/2484) · [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2486)

We prove that the incoming dynamic boundary distribution of the real weak trajectory vanishes. Its outgoing boundary distribution is a locally square-integrable function of time, with the squared trace intensity bounded by the positive dissipation measure. In the parity normalization used below this bound is
\[
 B_i=0,\qquad \frac{|B_o(t)|^2}{p_\theta(t,\theta_o(t))}\,dt\ \le\ d\mu(t).
\]
Here \(p_\theta(t,\theta_o(t))>0\) is the angular derivative of the principal parity recurrence polynomial. The statement uses the actual weak cutoff trajectory and requires neither a maximal-domain boundary trace nor strong time compactness of finite terminal occupation quantities. It leaves open the equality of the outgoing trace intensity and the full dissipation measure.

## Reparameterized generator and boundary tests

Use the real analytic time coordinate \(t\) and scalar phase of the complex-shift construction. In a fixed parity the physical occupation is \(n=2k+\varepsilon\), \(\varepsilon\in\{0,1\}\), with \(k\ge0\). Set \(W=1+\mathcal N\), so its parity multiplier is \(1+2k+\varepsilon\). The generator \(A(t)\) has a symmetric banded matrix in this basis with coefficients
\[
 A_l(t,k)=\alpha_l(t)k^2+\beta_l(t)k+O(1),\qquad
 (A(t)u)_k=\sum_{|l|\le m}A_l(t,k)u_{k+l},\quad m\le2 .
\]
The asymptotic expansion and its differentiated versions are uniform on any chosen compact time interval. This follows from the fixed polynomial Wick coefficients, the finite occupation square-root products, and the analytic time change. Missing negative-index rows are discarded.

Write
\[
 p(t,\theta)=\sum_l\alpha_l(t)e^{il\theta},\qquad
 Q(t,\rho)=\sum_l\beta_l(t)\rho^l .
\]
The real angular function \(p\) has two simple unit-root angles \(\theta_j(t)\), \(j=o,i\), labeled by \(p_\theta(t,\theta_o)>0>p_\theta(t,\theta_i)\). Put \(\rho_j=e^{i\theta_j}\). Subscripts on \(p\) denote partial derivatives at a fixed angle. The bounded form operator
\[
 B(t)=W^{-1}A(t)W^{-1}
\]
has principal high-occupation Laurent symbol \(b(t,\theta)=p(t,\theta)/4\). The factor four follows from the two weights \(1+2k+\varepsilon\) and \(1+2(k+l)+\varepsilon\), whose product has leading coefficient \(4k^2\). The positive drift bound \(B'(t)\ge c\,1\), \(c>0\), implies \(b_t\ge c\) by plane-wave tests on increasingly long high-index blocks. Hence \(p_t>0\) at both roots.

The dynamic test tails constructed in the earlier radiation wall analysis have exactly the same form for this generator. Define their logarithmic exponents and tails by
\[
 \nu_j(t)=-\frac{\operatorname{Re}Q(t,\rho_j(t))+\dot\theta_j(t)}
                           {p_\theta(t,\theta_j(t))},\qquad
 \varphi_j(t,k)=\chi_0(k)\rho_j(t)^k k^{-1+i\nu_j(t)} ,
\]
where the fixed initial mask \(\chi_0\) vanishes on a finite initial block and equals one at large indices. In particular the displayed power of \(k\) is only evaluated for \(k\ge1\). The residual
\[
 r_j=(A(t)-i\partial_t)\varphi_j
\]
is a continuous \(\ell^2\)-valued function of time, with large-index bound \(C(1+\log k)/k\). To verify this, the symmetry relation
\(\beta_{-l}=\overline{\beta_l}-2l\overline{\alpha_l}\)
implies that the spatial action divided by the tail has leading order \(k(\operatorname{Re}Q+p_\theta\nu_j)\) at the root. The time derivative divided by the tail is \(-k\dot\theta_j-\dot\nu_j\log k\) after multiplication by \(i\). The displayed choice of \(\nu_j\) therefore cancels the order-\(k\) residual. The bounded real scalar addition to \(A\) contributes only a lower order square-summable term.

The boundary distribution of a weak finite-test trajectory is
\[
 B_j=\langle r_j,u\rangle-i\partial_t\langle\varphi_j,u\rangle .
\]
We use the Hilbert product antilinear in its first variable. These tests agree with the earlier dynamic boundary distributions, now in the reparameterized time. [Dynamic boundary tests](https://github.com/the-omega-institute/trureturing-experiments/issues/2463)

## Complex-scale test identity

Let \(u_\delta(t)=U_\delta(t,s)\psi\) be the lower horizontal common-shift variational trajectory of \(A(t-i\delta)\), and \(v_\delta=\sqrt\delta W u_\delta\). On a compact forward interval in the drift region the preceding results give
\[
 \|u_\delta(t)\|\le\|\psi\|,\qquad
 u_\delta\to u\ \text{in }L^2_t(\mathcal H),\qquad
 \int\|v_\delta\|^2dt\le C\|\psi\|^2.
\]
We use the outgoing orientation result in the following form. For any compactly supported continuous time test \(g\) in the strictly postcritical forward interval and any continuous angular test \(f(t,\theta)\), the scaled angular measures have subsequential limits supported on \(\theta=\theta_o(t)\). Their weighted marginal is \(\mu\), with angular weight \(2b_t\). Since \(b_t>0\), this determines the outgoing angular measure and, in particular, implies the full-sequence time marginal limit
\[
 \lim_{\delta\downarrow0}\int g(t)\frac{p_t(t,\theta_o(t))}{2}
                           \|v_\delta(t)\|^2dt=\int g\,d\mu .
\tag{1}
\]
Indeed \(p_t/2=2b_t\), and every angular cluster measure has the same marginal with this positive weight. This is the only radial information needed below.

First choose a real smooth function \(\chi(t,x)\) of compact nonnegative radial support, with \(\chi(t,0)=1\). The support and derivatives can be taken uniform on any compact time interval used in a time test. Define the finite occupation test
\[
 q_{j,\delta}(t,k)=\chi(t,\delta k)\varphi_j(t,k).
\]
Since its support is finite for each fixed \(\delta>0\), its time-dependent weak test identity holds directly for the variational trajectory. Analytic Schwarz adjoint symmetry gives \(A(t-i\delta)^*=A(t+i\delta)\) on its finite test action. Consequently
\[
 i\partial_t\langle q_{j,\delta},u_\delta\rangle
       =\langle\chi(t,\delta k)r_j+E_{j,\delta},u_\delta\rangle ,
\]
where the missing residual is
\[
 E_{j,\delta}=[A(t),\chi(t,\delta k)]\varphi_j
     +(A(t+i\delta)-A(t))\chi(t,\delta k)\varphi_j
     -i(\partial_t\chi(t,\delta k))\varphi_j .
\tag{2}
\]
The sign of the time derivative term follows from the antilinearity of the test slot. The signs in the complex shift term follow from the adjoint, so the lower shift of the evolved vector produces an upper shift on the test.

Put
\[
 m_{j,\delta}=(\sqrt\delta W)^{-1}E_{j,\delta},\qquad
 e_{j,k}(t)=\rho_j(t)^k k^{i\nu_j(t)} .
\]
Then \(\langle E_{j,\delta},u_\delta\rangle=\langle m_{j,\delta},v_\delta\rangle\). Uniformly on the compact time interval,
\[
 m_{j,\delta}(t,k)
   =\frac{i\sqrt\delta}{2}\,
       e_{j,k}(t)
       [p_t(t,\theta_j)\chi(t,\delta k)
           -p_\theta(t,\theta_j)\partial_x\chi(t,\delta k)]
       +o_{\ell^2}(1) .
\tag{3}
\]
In the displayed leading vector take the value zero at \(k=0\). It makes no difference to the norm limit if a finite initial mask is additionally inserted.

Here are the error estimates. For all large \(k\), the shift ratios of the tail are \(\rho_j^l(1+l/k)^{-1+i\nu_j}\), and the logarithmic exponents are uniformly bounded. In the commutator of (2), the cutoff difference is \(\delta l\partial_x\chi+O(\delta^2)\). Multiplying this by \(A_l=\alpha_lk^2+O(k)\), using the tail ratio, then dividing by \(\sqrt\delta(1+2k+\varepsilon)\), gives the leading contribution
\[
 \frac{\sqrt\delta}{2}\,e_{j,k}\,\partial_x\chi
                  \sum_l l\alpha_l\rho_j^l
       =-\frac{i\sqrt\delta}{2}e_{j,k}p_\theta\partial_x\chi .
\]
The analytic shifted coefficient difference is
\(i\delta\partial_t\alpha_l k^2+O(\delta k+\delta^2 k^2)\).
The shift of the cutoff in this term changes it by \(O(\delta)\) relative to the leading radial factor. The result after the same normalization is \(i\sqrt\delta e_{j,k}p_t\chi/2\). In both estimates the large-row error is at most \(C\sqrt\delta(1/k+\delta)\) and is supported on \(k\le R/\delta+m\) for a fixed support radius \(R\). The sum of its squared magnitudes is \(O(\delta)\). The finitely many initial mask rows have normalized error \(O(\sqrt\delta)\) as well, since their coefficient and cutoff differences are \(O(\delta)\). Finally \(\partial_t\chi(t,0)=0\), so \(|\partial_t\chi(t,\delta k)|\le C\delta k\) on the radial support. The last term of (2) after normalization is thus at most \(C\sqrt\delta/k\) on large rows and \(O(\sqrt\delta)\) on fixed rows. It tends to zero in \(\ell^2\). This proves (3) and its uniform norm bound. The analytic coefficient expansion used here concerns the actual parity recurrence, including the scalar addition.

For any compactly supported smooth time test, the finite identity (2) can be integrated by parts in time. The approximations \(q_{j,\delta}\to\varphi_j\) and \(\chi(t,\delta k)r_j\to r_j\) hold strongly and uniformly in time, since these vectors have compact images in \(\ell^2\) and the bounded radial multiplier converges to the identity on each coordinate. The strong time-integrated convergence of \(u_\delta\) therefore gives
\[
 B_j=-\lim_{\delta\downarrow0}\langle m_{j,\delta},v_\delta\rangle
                   \quad\hbox{in distributions of time}.
\tag{4}
\]
This argument does not differentiate an infinite oscillatory tail in Hilbert norm. Each cutoff test is a finite vector. Its square-summable residual before cutting was established by the canceled leading coefficient.

## Vanishing incoming dynamic distribution

On any compact strictly postcritical time interval the characteristic angles are uniformly separated on the circle. Take the real degree-one Laurent angular function
\[
 f_i(t,\theta)=\frac{1-\cos(\theta-\theta_o(t))}
                      {1-\cos(\theta_i(t)-\theta_o(t))}.
\]
Its values on the two roots are one on the incoming root and zero on the outgoing root. Its coefficients are smooth and bounded on the interval. Let \(F_i(t)\) be its finite Laurent operator compressed to the occupation half-line. It is Hermitian.

The outgoing angular support of every scaled measure implies
\[
 \|F_i(t)v_\delta(t)\|_{L^2_t\mathcal H}\longrightarrow0
\]
locally in strictly postcritical time. Indeed on the zero-extended lattice the Fourier multiplier has squared norm equal to the angular measure tested against \(|f_i|^2\). This continuous test vanishes on all cluster measures. The half-line compression cannot increase that norm. Compact time localizations make the conclusion independent of endpoint atoms.

The normalized test \(m_{i,\delta}\) agrees asymptotically with its image under \(F_i(t)\). In fact its leading vector in (3) has the form
\(\sqrt\delta\,a(t,\delta k)e_{i,k}\) for a smooth compact radial amplitude \(a\). For any one of the finitely many shift operators, the difference between shifting that vector and multiplying it by its root shift value \(\rho_i^l\) has magnitude at most \(C\sqrt\delta(\delta+1/k)\) on large rows, by the amplitude derivative and the logarithmic power ratio. The omitted initial rows give only \(O(\sqrt\delta)\). These errors tend to zero in \(\ell^2\) with uniform time bounds. The Laurent sum then acts on this vector to leading order by \(f_i(t,\theta_i)=1\). Since \(F_i\) is uniformly bounded, the remainder of (3) obeys the same conclusion. Therefore
\[
 \|(F_i(t)-1)m_{i,\delta}(t)\|\longrightarrow0
\]
uniformly on compact time intervals. Use self-adjointness to transfer \(F_i\) to the state in (4). Cauchy-Schwarz in time, together with the bounded test and state norms and the two vanishing errors, proves \(B_i=0\) as a distribution. The conclusion holds on all compact subintervals of the strictly postcritical region.

## Sharp measure bound for the outgoing dynamic trace

For the outgoing root let \(p_t(t)\) and \(p_\theta(t)\) denote its positive partial time and angular derivatives. Put
\[
 \kappa(t)=2p_t(t)/p_\theta(t)>0 .
\]
These coefficients are smooth and bounded, with positive lower bounds on each compact strictly postcritical time interval. Choose a smooth radial cutoff \(\zeta(x)\) equal to one near zero and zero for \(x\ge2\). For fixed \(R>0\), take
\[
 \chi_R(t,x)=e^{-\kappa(t)x/2}\zeta(x/R).
\]
It is a valid finite-support test with \(\chi_R(t,0)=1\); its time derivative satisfies the condition used in (3). That formula and an ordinary Riemann sum yield
\[
 \lim_{\delta\downarrow0}\|m_{o,\delta}(t)\|^2
  =\frac14\int_0^\infty
      |p_t(t)\chi_R(t,x)-p_\theta(t)\partial_x\chi_R(t,x)|^2dx
  =:d_R(t)
\]
uniformly in time on the compact interval. Sending \(R\to\infty\) gives
\[
 d_R(t)\longrightarrow
      \frac14\int_0^\infty 4p_t(t)^2e^{-\kappa(t)x}dx
      =\frac{p_t(t)p_\theta(t)}2
\tag{5}
\]
uniformly there, by the exponential bound on the integrand and the cutoff derivative. The order of limits keeps every occupation test finite.

To get the sharp time measure estimate, let \(g\ge0\) be a smooth compactly supported time weight and \(h\) a smooth complex test. Apply Cauchy-Schwarz to (4), using the positive weight \(p_t/2\) on the scaled occupation vector and its inverse on the normalized test. This gives for every \(R\)
\[
 \left|\langle B_o,g h\rangle\right|^2
 \le
 \left(\int g(t)|h(t)|^2\frac{2d_R(t)}{p_t(t)}dt\right)
 \left(\int g(t)\,d\mu(t)\right).
\]
The state factor is precisely (1). Taking \(R\to\infty\) by (5) yields
\[
 \boxed{\quad
 \left|\langle B_o,g h\rangle\right|^2
 \le \left(\int g(t)|h(t)|^2p_\theta(t)dt\right)
      \left(\int g(t)\,d\mu(t)\right).\quad}
\tag{6}
\]
Here the distribution pairing may be taken linear in the test; any convention gives the same absolute-value bound.

Choose \(g=1\) on a fixed interior compact interval and take tests supported there. Since \(p_\theta\) is bounded, (6) identifies \(B_o\) with a function in \(L^2\) on that interval by the Hilbert-space duality theorem. This proves local square integrability. With that representative, (6) for arbitrary nonnegative \(g\), and density of smooth tests in the corresponding weighted \(L^2\) space, gives
\[
 \int g(t)\frac{|B_o(t)|^2}{p_\theta(t)}dt\le \int g\,d\mu .
\]
For example, approximate the dual test \(\overline{B_o}/p_\theta\) in \(L^2(gp_\theta dt)\) and use (6). This proves the claimed domination of positive measures. The coefficient is exactly the outgoing boundary flux normalization of the prior real shell reconstruction theorem.

The argument uses only the outgoing angular measure and its weighted time marginal. It imposes no radial profile shape on the scaled occupation state. Both incoming and outgoing conclusions apply separately to either parity and arbitrary fixed source input. The time tests are strictly after the source and within the region of two separated real roots.

## Original conformal-time variables

If the earlier conformal time is denoted \(\eta\), write \(\eta=\eta(t)\) for the inverse real time change and \(a(t)=d\eta/dt>0\). Then \(A(t)=a(t)H(\eta(t))+d t\,1\) with an additional scalar linear term. The principal and subleading parity symbols both multiply by \(a(t)\). The root time derivative multiplies by that same factor, so the test exponent \(\nu_j\) is unchanged under pullback. The scalar term changes only the residual. If the real trajectory acquires scalar phase \(e^{-i\gamma(t)}\) with \(\dot\gamma(t)=dt\), that term cancels from its boundary distribution after differentiating the scalar phase. Thus the boundary distributions transform as
\[
 B_j^A(t)=e^{-i\gamma(t)}a(t) B_j^H(\eta(t))
\]
in the distributional pullback sense. Once represented by locally square-integrable functions this is an equality of functions almost everywhere. The angular derivative also transforms by \(p_\theta^A=a p_\theta^H\). Consequently the measure \(|B_o|^2/p_\theta\,dt\) is the pullback of the corresponding physical-time measure, while \(\mu\) transforms by the monotone time map. The stated one-way trace and measure domination therefore hold for the original radiation Hamiltonian as well.

The prior norm reconstruction formula gives equality of the norm loss and outgoing squared trace under its shell saturation condition. The present result establishes the one-way distribution and its sharp lower bound for the dissipation measure directly from the actual lower-shift dynamics. Showing that no further component of the positive dissipation measure survives, and identifying the pointwise norm at all exceptional times, remain separate questions.


## Replay

The accompanying standard numerical probe uses the pinned dynamic-boundary coefficient script. It independently evaluates the analytic reparameterized coefficients at real and upper-shifted times, verifies the invariance of the logarithmic exponents under the time change, and compares the normalized missing action in (2) on the two actual characteristic rays with the leading expression (3). The chosen radial samples include both a constant region and a nonzero cutoff derivative. Both parity sectors are checked using high-precision arithmetic. The smallest tested shift gives normalized discrepancies below $6\times 10^{-8}$. This calculation tests the local residual and its coefficient normalization. The time-dependent trace and measure conclusions follow from the mathematical argument above.
