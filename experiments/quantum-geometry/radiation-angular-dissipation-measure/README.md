# Angular localization of the dissipation measure for radiation occupation dynamics

Consider the actual one-standing-mode quartic of the inversion-even marked ADM radiation model in fixed curvature oscillator coordinates, with its positive free oscillator and pure Wick quartic at fixed nonzero real coupling. Use the analytic time change and real scalar phase of the crossing construction, on a short compact interval inside its analytic drift neighborhood. The real hard occupation propagators converge to the unique joint weak limit. The lower common time shifts give contractive variational evolutions, with a positive dissipation measure for each fixed source and input. [Complex-shift uniqueness](https://github.com/the-omega-institute/trureturing-experiments/issues/2476) · [Fixed-source dissipation measure](https://github.com/the-omega-institute/trureturing-experiments/issues/2478)

We show that the scaled real energy density of these lower-shift trajectories vanishes in the absolute time integral. More strongly, the scaled occupation vector, after multiplication by the normalized Hamiltonian, tends to zero in the time-integrated Hilbert norm. Thus every positive angular occupation defect measure is supported on the real projective characteristic directions of the actual principal quartic. Its time marginal weighted by the time derivative of the principal angular symbol is exactly the dissipation measure. The result holds for arbitrary Hilbert-space inputs at every fixed source time.

## Analytic derivative of the common shift

Write the reparameterized generator as \(A(t)\) on finite oscillator vectors. Let \(W=1+\mathcal N\), \(\mathcal H=\ell^2(\mathbb N_0)\), \(\mathcal V=D(W)\) with norm \(\|Wv\|\), and let \(\mathcal V^*\) be the dual Hilbert scale with norm \(\|W^{-1}v\|\). The normalized form operator
\[
 B(z)=W^{-1}A(z)W^{-1}
\]
is norm holomorphic in a common complex neighborhood of the real time interval. It has a fixed finite occupation bandwidth, is Hermitian on real times, and satisfies \(c\,1\le B'(t)\le C\,1\) there, with \(c>0\). In these formulas the prime on \(B\) denotes differentiation in the reparameterized time. These are the established bounds for the actual radiation coefficients.

Fix a compact interval \([s,T]\) with margin in the drift neighborhood. For \(t\ge s\), let \(U_\delta(t,s)\) denote the variational evolution of \(A(r-i\delta)\) along the horizontal segment \(s\le r\le t\), and set
\[
 u_\delta(t)=U_\delta(t,s)\psi,\qquad
 u(t)=V(t,s)\psi .
\]
Here \(V\) is the real weak limit, and \(\psi\) is the fixed source vector. The preceding results give
\[
 \|U_\delta(t,s)\|\le1,\qquad
 \delta\int_s^T\|Wu_\delta(t)\|^2dt\le c^{-1}\|\psi\|^2,
 \qquad
 u_\delta\longrightarrow u\ \text{in }L^2([s,T];\mathcal H).
\]
The lower-shift propagators converge strongly at each strictly lower common shift as the occupation cutoff tends to infinity.

First take \(\psi\) of finite Hermite support. The common-shift function
\[
 F_{t,s,\psi}(z)=U(t+z,s+z)\psi
\]
is bounded and Hilbert-valued holomorphic on a small lower rectangle of common shifts \(z=x-i\delta\), \(\delta>0\), by the previous variational construction. Its norm is at most \(\|\psi\|\). The rectangle may be chosen uniformly for pairs in \([s,T]\), using the margin in the larger drift neighborhood. For a finite cutoff \(K\), write \(A_K(z)=P_K A(z)P_K\), with zero exterior action. The finite propagation is holomorphic in the two endpoint variables locally, by solving the analytic finite-dimensional matrix differential equation on a simply connected rectangle. Its endpoint derivatives are \(\partial_{z_t}U_K=-i A_K(z_t)U_K\) and \(\partial_{z_s}U_K=i U_K A_K(z_s)\). Consequently its derivative along the common negative imaginary shift is
\[
 \partial_\delta F_{K,t,s,\psi}(-i\delta)
  =-A_K(t-i\delta)U_{\delta,K}(t,s)\psi
       +U_{\delta,K}(t,s)A_K(s-i\delta)\psi .
\]
Indeed multiplication of the sum of the endpoint derivatives by \(-i\) gives the stated signs. Here the derivative notation on the left means the derivative of the function of the real parameter \(\delta\).

For any fixed lower shift, all scalar pairings of the finite common-shift functions converge, and their convergence is locally uniform by the scalar normal-family principle. Cauchy's formula then gives convergence of each scalar derivative. Test the last identity against a finitely supported vector. Its adjoint matrix image stabilizes at large \(K\), and the source matrix image \(A_K(s-i\delta)\psi\) also stabilizes. Strong interior convergence of the shifted propagators therefore gives
\[
 \partial_\delta u_\delta(t)
     =-A(t-i\delta)u_\delta(t)
             +U_\delta(t,s)A(s-i\delta)\psi .
\tag{1}
\]
Initially the target matrix action is interpreted on finite occupation tests. Equation (1) identifies it with a Hilbert-space vector, since the holomorphic derivative and the source term are Hilbert-space vectors. For almost every target time the variational vector lies in \(\mathcal V\), and the action then agrees with the bounded form action in \(\mathcal V^*\) by the finite-test density. The source term has uniformly bounded norm, because the initial vector has fixed finite support. We use the inner product antilinear in its first argument.

## Strong nontangential boundary values for every source

The Hardy argument in the dissipation-measure construction gives strong nontangential boundary values of each bounded Hilbert-valued common-shift function at almost every real shift. It follows by taking a lower half-disk, composing with a disk conformal map, and applying the Hilbert-valued Poisson integral at the Bochner Lebesgue points of its squared-integrable boundary function. The scalar boundary functions are the continuous real weak matrix elements of \(V\), so the strong boundary value where it exists is \(V(t,s)\psi\).

Fubini's theorem for the positive time difference and common real shift shows that this property holds for almost every ordered pair \((t,s)\). One can take a common full-measure set for a countable dense family of inputs, hence for all inputs by the uniform contraction bound. The property is measurable. For example, convergence in each fixed nontangential region is expressed using a countable dense subset of the lower rectangle and continuity in the complex parameter. Countably many regions of integer aperture suffice for the nontangential assertion.

For each fixed source \(s\), select a sequence \(s_j\to s\) from the full-measure set of sources with almost-everywhere target boundary convergence. For almost every \(t>s\), all these pairs with \(s_j<t\) have the strong nontangential boundary property. On a finite initial vector \(\psi_0\), the common-shift finite propagators obey
\[
 \|[U_K(t+z,s+z)-U_K(t+z,s_j+z)]\psi_0\|
       \le |s_j-s|\sup_r\|A_K(r+z)\psi_0\|.
\]
This is the integral of the source-end derivative along the real source segment translated by the same \(z\). Every propagation in the integral is forward and contractive. The right side is uniformly bounded by \(C_{\psi_0}|s_j-s|\) for all sufficiently small shifts, using the analytic coefficient bounds and fixed support. Passing to the strong interior limit, then approximating an arbitrary input by finite vectors, gives uniform source norm continuity also for the shifted limiting propagators. The real family has the same source norm continuity by the real finite-section derivative bound.

For a fixed such target \(t\), add and subtract the shifted and real propagators with source \(s_j\). Along any fixed nontangential approach \(z\to0\), the shifted-to-real difference for the pair \((t,s_j)\) tends to zero. The other two differences are bounded by a quantity tending to zero as \(s_j\to s\), uniformly in the shift. It follows that
\[
 F_{t,s,\psi}(z)\longrightarrow V(t,s)\psi
\]
strongly for all nontangential approaches to zero at almost every target for each fixed source. This includes a source at an endpoint of the chosen compact interval by using the larger drift neighborhood.

The circle of center \(-i\delta\) and radius \(\delta/2\) lies in a fixed nontangential cone at zero. For a target with the strong boundary property, apply Cauchy's derivative bound on this circle after subtracting the constant boundary vector. This gives
\[
 \delta\|\partial_\delta u_\delta(t)\|
       \longrightarrow0
       \quad\text{for almost every }t>s .
\]
For all targets the uniform Cauchy bound without subtraction is \(\delta\|\partial_\delta u_\delta(t)\|\le 2\|\psi\|\). The derivatives are measurable in the target variable by the finite scalar derivative formulas and their pointwise limits, using separability of \(\mathcal H\). Dominated convergence proves the same convergence in \(L^2([s,T];\mathcal H)\). Equation (1) and the bounded source term thus imply for finite-support \(\psi\)
\[
 \delta A(t-i\delta)u_\delta(t)
                 \longrightarrow0
                 \quad\text{in }L^2([s,T];\mathcal H).
\tag{2}
\]

## Localization in the occupation scale

Define the scaled occupation vector
\[
 v_\delta(t)=\sqrt\delta\,Wu_\delta(t).
\]
Its \(L^2\)-in-time Hilbert norms are bounded by the dissipation estimate. Set \(R_\delta=\lfloor\delta^{-1/2}\rfloor\), and let \(P_R\) denote the occupation projection onto \(0,\ldots,R\). We have
\[
 \|P_{R_\delta+b}v_\delta\|_{L^2_t\mathcal H}\longrightarrow0
\]
for each fixed nonnegative integer \(b\). To see this, first split at a fixed radius \(M\). The squared norm through \(M\) is bounded by \(\delta(M+1)^2 (T-s)\|\psi\|^2\). Between \(M\) and \(R_\delta+b\), the multiplier \(\sqrt\delta W\) is uniformly bounded, so this part is controlled by a constant times \(\|(1-P_M)u_\delta\|_{L^2_t\mathcal H}\). The strong time-integrated convergence to \(u\) gives a small upper limit as \(M\to\infty\).

Use the banded matrix \(B(t-i\delta)\), which is uniformly bounded on \(\mathcal H\). On the low occupation projection its action on \(v_\delta\) tends to zero by the previous estimate with \(b\) equal to the bandwidth. Above \(R_\delta\), the multiplier \(W^{-1}\) has norm at most \((R_\delta+1)^{-1}\). The variational pairing and equation (1) give
\[
 (1-P_{R_\delta})B(t-i\delta)v_\delta(t)
       =\sqrt\delta (1-P_{R_\delta})W^{-1}
                        A(t-i\delta)u_\delta(t)
\]
for almost every target time. Its \(L^2\) norm is bounded by a constant times \(\delta\|A(t-i\delta)u_\delta\|_{L^2}\), which tends to zero by (2). Finally \(\|B(t-i\delta)-B(t)\|=O(\delta)\) uniformly, and \(v_\delta\) is bounded in integrated norm. Thus
\[
 \boxed{\quad \|B(t)v_\delta(t)\|_{L^2_t\mathcal H}
                       \longrightarrow0 .\quad}
\tag{3}
\]

For arbitrary \(\psi\in\mathcal H\), the map \(\psi\mapsto v_\delta\) is linear from \(\mathcal H\) to \(L^2_t\mathcal H\) with norm at most \(c^{-1/2}\), by the shifted energy inequality. Multiplication by \(B(t)\) is uniformly bounded as well. Approximate \(\psi\) by finite vectors in (3). The estimate on the difference is uniform in \(\delta\), so (3) holds for every fixed input at every fixed source time. Cauchy-Schwarz now also gives the absolute integrated scaled real energy bound
\[
 \delta\int_s^T
   |\langle Wu_\delta(t),B(t)Wu_\delta(t)\rangle|\,dt
 \le \|v_\delta\|_{L^2}\|Bv_\delta\|_{L^2}
          \longrightarrow0 .
\]
The real scalar phase addition is included in \(B(t)\), and the time reparameterization merely multiplies the original Hamiltonian by a strictly positive bounded factor. Its scalar addition contributes at most \(O(\delta)\) to this time integral. Hence the scaled real energy statement applies in the original canonical chart as well.

## Angular defect measures of the actual radiation coefficients

The parity sectors are invariant. Work first in parity \(n=2k+\varepsilon\), where \(\varepsilon\in\{0,1\}\). Let \(A_l(t,k)\) be the corresponding coefficient of the reparameterized generator from column \(k+l\) to row \(k\). For fixed shift \(l\) it has the expansion
\[
 A_l(t,k)=\alpha_l(t)k^2+O(k)
\]
with uniform remainder on the compact interval, including the time derivative expansion. This follows by expanding the finite fixed-degree Wick occupation factors. The matrix elements of \(B(t)\) along this shift consequently approach \(\beta_l(t)=\alpha_l(t)/4\), since the two weights are \(1+2k+\varepsilon\) and \(1+2(k+l)+\varepsilon\). The convergence has uniform error \(O(k^{-1})\) at large indices. Differentiation in time gives the same estimate for the coefficients of \(B'(t)\). Define the real angular symbol
\[
 b_t(\theta)=\sum_l\beta_l(t)e^{il\theta}.
\]
In the un-reparameterized oscillator its numerator angular polynomial is \(16P_{4,\eta}(\cos(\theta/2),\sin(\theta/2))\). Thus in the time coordinate used here \(b_t\) equals four times that homogeneous quartic section times the positive real time-change factor \(e^{-C(\eta-\eta_c)}\). The scalar addition and lower-degree terms disappear in this large-occupation symbol. In particular its projective characteristic angles are exactly those of the radiation quartic.

Extend the parity component of \(v_\delta(t)\) by zero to \(\mathbb Z\), and denote the extension by \(\widetilde v_\delta(t)\). On \(\ell^2(\mathbb Z)\), let \(L(t)\) be the convolution \((L(t)f)_k=\sum_l\beta_l(t) f_{k+l}\). It is bounded uniformly and has Fourier multiplier \(b_t(\theta)\) with Fourier convention \(\widehat f(\theta)=\sum_k f_k e^{-ik\theta}\) in the \(L^2(d\theta/(2\pi))\) sense. The half-line compression of \(L(t)\) differs from \(B(t)\) by a banded matrix whose high-row coefficients are uniformly \(O(k^{-1})\). For any fixed initial block the component of \(v_\delta\) there tends to zero in \(L^2_t\), since \(\sqrt\delta W\) is bounded by a constant times \(\sqrt\delta\) on that block and \(u_\delta\) is contractive. Splitting low and high rows, the Schur bound for the high banded difference is at most a constant divided by the separation radius. Letting that radius go to infinity after taking the small-shift limit proves convergence to zero of the difference applied to \(v_\delta\). The omitted negative-index rows of \(L\widetilde v_\delta\) involve only finitely many initial coefficients and also tend to zero. Equation (3) gives
\[
 \int_s^T\int_0^{2\pi}
     |b_t(\theta)|^2|\widehat{\widetilde v_\delta}(t,\theta)|^2
                \frac{d\theta}{2\pi}\,dt
          \longrightarrow0 .
\tag{4}
\]

We record also the strict positivity \(\partial_t b_t(\theta)\ge c\). To see it, take a finite plane-wave vector with angular phase \(e^{ik\theta}\) and constant amplitude on a block of length \(M\), normalized to norm one. Translate this block arbitrarily far out in occupation. The Rayleigh quotient of \(B'(t)\) tends to that of the constant convolution with coefficients \(\partial_t\beta_l(t)\), by uniform high-coefficient convergence. This is bounded below by \(c\), because \(B'(t)\ge c1\) on all finite vectors. As \(M\to\infty\), the relative proportion of omitted crossings tends to zero and the Rayleigh quotient of the convolution tends to \(\partial_t b_t(\theta)\). This proves the bound at every angle and time. Boundedness similarly gives an upper bound. The derivative here is the partial time derivative at a fixed angle.

Consider the nonnegative finite measures
\[
 d\lambda_\delta(t,\theta)=
     |\widehat{\widetilde v_\delta}(t,\theta)|^2
                   dt\,\frac{d\theta}{2\pi}.
\]
Their total masses on the compact time-angle cylinder are bounded by the integrated dissipation estimate. Any sequence of shifts approaching zero has a further subsequence with a weak-* positive measure limit \(\lambda\) on this cylinder. Equation (4) and continuity of \(b\) imply
\[
 \operatorname{supp}\lambda\subseteq
           \{(t,\theta) : b_t(\theta)=0\}.
\]
The conclusion applies to either parity, with the respective parity vector. The two measures add in the full Hilbert space.

The same banded comparison, now for \(B'(t)\), gives
\[
 \int_s^T |\langle v_\delta,B'(t)v_\delta\rangle
              -\langle\widetilde v_\delta,L'(t)
                           \widetilde v_\delta\rangle|\,dt\longrightarrow0.
\]
This follows from the \(L^2_t\) norm convergence of the difference applied to \(v_\delta\) and its uniform \(L^2_t\) norm bound. Therefore the previously established unique dissipation measure \(\mu\) on the open forward interval obeys, for every compactly supported continuous time test \(g\),
\[
 \boxed{\qquad
  \int g(t)\,d\mu(t)
     =2\int g(t)\,\partial_t b_t(\theta)\,
                              d\lambda(t,\theta).
 \qquad}
\]
Here the formula is for a fixed parity source and its corresponding dissipation measure. For an arbitrary source sum the parity measures and balances. It follows directly from the convergence of the scaled positive forms \(2\langle v_\delta,B'(t)v_\delta\rangle dt\) already proved in the preceding work. The characterization is local in the open forward interval, so any upper terminal atom of an angular cluster measure is outside the asserted time balance. A source atom is excluded by the earlier uniform near-diagonal estimate together with strict positivity of the derivative form.

On a strictly subcritical compact interval the angular symbol is strictly negative, with no real characteristic directions. Hence the angular measure has no mass there. There is also no angular mass at the first critical time itself if that time belongs to the interval. To see this for a source \(s<t_c\), the incoming unitary endpoint theorem gives strong convergence of the finite propagation at \((t_c,s)\) to the unitary \(U(t_c,s)\). Factoring the finite propagator at \(t_c\) and passing to the weak limit gives \(V(t,s)=V(t,t_c)U(t_c,s)\) for \(t\ge t_c\). The contraction and joint weak continuity at the diagonal imply strong convergence \(V(t,t_c)f\to f\) for every fixed \(f\) as \(t\downarrow t_c\). Thus \(\|V(t,s)\psi\|^2\to\|\psi\|^2\) as \(t\downarrow t_c\), while the incoming unitary trajectory has squared norm \(\|\psi\|^2\) on the whole subcritical part through \(t_c\). The monotone representative of the squared norm in the dissipation-measure theorem therefore has equal left and right limits there. Its derivative measure \(\mu\) has no atom at \(t_c\). Since \(\partial_t b_t\ge c>0\), the positive weighted marginal identity then excludes any angular mass at that time when it is an interior target. If the source equals \(t_c\), the source-atom argument already excludes it. An interval endpoint used as a critical target can be made interior by extending the target interval slightly inside the drift neighborhood. Restriction to the shorter interval cannot create an atom, since the measures are nonnegative. [Incoming unitary endpoint](https://github.com/the-omega-institute/trureturing-experiments/blob/bec31f96de6c874623b41b9cb95a4b4a0ce62b81/experiments/quantum-geometry/radiation-unitary-endpoint/README.md)

On any strictly postcritical interval in the first two-ray regime, write \(\theta_o(t),\theta_i(t)\) for its two simple characteristic angles, labeled by \(\partial_\theta b_t(\theta_o)>0>\partial_\theta b_t(\theta_i)\). Restriction of \(\lambda\) to their two disjoint graphs defines two positive time measures \(\lambda_o,\lambda_i\). On that interval the time balance reads
\[
 d\mu(t)=
   2\partial_t b_t(\theta_o(t))\,d\lambda_o(t)
   +2\partial_t b_t(\theta_i(t))\,d\lambda_i(t).
\]
Both coefficients are strictly positive. Equivalently each is \(-2\partial_\theta b_t(\theta_j)\dot\theta_j\) by differentiation of the characteristic equation. The angular measure has no atom at the threshold by the incoming endpoint argument. The dissipation measure uniquely determines the indicated weighted angular marginal, but the separate masses of the two directions remain subject to further analysis. The proof does not require a frozen extension or a time-dependent boundary-tail expansion for the real trajectory.

The results constrain any possible weak norm loss to high occupations along the real characteristic directions. They establish neither nonzero dissipation nor equality of the raw pointwise norm and its nonincreasing representative at every exceptional time.

## Replay

Run the accompanying Python script with NumPy and SciPy. Optional arguments select the pinned frozen-resolvent and energy-drift scripts. It evaluates the analytic common-shift derivative at two lower shifts on actual finite radiation matrices and compares both endpoint terms with an independent centered shift difference. The relative discrepancy is below $10^{-6}$. It also checks the normalized finite matrix on synthetic smooth plane-wave packets at the two characteristic angles and a separate off-root angle, for both parities. These are finite diagnostics of the derivative identity and the principal Laurent symbol. The possible nonzero limiting angular mass is addressed by the analytical localization proof.
