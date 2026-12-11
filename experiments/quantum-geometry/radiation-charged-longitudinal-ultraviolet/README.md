# High longitudinal frequency at the charged radiation endpoint

Fix a nonzero homogeneous background scalar charge and one transverse wave number. As the longitudinal wave number grows, the Klein–Gordon logarithmic endpoint datum has a universal nonzero modulus under unit-current plane-wave normalization on a fixed regular slice. For the resulting fixed tower of real quantum modes, the cutoff sum of bare stress ratios obeys a law of large numbers and a central limit theorem under every normal state in its Fock representation.

## The charged geometry in longitudinal conformal time

Take the exact homogeneous radiation and massless scalar solution with positive shear \(S\), positive Einstein coupling \(\kappa\), and \(J\ne0\). Put \(L=\sqrt{S^2+3\kappa J^2/2}\), \(\delta=(1-S/L)/3\). In proper time \(t>0\) measured from the past endpoint, its volume and scale factors satisfy
\[
 V=Lt(1+O(t^{2/3})),\quad
 a=a_0 t^\delta(1+O(t^{2/3})),\quad
 b_x=b_0 t^{1-2\delta}(1+O(t^{2/3})),\quad a_0^2b_0=L .
\]
Here \(0<\delta<1/3\). The remainders after factoring the leading powers are smooth functions of \(t^{2/3}\) at zero by the exact volume and radius formulas. [Exact charged homogeneous geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/966df0b17007b96b8d3c040ae1fb86a083910e43/experiments/quantum-geometry/radiation-stiff-horizon-instability/README.md)

Set \(\eta=\int_0^t b_x(s)^{-1}\,ds\). Integration and inversion in the positive variable give \(\eta=t^{2\delta}(1+O(t^{2/3}))/(2\delta b_0)\), and hence
\[
 a=\sqrt{2\delta L\eta}\left(1+O(\eta^{1/(3\delta)})\right).
\]
The relative remainder is smooth in \(\eta^{1/(3\delta)}\) and obeys the corresponding differentiated estimates. For a fixed transverse wave number magnitude \(K\) and mass \(\mu\ge0\), set \(\psi=a\chi\), where \(\chi\) is the Fourier coefficient of the Klein–Gordon field. The exact mode equation in \(\eta\) is
\[
 \psi''+\left(k^2+\frac{1}{4\eta^2}+\mathcal R(\eta)\right)\psi=0,\qquad
 \mathcal R=-\frac{a''}{a}-\frac{1}{4\eta^2}
                  +\frac{K^2b_x^2}{a^2}+\mu^2 b_x^2 .
\]
Primes here denote derivatives in \(\eta\). The three terms of \(\mathcal R\), grouping the two terms with \(a''\) and \(\eta^{-2}\) together, have bounds of orders \(\eta^{1/(3\delta)-2}\), \(K^2\eta^{1/\delta-3}\) and \(\mu^2\eta^{1/\delta-2}\). Thus \(\mathcal R\in L^1(0,\eta_*)\) for a fixed regular \(\eta_*>0\). The logarithmic endpoint trace of \(\chi\) is the one in the charged fixed-mode result. [Charged endpoint symplectic and stress data](https://github.com/the-omega-institute/trureturing-experiments/blob/b6efda98788489512e167a171fd6c7c6141716db/experiments/quantum-geometry/radiation-charged-endpoint-test-field/README.md)

## Transfer of the normalized positive-frequency data

For \(h=|k|>0\) fix the slice data \(\psi(\eta_*)=1/\sqrt{2h}\) and \(\psi'(\eta_*)=-ih\psi(\eta_*)\). The current \(i(\bar\psi\psi'-\bar\psi'\psi)\) is one. Define \(z=h\eta\), \(z_*=h\eta_*\), and \(w(z)=\sqrt h\,e^{-ih\eta_*}\psi(z/h)\). The rescaled perturbation \(r(z)=h^{-2}\mathcal R(z/h)\) has \(L^1(0,z_*)\) norm \(h^{-1}\|\mathcal R\|_1\). The model without \(r\) has fundamental solutions \(j(z)=\sqrt z J_0(z)\), \(y(z)=\sqrt z Y_0(z)\) and Wronskian \(2/\pi\). Both functions are bounded on \(z>0\). [NIST DLMF 10.5, 10.7 and 10.17](https://dlmf.nist.gov/10.5)

Write the state as \((w,w_z)^{\mathsf T}=F(z)C(z)\), with \(F\) the fundamental matrix for \(j,y\). The first-order coefficient for \(C\) is
\[
 C'=\frac{r}{2/\pi}
       \begin{pmatrix}yj&y^2\\-j^2&-jy\end{pmatrix}C .
\]
Its norm is at most a constant times \(|r|\) on the entire interval. Thus \(C(0)\) exists and differs from \(C(z_*)\) by \(O(1/h)\) as \(h\to\infty\), provided the slice coefficients are bounded. At large \(z_*\), the Bessel large-argument expansion and its differentiated form give \(C(z_*)=(\sqrt\pi/2)e^{-i\pi/4}(1,-i)^{\mathsf T}+O(1/h)\) from the chosen plane-wave state \(e^{-iz_*}(1,-i)^{\mathsf T}/\sqrt2\). Equivalently, the limiting state is the unit-current solution \((\sqrt{\pi z}/2)e^{-i\pi/4}H_0^{(2)}(z)\). [Hankel large-argument expansion](https://dlmf.nist.gov/10.17)

Near \(z=0\), the coefficient matrix for \(C\) has an additional bound by \(C_1|r(z)|z(1+|\log z|)^2\) for a finite constant \(C_1\). This makes \((C(z)-C(0))\log z\to0\). Dividing \(w\) by \(\sqrt z\) and using \(Y_0(z)=(2/\pi)\log z+O(1)\) therefore gives its exact logarithmic datum. If \(\chi=A_k+B_k\log t+o(1)\), then \(\log z=2\delta\log t+O(1)\) and
\[
 e^{-ih\eta_*}B_k
  =\frac{4\delta}{\pi\sqrt{2\delta L}}\,C_2(0)
  =-i e^{-i\pi/4}\sqrt{\frac{2\delta}{\pi L}}+O(h^{-1}).
\]
In particular \(|B_k|^2=2\delta/(\pi L)+O(h^{-1})\). Nonvanishing at every \(k\ne0\) follows from the conserved current \(iL(\bar A_k B_k-\bar B_k A_k)=1\). The estimate applies to either sign of \(k\). It has the same limit for fixed-slice normalizations with an \(o(1)\) change in the rescaled two-component data after an overall phase. This is the large longitudinal wave number regime at fixed nonzero background charge.

## Bare stress in a longitudinal tower

Use one normalized real spatial mode for each \(h_n=n k_{\min}\), \(n\ge1\), with the same fixed transverse profile and mass. On the vacuum representation given by the above initial data, the operator for its logarithmic datum is \(\widehat B_n=\sqrt{\hbar}(B_{k_n}a_n+\bar B_{k_n}a_n^\dagger)\) with \([a_n,a_l^\dagger]=\mathbf1_{n=l}\). The leading endpoint ratio of its averaged comoving energy or longitudinal affine null stress to the homogeneous scalar stress is the positive observable
\[
 Z_n=\frac{L^2}{J^2}\widehat B_n^2 .
\]
The ratio uses the fixed-\(n\) endpoint limit first. For each finite cutoff distinct real modes are orthogonal under spatial averaging, as are their spatial derivative contributions, so the finite total leading ratio is \(\sum_{n\le N}Z_n\). The quadratures commute strongly between modes. In the vacuum the \(Z_n\) are independent and have the laws of \(m_n\) times a chi-square variable with one degree of freedom, where
\[
 m_n=\frac{\hbar L^2 |B_{k_n}|^2}{J^2}
       =m_\infty+O(n^{-1}),\qquad
 m_\infty=\frac{\hbar\kappa}{\pi(L+S)}>0 .
\]
Here the last identity uses \(\delta=\kappa J^2/[2L(L+S)]\). To see the Gaussian law, rotate each oscillator so that \(\widehat B_n\) is proportional to its real position. The vacuum is unchanged by this rotation and its position density is Gaussian. Its variance for \(\widehat B_n\) is \(\hbar|B_{k_n}|^2\).

Let \(Z^{(N)}=\sum_{n\le N}Z_n\). In the vacuum, \(\mathbb E Z^{(N)}=Nm_\infty+O(\log(N+1))\) and \(\operatorname{Var}(Z^{(N)})=2N m_\infty^2+O(\log(N+1))\). Chebyshev's inequality gives \(Z^{(N)}/N\to m_\infty\) in probability. The third absolute centered moments are uniformly bounded because the \(m_n\) are uniformly bounded and the fixed chi-square law has a finite third moment. The Lyapunov ratio therefore tends to zero. The central limit theorem and the explicit centering and scale errors give
\[
 \frac{Z^{(N)}-Nm_\infty}{\sqrt{2N}\,m_\infty}
                         \ \xrightarrow{\mathrm{law}}\ \mathcal N(0,1).
\]
The same two limits hold for every normal state in this Fock space. In a state on finitely many modes tensored with vacuum on the remainder, the head is a fixed finite measurement with an ordinary probability distribution. Dividing its outcome by \(N\) or \(\sqrt N\) gives convergence to zero in probability by tightness, even for infinite means. The remaining independent vacuum tail satisfies the same limits. For a general normal state, the projections onto arbitrary first \(M\) modes with vacuum on the remainder increase strongly to one, by density of finite-mode finite-particle vectors. The normalized compressions of a density operator to these subspaces approximate it in trace norm. Total variation of each finite-cutoff measurement law is bounded by the trace distance, uniformly in \(N\). This transfers convergence in probability to the constant and weak convergence to the normal law.

The cutoff laws describe the leading bare endpoint readout for this specific tower and Fock representation. The construction uses individual mode endpoint limits before increasing \(N\). Recovering a covariantly renormalized local stress and determining its backreaction remain open.

## Convergence of the cutoff densities

The normalized readout converges to the normal law in total variation. To see this for a vacuum tail beyond a fixed mode \(M\), denote its characteristic function on the same \(\sqrt{2N}\,m_\infty\) scale by \(\Phi_N(u)\). Centering has no effect on its modulus. For each \(n\) sufficiently large, \(m_n\ge m_\infty/2\), so the corresponding factor is bounded by \((1+u^2/(2N))^{-1/4}\). For all sufficiently large \(N\) at least \(N/2\) factors obey this bound. Thus
\[
 |\Phi_N(u)|\le (1+u^2/(2N))^{-N/8}
              \le (1+u^2/(2N_0))^{-N_0/8},\qquad N\ge N_0 ,
\]
where \(N_0\ge16\) is fixed and large enough to include the finite omissions. The second inequality follows because \(N\log(1+c/N)\) increases with \(N\) for \(c\ge0\). This envelope is integrable. The pointwise limit of the centered characteristic function is \(e^{-u^2/2}\) by the central limit theorem. Dominated convergence and Fourier inversion give uniform convergence of the densities, and the densities have total mass one, so they converge in \(L^1\) by Scheffé's lemma.

An independent head readout on finitely many modes contributes a characteristic multiplier bounded by one and tending to one. The same argument gives total variation convergence for the complete readout with that head. The normalized finite-mode compressions above extend the result to every fixed normal state. This convergence is for a fixed input state as the cutoff grows.

The normalized readout also becomes independent of any retained ancillary system in a fixed joint normal state. Compress on the tower modes only. For the resulting state, the vacuum tail is independent of the joint head and ancilla. Conditional on any finite head outcome \(x\), its normalized contribution shifts the vacuum-tail density by \(x/(\sqrt{2N}m_\infty)\), up to the negligible deterministic difference in centering. The shifted tail density converges in \(L^1\) to the standard normal density for every \(x\), by translation continuity. Integrating the \(L^1\) distance against the positive head-and-ancilla measure, bounded by twice its scalar mass, gives convergence of the joint readout and ancilla to the product with the given ancillary marginal in trace distance. Finally the trace-norm approximation by compressions transfers this conclusion to the original joint normal state, by contractivity of measurement and partial trace.

## Replay

The companion checks the pinned geometry and fixed-mode endpoint data, integrated Bessel propagation with a bounded perturbation, and characteristic functions for the cutoff distribution.

~~~sh
python3 -B ch39-radiation-charged-longitudinal-ultraviolet.py
~~~
