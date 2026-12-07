# Common operator domains of two calibrated clocks

Two balanced Gaussian vacua can be unitarily equivalent while their positive integrated Wick densities have no common nonzero operator-domain vector. This occurs on the marked axial Fourier ray when the windows have the same leading material moment and different gravitational shift moments. The two quadratic form domains coincide. [Research issue #1903](https://github.com/the-omega-institute/trureturing-experiments/issues/1903) · [Exact axial two-clock shear](https://github.com/the-omega-institute/trureturing-experiments/tree/75af448cee6c79ef9d7a2a3fb2f865ab0d9db03f/experiments/quantum-geometry/two-clock-wick)

## A weighted diagonal Bogoliubov criterion

Let \(a_j,b_j\) be two annihilation families with \(b_j=\alpha_j a_j+\beta_j a_j^\dagger\) and \(|\alpha_j|^2-|\beta_j|^2=1\). Write \(c_j\ge c_0>0\) for real weights and assume \(s=\sum_j c_j|\beta_j|^2<\infty\). Then the diagonal Bogoliubov map is unitarily implementable by Shale's Hilbert–Schmidt criterion. On the same Fock space define
\[
 H_a=\sum_j c_j a_j^\dagger a_j,\qquad H_b=\sum_j c_j b_j^\dagger b_j,\qquad
 r_j=c_j\overline{\alpha_j}\beta_j .
\]
Both Hamiltonians are nonnegative self-adjoint, by unitary transport of the diagonal number Hamiltonian. Their closed form domains agree. Indeed,
\(\|a_j^\dagger\psi\|^2=\|a_j\psi\|^2+\|\psi\|^2\), so the \(H_b\) form is bounded above by a constant times the \(H_a\) form plus \(2s\|\psi\|^2\). Here \(\alpha,\beta\) are bounded because \(s<\infty\) and \(c_j\ge c_0\). The estimate first holds on the finite linear span of \(a\)-occupation vectors, a form core for \(H_a\), and extends by closedness. The inverse transformation gives the other inclusion and equivalent form norms. The finite occupation span is therefore also a form core for \(H_b\). [Shale's implementability criterion](https://doi.org/10.1090/S0002-9947-1962-0137504-6)

In this common form domain the normal-ordered expansion has diagonal part \(s+\sum_j c_j(1+2|\beta_j|^2)a_j^\dagger a_j\) and pairing coefficients \(r_j\) for \((a_j^\dagger)^2\), \(\overline r_j\) for \(a_j^2\). This is first a form identity, obtained by expanding \(\sum_j c_j\langle b_j\phi,b_j\psi\rangle\) with inner product linear in \(\psi\). For occupation test vectors its sums converge by weighted Cauchy–Schwarz and the common domain.

If \(r\in\ell^2\), the pair creator with kernel \(\sum_j r_j e_j\otimes e_j\) has norm at most \(\sqrt{(l+1)(l+2)}\|r\|_2\) on the \(l\)-particle sector, by symmetrization in the tensor product. The adjoint estimate is \(\sqrt{l(l-1)}\|r\|_2\). Since \(H_a\ge c_0 N\) in the same occupation basis, the expansion defines an \(L^2\)-Fock vector for every \(\psi\in D(H_a)\), including the diagonal part. The occupation form tests identify this vector with \(H_b\psi\) using density in the common form norm. The inverse transformation has pair coefficients of the same magnitudes in its basis. It follows that \(D(H_a)=D(H_b)\) in this case.

Suppose \(r\notin\ell^2\) and \(\psi\in D(H_a)\cap D(H_b)\). Fix any finite occupation configuration \(\eta\). For \(j\) outside its support, test \(H_b\psi\) against the occupation \(w_j=\eta+2e_j\). The \(j\)-th creation term is \(\sqrt2\,r_j\psi_\eta\). Every other contribution to this sequence of test coefficients is square summable in \(j\):

- The diagonal term is controlled by the weighted \(H_a\) norm. Creation and annihilation with the finitely many indices in the support of \(\eta\) are square summable by the \(L^2\) norm of \(\psi\).
- The \(j\)-th annihilation term is \(\sqrt{12}\,\overline r_j\psi_{\eta+4e_j}\). Since \(r_j/c_j\) is bounded, the \(H_a\) norm controls this term.
- For \(m\) outside the support of \(\eta\) and \(m\ne j\), only annihilation contributes. Apart from a factor \(\sqrt2\), its coefficient is \(\sum_m\overline r_m\psi_{\eta+2e_j+2e_m}\). Cauchy–Schwarz with \(r_m/c_m\) bounds its squared magnitude by \(\|r/c\|_2^2\sum_m c_m^2|\psi_{\eta+2e_j+2e_m}|^2\). This sum over \(j,m\) is bounded by \(\|H_a\psi\|^2/2\), because each configuration is counted at most twice and its \(H_a\) energy is at least \(2c_m\).

The full sequence \(\langle w_j,H_b\psi\rangle\) is in \(\ell^2\) since the \(w_j\) are distinct. Subtracting the square-summable remainder forces \(r_j\psi_\eta\) to be square summable outside a finite set. Thus \(\psi_\eta=0\). This holds for every occupation configuration, giving \(D(H_a)\cap D(H_b)=\{0\}\). The argument permits arbitrary Fock vectors.

## The marked gravitational clocks

In the calibrated axial model let \([A_i,V]=-ic_n\) with \(c_n=n^2/D_0\) for each sine and cosine phase. Set \(a_i=(A_i-iV)/\sqrt{2c_n}\). The shear
\(A_2=A_1+\lambda_n V\) with \(\lambda_n=-D_0(C+K/n^2)\) gives
\[
 a_2=(1+i\lambda_n/2)a_1-i\lambda_n a_1^\dagger/2.
\]
The integrated normally ordered mixed densities are \(2H_a\) and \(2H_b\), with one copy of each mode for each real phase. When \(C\ne0\), \(\beta_n\) has a nonzero limit in modulus, so the two balanced representations are unitarily inequivalent. When \(C=0\) and \(K\ne0\), \(|\beta_n|=D_0|K|/(2n^2)\). Then \(\sum c_n|\beta_n|^2<\infty\), while \(|r_n|\) tends to \(|K|/2\). The two balanced vacua share one Fock representation and have equivalent form norms, with operator-domain intersection \(\{0\}\). When both moments agree the calibrated strains are identical on the ray.

The regime \(C=0,\ K\ne0\) is attainable on the positive-density homogeneous expanding LRS branch with fixed seed shear. Write \(\Theta=\partial_t\log v\), \(K_1=\partial_t\log\gamma_{11}/2\), and \(\Sigma_1=K_1-\Theta/3\). With \(p=w\rho\), number conservation gives \(\mathfrak h\propto v^{-w}\). The exact axial coefficients satisfy
\[
 \frac{S_1}{S_0}=\frac{2D_0\mathfrak h\gamma_{11}}{mv},
 \qquad
 \partial_t\log(S_1/S_0)=2(v\Sigma_1)/v-(w+1/3)\Theta .
\]
The homogeneous branch retains the negative constant \(v\Sigma_1\) of the vacuum seed in this axis and has \(\Theta>0\) locally. Thus \(S_1/S_0\) decreases on a short slab. If \(F'=S_0>0\), \(G'=S_1\), then \(G\circ F^{-1}\) is strictly concave there. Three narrow calibrated smooth probability bumps at ordered times give noncollinear pairs of \(F,G\) expectations. A convex mixture of the outer two has the same \(F\) expectation as the middle bump and a smaller \(G\) expectation. These are the two required calibrated clocks. Their original proper-time weights are proportional to the calibrated densities divided by \(\gamma^{11}\). The monotone relational time transfers them to smooth clock windows. [Homogeneous pressure branch and fixed shear](https://github.com/the-omega-institute/trureturing-experiments/pull/1853)

## Replay

The standard-library replay checks exact squared Bogoliubov coefficients, form and operator costs, and the separation of a two-particle occupation row from its square-summable remainder in a finite fixture. The continuum summability argument gives the zero intersection.

~~~sh
python3 -B ch39-two-clock-domain.py
~~~
