# Spatial Gaussian fluctuations at critical clock resolution

Translate one calibrated clock by \(\delta_N\) with \(\delta_N N^{5/2}\to\ell>0\) at axial cutoff \(N\). In the first balanced vacuum the centered marked mixed density contrasts converge in joint characteristic functions to spatial white noise on the projected circle. The covariance of two real tests \(f,g\) is \((4\ell^2s_0^2/5)\langle f,g\rangle_{L^2(dx/(2\pi))}\), where \(s_0\) is the mean material shear coefficient of the untranslated window. Ordered products of the characteristic unitaries converge weakly on the full Fock space to their classical Gaussian characteristic value times the identity. [Research issue #1909](https://github.com/the-omega-institute/trureturing-experiments/issues/1909) · [Integrated critical clock contrast](https://github.com/the-omega-institute/trureturing-experiments/pull/1908)

## The spatial quadratic

Use the same positive-density marked axial model and normalized Haar measure as in the integrated contrast. Its real orthonormal nonzero Fourier modes have two phases at each \(n>0\). Let \(q_j,p_j\) be the balanced canonical quadratures in this basis, with \(A_0=\sqrt{c_j}q_j\), \(V=-\sqrt{c_j}p_j\) in mode \(j\), and \(c_j=n^2/D_0\). For a real smooth \(f\), let \(F_f\) be the compressed real matrix of multiplication by \(f\) on the retained modes, \(W=\operatorname{diag}\sqrt{c_j}\) and \(M_f^{(N)}=W F_f W\). The calibrated second strain is \(A_\delta=A_0+\lambda_j V\), with
\[
 \lambda_j=-D_0(C_\delta+K_\delta/n^2),\quad
 C_\delta=\delta s_0+O(\delta^2),\quad K_\delta=O(\delta).
\]
Write \(\Lambda=\operatorname{diag}\lambda_j\). Subtract the first-vacuum expectation from the difference of the two cutoff densities tested against \(f\). The real quadratic is
\[
 X_N(f)=-q^{\mathsf T}M_f^{(N)}\Lambda p
        -p^{\mathsf T}\Lambda M_f^{(N)}q
        +p^{\mathsf T}\Lambda M_f^{(N)}\Lambda p
        -\tfrac12\operatorname{tr}(\Lambda M_f^{(N)}\Lambda).
\]
The mixed \(q,p\) terms have cancelling vacuum expectations. The finite quadratic closures are self-adjoint by the analytic-vector argument for oscillator quadratics. [Exact two-clock shear](https://github.com/the-omega-institute/trureturing-experiments/tree/75af448cee6c79ef9d7a2a3fb2f865ab0d9db03f/experiments/quantum-geometry/two-clock-wick)

Write \(D(B)=q^{\mathsf T}B p+p^{\mathsf T}Bq\) for a real symmetric matrix \(B\), and \(B_{f,N}=D_0 C_\delta M_f^{(N)}=C_\delta |D_x|F_f|D_x|\) with \(D_x=-i\partial_x\). Then \(X_N(f)=D(B_{f,N})+R_N(f)\). The mixed remainder coefficient has Hilbert–Schmidt norm \(O(N\delta)\) because \(\|W\|=O(N)\) and \(\|W(\Lambda+D_0C_\delta I)\|_{\mathrm{HS}}=O(\delta)\), using \(\sum n^{-2}<\infty\). The centered \(p,p\) remainder has coefficient norm \(O(\delta^2N^{5/2})\), using \(\|\Lambda\|=O(\delta)\) and \(\|M_f^{(N)}\|_{\mathrm{HS}}=O(N^{5/2})\). Both remainders tend to zero in Hilbert–Schmidt norm. The general centered quadratic with coefficient norms bounded by \(\epsilon\) in Hilbert–Schmidt norm acts on \(D(\mathcal N)\) with norm at most \(C\epsilon\|(\mathcal N+1)\psi\|\), where \(\mathcal N\) counts particles. To see this, expand in creation and annihilation. The number-preserving matrix uses its operator norm, and a pair creator with symmetric kernel of norm \(\epsilon\) has norm at most \(\epsilon\sqrt{(l+1)(l+2)}\) on the \(l\)-particle sector. Its adjoint has the corresponding bound. Centering removes the scalar term. These estimates are independent of the number of retained modes.

## Fourier scale and joint vacuum overlap

The leading matrices satisfy
\(\|B_{f,N}\|_{\mathrm{op}}=O(N^{-1/2})\) and
\[
 \|B_{f,N}\|_{\mathrm{HS}}^2
 =C_\delta^2\!\!\sum_{0<|n|,|m|\le N} n^2m^2|\widehat f(n-m)|^2
 \ \longrightarrow\ \frac{2\ell^2s_0^2}{5}\|f\|_2^2.
\]
For the centered leading operators, the vacuum covariance is \(2\operatorname{tr}(B_{f,N}B_{g,N})\), since only the two-creation part acts on the vacuum. The graph bound removes the remainders from this covariance. The Fourier equality follows by using complex Fourier coordinates for the same real matrices. For each fixed \(p=n-m\) the sum of \(n^2(n-p)^2\), divided by \(N^5\), tends to \(2/5\) by the Riemann sum on \([-1,1]\). The normalized sums are uniformly bounded by two. Parseval and dominated convergence give the formula, also for any real linear combination of tests.

In the oscillator position representation, \(e^{itD(B)}\) acts by the real dilation associated with \(e^{2tB}\), including the determinant factor preserving Lebesgue \(L^2\). For a product of characteristic unitaries at fixed real parameters \(t_i\) and tests \(f_i\), let \(S_N\) be the resulting product of dilation matrices, with the induced order. The vacuum overlap of this real dilation is
\[
 \det(\cosh H_N)^{-1/2},\qquad H_N=\tfrac12\log(S_N^{\mathsf T}S_N).
\]
Indeed the normalized vacuum integral is
\(\det(S_N)^{1/2}\,2^{m/2}\det(I+S_N^{\mathsf T}S_N)^{-1/2}\) in \(m\) real modes. The singular values \(e^{h_j}\) of \(S_N\) give the stated formula and its positive phase.

Each exponential differs from \(I+2t_iB_{f_i,N}\) by a Hilbert–Schmidt error bounded by a constant times \(\|B_{f_i,N}\|_{\rm op}\|B_{f_i,N}\|_{\rm HS}\). In products the mixed errors have the same bound using one operator norm and one Hilbert–Schmidt norm. Applying the logarithm to \(S_N^{\mathsf T}S_N\) gives
\(H_N=2\sum_i t_i B_{f_i,N}+o_{\mathrm{HS}}(1)\), with \(\|H_N\|_{\rm op}\to0\). Then
\(\operatorname{tr}\log\cosh H_N=\tfrac12\|H_N\|_{\rm HS}^2+o(1)\), by the scalar fourth-order Taylor estimate on its eigenvalues. Hence the limiting ordered vacuum characteristic function is
\[
 \exp\!\left(-\frac{2\ell^2s_0^2}{5}\left\|\sum_i t_i f_i\right\|_2^2\right).
\]
It is invariant under the order of the fixed tests and is the characteristic function of the joint classical Gaussian law with the stated covariance.

## Full vacuum representation

The remainder comparison and the weak limit can be made on fixed finite-mode, finite-particle vectors. A finite product of leading real dilations and their intermediate-time factors has uniformly bounded symplectic matrix and inverse in operator norm, and their differences from the identity have uniformly bounded Hilbert–Schmidt norm. In the oscillator basis, its Bogoliubov \(\alpha\) therefore has uniformly bounded operator norm and \(\beta\) uniformly bounded Hilbert–Schmidt norm. The conjugated number operator has a number-preserving matrix bounded in operator norm, a pair kernel bounded in Hilbert–Schmidt norm and scalar shift \(\|\beta\|_{\rm HS}^2\). The sector estimates yield a uniform bound on the propagated number graph norm.

Duhamel's formula compares each full quadratic unitary to the corresponding leading dilation on such propagated test vectors. One may compute it in finitely many oscillator modes on Schwartz vectors, which the leading dilation preserves. The integral is bounded by the small Hilbert–Schmidt remainder times the uniform number graph norm. Telescoping the finitely many factors leaves an error tending to zero in vector norm. Fix a finite mode set supporting the input and output excitations. Removing from each leading matrix its cross terms with that set and its restriction to the set costs \(O(\|B_{f,N}\|_{\rm op})\) in Hilbert–Schmidt norm, with a constant depending on the fixed mode set. The same Duhamel estimate applies. The modified unitaries act by identity on the fixed modes, and their tails give the same vacuum overlap limit. Matrix elements on a dense set therefore have the displayed Gaussian scalar limit times the original inner product, and the uniform norm bound extends this to all matrix elements. In particular, disjoint tests have independent Gaussian limits. This limit concerns spatial tests on the chosen projected circle.

## Replay

The standard-library replay checks real Fourier coefficients, the limiting covariance matrix including off-diagonal entries, and the weak product law using finite real dilations.

~~~sh
python3 -B ch39-spatial-clock-fluctuations.py
~~~
