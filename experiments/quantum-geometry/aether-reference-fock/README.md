# Free Gaussian vacuum of the retuned reference modes

At the flat retuned reference state, the physical quadratic Hamiltonian is positive at every nonzero spatial wave number. The canonical reference displacements have vanishing coefficients in unscaled variables as \(k\to0\). Rescaling the constrained variables shows that the physical frequencies remain gapped in that limit and that the unscaled two-point functions are still locally integrable in three spatial dimensions. [Positive-energy reduced matrices](https://github.com/the-omega-institute/trureturing-experiments/pull/1579) · [Research issue #1586](https://github.com/the-omega-institute/trureturing-experiments/issues/1586)

## Infrared limits in the constrained variables

Use \(k=|\mathbf k|>0\), \(M_P^2>0\), reference weight \(\eta>0\), \(a=1/2\) and \(s^2=1/8\). In the longitudinal sector rescale the rod and clock to \(q_{\rm R}=k\chi\), \(q_{\rm C}=k\theta\), and rescale their canonical momenta inversely. In \((\zeta,q_{\rm R},q_{\rm C})\) the limiting kinetic and potential matrices are
\[
 K_0=M_P^2
 \begin{pmatrix}12&-4&0\\-4&2&0\\0&0&1\end{pmatrix},\qquad
 V_0=\eta
 \begin{pmatrix}3a&-a&0\\-a&a&0\\0&0&s^2\end{pmatrix}.
\]
The rescaled velocity coupling is \(O(k)\). Both limits are positive definite. With \(\lambda=\omega^2 M_P^2/\eta\), the two-dimensional rod and curvature determinant is \(2(a-\lambda)(a-4\lambda)\). The longitudinal squared gaps are \((\eta/M_P^2)\{a,a/4,s^2\}\).

In each transverse sector use \(q_{\rm R}=k\chi\). The rescaled rod kinetic limit is \(M_P^2/2\), since the shift-eliminated coefficient is \(r_k=\eta x/(1+x)\) with \(x=M_P^2k^2/(2\eta)\). Its potential limit is \(\eta a/2\); the æther coordinate has limiting kinetic \(M_P^2\) and potential \(\eta s^2\). The transverse gyro coefficient also tends to zero after rescaling. Each transverse squared gap pair is \((\eta/M_P^2)\{a,s^2\}\). The tensor squared gap is \(\eta a/M_P^2\). The independent matter squared gaps are the two positive eigenvalues of its mass-squared matrix. The repeated limiting gap at \(a/4=s^2\) leaves the positive matrix limits intact.

## Positive-frequency covariance

For a real canonical mode \(z=(q,p)\), let \(H(k)>0\) be its Hamiltonian matrix and let \(\mathbb J\) be the real canonical Poisson matrix. Passing to the real energy coordinates \(y=H^{1/2}z\) gives the skew matrix \(S=H^{1/2}\mathbb JH^{1/2}\). Orthogonal two-dimensional blocks of \(S\) are oscillator pairs with nonzero frequencies. In these coordinates the ground-state symmetric covariance is \(|S|/2\), where \(|S|=(-S^2)^{1/2}\). Returning to canonical variables gives
\[
 {\cal C}(k)=\tfrac12 H^{-1/2}|S|H^{-1/2}.
\]
Its antisymmetric two-point part is \(i\mathbb J/2\) in units \(\hbar=1\). The sum obeys positivity in each oscillator block, which also gives the translation-invariant positive-frequency quasifree state after smearing. The stationary background shifts \(T\) by a constant under a coordinate time translation. The material shift symmetry preserves the quadratic coefficients, so the time translation on fluctuations is well defined. The construction uses matrix functions and does not require a separate choice of polarization vectors at a degeneracy.

The energy matrices in the rescaled infrared variables have finite positive limits. Their mode covariances are uniformly bounded as \(k\to0\). The unscaled clock and rod displacements then have covariance bounded by \(O(k^{-2})\); cross-covariances obey the corresponding product bound. For metric and æther components in the reduced gauges, the lapse and shift follow by local-in-time reconstruction from these variables. In the scalar formulas \(H=\eta+2M_P^2k^2\) and \(J=\eta+M_P^2k^2\), so at small \(k\) their coefficients on the original variables and time derivatives are bounded. The transverse shift formula has denominator \(\eta+M_P^2k^2/2\) and the same property. Reconstruction thus gives at worst \(O(k^{-2})\) covariance for these components. Time evolution is uniformly bounded in the positive rescaled energy norm, and finite-order spacetime derivatives introduce bounded factors in the infrared. The measure \(k^2\,dk\,d\Omega\) is enough to integrate that bound at zero. No separate spatially homogeneous oscillator is added on \(\mathbb R^3\).

For large \(k\) use the original configuration variables. Their \(K(k)\) and \(V(k)/k^2\) have strictly positive limits. The gyro coefficients divided by \(k\) tend to zero. The symplectic scaling \(q_*=\sqrt{k}\,q,\ p_*=p/\sqrt{k}\) gives an energy matrix divided by \(k\) with a finite positive limit. Ground-state covariances therefore grow at most polynomially in the original variables, their derivatives and the reconstructed fields. The flat translation-invariant covariances define tempered distributions on these gauge-reduced fields. Quadratic time evolution preserves the oscillator vacuum.

The result is a free state of the constrained flat linear system. At each nonzero wave number, completing the square in the lapse and shift gives the reduced Hessian by a Schur complement. Its canonical commutator agrees with the same quadratic action’s Peierls pairing, with reconstructed sources pulled back by the adjoint reconstruction. The direct auxiliary response is instantaneous and identical for advanced and retarded solutions, so it cancels in their difference. The state uses the direct-integral positive-frequency one-particle space and its bosonic Fock space. The homogeneous finite-volume sector, interacting renormalization and the operator algebra of fully nonlinear relational observables remain open.

~~~sh
python3 ch39-aether-reference-fock.py
~~~
