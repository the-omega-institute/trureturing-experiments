# Self-adjoint curvature Wick observables on spacelike cylinders

In the linear marked LRS odd sector, there is a regular pure quasifree state in which the spacetime-smeared local metric curl square is essentially self-adjoint on the finite-particle, finite-mode domain for every real compactly supported smearing. The spectral projections commute for pairs of smearings supported in metrically spacelike cylinders. The state uses polynomial squeezing of the conserved material momentum. [Research issue #1946](https://github.com/the-omega-institute/trureturing-experiments/issues/1946) · [Cutoff existence in a constant-momentum state](https://github.com/the-omega-institute/trureturing-experiments/pull/1945)

## Bounds in the squeezed state

Use the same positive-density aligned background, compact proper-time slab, and all \(y\)-invariant odd Fourier modes as in the curvature construction. On nonzero modes set \(K=\langle k\rangle=(1+|k|^2)^{1/2}\). At the reference time choose the curvature and material canonical pairs independently. In units with \(\hbar=1\), take pure material covariances \(\operatorname{Var}p_k=K^{-4}/2\), \(\operatorname{Var}Q_k=K^4/2\), with zero cross covariance. Both grow at most polynomially and define a regular state on the full smooth linear algebra. Since the sourced curvature coefficient is \(O(K^{-2})\), the one-particle material mode function of the curvature is \(O(K^{-4})\).

For the radiative pair, use the curvature construction with a second frequency correction. Let \(\omega=\sqrt r\) and \(U\) be the bounded potential in the normalized scalar oscillator. Put
\[
 R(W)=\omega^2+U-W^2-\frac{W''}{2W}+\frac34\left(\frac{W'}W\right)^2,\qquad
 W_0=\omega,\qquad W_{j+1}=W_j+\frac{R(W_j)}{2W_j}.
\]
At large wave number, \(W_j\asymp K\). The residual \(R(W_0)\) and its fixed-order time derivatives are \(O(1)\). In one step the terms of first order in the frequency shift in \(W^2\) cancel the previous residual. The change in the logarithmic derivative terms is \(O(K^{-2})\) times the previous residual's order. It follows that \(R(W_2)=O(K^{-4})\) with the same bound for fixed-order time derivatives. The ansatz \((2W_2)^{-1/2}\exp(-i\int W_2)\) then has a forcing error \(O(K^{-9/2})\) in the normalized oscillator equation. Taking its initial value and velocity as exact data gives a normalized solution error \(O(K^{-11/2})\) by oscillator energy, and a curvature error \(O(K^{-9/2})\). The leading curvature mode is \(O(K^{1/2})\). The finitely many small modes use arbitrary pure normalized radiation data. The constant magnetic mode vanishes.

For a real test \(h\), write its quadratic on Fock space as \(X_h=d\Gamma(B_h)+A^\dagger(C_h)+A(C_h)\). The convention for the symmetric pair kernel absorbs the constant in the creation formula. The kernel \(B_h\) of the number-preserving part is Hermitian. For any fixed \(N\) it satisfies
\[
 |B_h(k,l)|\le c_N\sqrt{\langle k\rangle\langle l\rangle}\langle k-l\rangle^{-N}
\]
in both radiation and material blocks. For the pair kernel, use the rapid spatial decay in \(k+l\) and four time integrations by parts for two leading radiative modes. At comparable opposite momenta their weighted pair coefficient \((\langle k\rangle+\langle l\rangle)C_h(k,l)\) is \(O(K^{-2})\) times the spatial decay. A radiative error gives \(O(K^{-3})\), a mixed radiation–material term gives \(O(K^{-5/2})\), and two material terms decay faster. Noncomparable modes use the spatial decay alone. These bounds give Hilbert–Schmidt kernels \(C_h\) and \((\langle k\rangle+\langle l\rangle)C_h\) in two spatial dimensions.

## Essential self-adjointness

Let \(a\) denote multiplication by \(\langle k\rangle\) on the one-particle space, and \(E=1+d\Gamma(a)\). Finite-particle vectors with finite mode support form a graph core for \(E\). The number kernel estimate and a Schur estimate bound \(B_h a^{-1}\) and \(a^{-1/2}B_h a^{-1/2}\). The same argument gives a bounded \(a^{-1/2}[B_h,a]a^{-1/2}\), using \(|\langle k\rangle-\langle l\rangle|\le|k-l|\).

On the \(n\)-particle sector use \(\|(B_h)_i\psi\|^2\le c^2\|a_i\psi\|^2\). For \(i\ne j\) the form bound on both slots gives \(|\langle(B_h)_i\psi,(B_h)_j\psi\rangle|\le c^2\langle\psi,a_i a_j\psi\rangle\). Summing all terms yields \(\|d\Gamma(B_h)\psi\|\le c\|d\Gamma(a)\psi\|\), with a constant independent of \(n\). Its commutator form with \(E\) is bounded by \(c\langle\psi,E\psi\rangle\). Hilbert–Schmidt pair creation and annihilation have norms between fixed sectors bounded by a constant times the adjacent particle numbers. Their commutator form with \(E\) has the same bound with the energy-weighted pair kernel in place of \(C_h\). Since \(d\Gamma(a)\) dominates the number operator, \(X_h\) is \(E\)-bounded and satisfies the form commutator estimate for Nelson's theorem. It is essentially self-adjoint on the stated graph core. [Nelson commutator theorem, Corollary B.2](https://link.springer.com/article/10.1007/s00220-025-05282-w)

## Strong locality of the spectral projections

Let \(O=O_{\mathrm{base}}\times\mathbb T_y\) be an open cylinder containing the support of \(h\), with \(O_{\mathrm{base}}\) open in the quotient spacetime. Let \(\mathcal A(O)\) be the von Neumann algebra generated by the Weyl unitaries of real curvature tests supported in \(O\). For \(\epsilon>0\) use a real even compactly supported smooth spatial mollifier of integral one with radius \(\epsilon\). For sufficiently small \(\epsilon\), each smeared curvature at an event of the support of \(h\) has spatial support within \(O\) at that time. Its equal-time Weyl unitary is a strong limit of Weyl unitaries supported in \(O\) by taking smooth time mollifiers to a delta. The strong convergence follows from one-particle norm convergence since the spatial smearing rapidly suppresses the mode functions uniformly at nearby times. Thus the centered square of each spatially mollified field is affiliated with \(\mathcal A(O)\).

At fixed \(\epsilon\) approximate the spacetime integral of the centered squares by finite Riemann sums. Each sum on the intersection of its field-square domains is symmetric and invariant under the commutant unitaries, together with its action. On the finite-mode core its kernels satisfy the relative and commutator bounds with the number operator, since the fixed spatial mollifier gives rapid decay in both mode indices. Nelson's theorem gives a self-adjoint closure, so the closure of the symmetric sum on the intersection is this same operator, which remains affiliated. The Riemann sums converge on the core because the one-particle coefficients of the mollified fields are norm-continuous in spacetime. The mollified integral is essentially self-adjoint by the same number-operator bounds. Core convergence gives strong resolvent convergence to the integral, with resolvents still in \(\mathcal A(O)\).

Finally the integral kernels are those of \(X_h\) multiplied on both indices by the mollifier multipliers. These are uniformly bounded and tend to one for each fixed mode. Hilbert–Schmidt convergence for the pair term and column convergence for the number term show convergence on the finite-mode core as \(\epsilon\to0\). The self-adjoint limit is again obtained in strong resolvent sense and is affiliated with \(\mathcal A(O)\). At positive metric-spacelike separation one can choose spacelike open cylinders \(O_1,O_2\) around the two compact test supports. Their curvature Weyl algebras commute by finite propagation of the full linear bracket. Hence all spectral projections of the two Wick squares commute. The conclusion uses the retained axial modes and applies to this linear curvature observable in the specified state. The nonlinear algebra and the spacetime instantaneous joint strain–vorticity density remain open. [Locality of the unprojected linear bracket](https://github.com/the-omega-institute/trureturing-experiments/pull/1943)

## Replay

The script checks the pair commutator with the comparison energy in a two-mode polynomial Fock model using rational arithmetic. It also checks finite number-term fixtures, the one-particle frequency inequality used in the form estimate, and exact dyadic shell bounds for the energy-weighted kernels. The proof of continuum locality uses the resolvent limits above.

~~~sh
python3 -B ch39-odd-curvature-observables.py
~~~
