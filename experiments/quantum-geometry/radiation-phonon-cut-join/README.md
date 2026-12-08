# The resonant radiation phonon cubic on primitive momentum rays

The conformally invariant radiation pressure model on a prescribed flat FLRW geometry has an exact cubic resonance on every directed primitive momentum ray of the three-torus. After a constant particle phase change, its operator at fixed ray weight is the cut-and-join operator on partitions. This identifies the full finite-weight spectrum and the self-adjoint domain of the resonant cubic model. [Research issue #2172](https://github.com/the-omega-institute/trureturing-experiments/issues/2172)

## The conformal cubic

Take metric \(g=\ell(\eta)^2(-d\eta^2+dx^2)\) on the \(2\pi\)-periodic spatial torus of coordinate volume \({\cal V}=(2\pi)^3\). The irrotational pressure action is \(\int\sqrt{-g}\,\kappa X^2\), with \(X=-g^{ab}\partial_a\Phi\partial_b\Phi\) and \(\kappa>0\). This gives radiation because \(\rho=2XP_X-P=3P\). The factor \(\ell^4\) from the volume cancels the factor \(\ell^{-4}\) from \(X^2\). In conformal coordinates the action is exactly the flat pressure action. Use \(\Phi=\mu\eta+\pi\) with \(\mu>0\). Fix the total shift charge at its homogeneous value \(4\kappa\mu^3{\cal V}\) and quotient constant shifts. In the perturbed canonical variables this sets the zero Fourier coefficient of the shifted momentum to zero.

Let \(A=12\kappa\mu^2\), \(\varphi=\sqrt A\,\pi\), \(c=1/\sqrt3\), and \(g_3=4\kappa\mu/A^{3/2}\). The quadratic conformal Lagrangian is
\[
 \tfrac12\left((\varphi')^2-c^2|\nabla\varphi|^2\right),
\]
and its cubic term is \(g_3\varphi'[(\varphi')^2-|\nabla\varphi|^2]\). The canonical Legendre expansion gives the cubic Hamiltonian
\[
 H_3=g_3\int\!:\bigl(\Pi|\nabla\varphi|^2-\Pi^3\bigr):\,dx ,
\]
where \(\Pi\) is the shifted canonical momentum in the \(\varphi\) normalization. This follows because the quadratic Legendre term differs from \(\Pi^2/2\) by a term quadratic in \(\varphi'-\Pi\), which starts at order four. Use normal ordering at a finite radial cutoff before selecting resonances. The pressure-action starting point is the usual irrotational fluid effective action. [Son, relativistic pressure action](https://arxiv.org/abs/hep-ph/0204199)

## The on-shell vertex

For the nonzero traveling Fourier modes take \(\omega_k=c|k|\) and the coefficient of \(a_ke^{ik\cdot x}\) in \(\varphi\) to be \((2{\cal V}\omega_k)^{-1/2}\). The coefficient in \(\Pi\) is \(-i\omega_k\) times this, with conjugate coefficients for creation. In the ordered sum with creator \(a_k^\dagger\), \(k=p+q\), and annihilators \(a_p,a_q\), the cubic coefficient is
\[
 \frac{-i g_3}{2\sqrt{2{\cal V}}\sqrt{\omega_k\omega_p\omega_q}}\,
 \bigl[\omega_k\,p\!\cdot q+\omega_p\,k\!\cdot q+
       \omega_q\,k\!\cdot p-3\omega_k\omega_p\omega_q\bigr].
\]
Here the two momentum placements in the gradient term are symmetrized over the ordered sum. For distinct \(p,q\) the two orderings together give the resulting occupation matrix entry. The formula applies once when \(p=q\).

Energy conservation is \(|p+q|=|p|+|q|\). With zero modes removed this holds exactly when \(p,q\) lie on the same directed ray. Thus \(p=nd,\ q=md\) for positive integers \(n,m\) and a primitive signed lattice vector \(d\). Each dot-product term on this ray equals \(\omega_k\omega_p\omega_q/c^2\), so the coefficient is
\[
              -\frac{3i g_3}{\sqrt{2{\cal V}}}
                    \sqrt{\omega_k\omega_p\omega_q}.
\]
The nonzero vertex survives exact collinearity. Its Hermitian conjugate is the reverse resonance. All three-creation and three-annihilation terms have nonzero free frequency sum.

## Spectrum on a ray

Write \(a_n\) for the mode \(nd\), and set
\[
 C_d=\frac{3g_3 c^{3/2}|d|^{3/2}}{\sqrt{2{\cal V}}},\qquad
 {\cal W}=\frac12\sum_{n,m\ge1}\sqrt{nm(n+m)}
       \bigl(a_{n+m}^\dagger a_n a_m+
             a_n^\dagger a_m^\dagger a_{n+m}\bigr).
\]
Conjugation by \(\exp(-i\pi N_{\rm particles}/2)\) sends \(a_n\) to \(i a_n\), so the ray Hamiltonian becomes \(2C_d{\cal W}\). It preserves the integer ray weight \(N=\sum_n n\,a_n^\dagger a_n\). Occupations of weight \(N\) correspond to partitions of \(N\).

With the Hall inner product on symmetric polynomials, the normalized occupation basis maps to normalized power-sum monomials, with \(a_n^\dagger=p_n/\sqrt n\) and \(a_n=\sqrt n\,\partial_{p_n}\). Under this map,
\[
 {\cal W}=\frac12\sum_{n,m\ge1}
       \left[nm\,p_{n+m}\partial_{p_n}\partial_{p_m}
             +(n+m)p_np_m\partial_{p_{n+m}}\right].
\]
This is the standard cut-and-join operator, diagonal on the Schur basis. At partition \(\lambda\) its eigenvalue is the sum of the column-minus-row contents of its boxes, equal to
\[
 \frac{\kappa_\lambda}{2}
   =\frac12\sum_i\lambda_i(\lambda_i-2i+1).
\]
The maximum is \(N(N-1)/2\) at the one-row partition. Transposing the diagram changes its sign and gives the minimum. Hence
\[
             \|2C_d{\cal W}|_{N}\|=C_d N(N-1).
\]
The identification uses the standard symmetric-function spectrum, applied here to the derived acoustic vertex. [Goulden, transpositions and symmetric functions](https://doi.org/10.1090/S0002-9947-1994-1249468-3)

## The resonant operator

Let \(H_0=d\Gamma(c|k|)\) over the nonzero modes. Below any bounded free energy there are finitely many modes and finitely many occupation vectors. The resonant operator preserves every free energy eigenspace and its primitive ray weights and is a finite Hermitian matrix on each such eigenspace. The orthogonal direct sum of these matrices is self-adjoint on the domain for which the sum of their squared output norms is finite. Finite free energy support is a core, and the operator strongly commutes with \(H_0\).

For a set of ray weights \(N_d\) the energies are \(E_d=c|d|N_d\), and the total energy is \(E=\sum_d E_d\). The exact norm on this simultaneous weight block is the sum of the ray norms, since the extreme Schur eigenvectors can be chosen with a common sign. Using \(|d|\ge1\), the block norm obeys
\[
 \sum_d C_d N_d(N_d-1)
 \le \frac{3g_3}{\sqrt{2{\cal V}c}}\sum_d E_d(E_d-c)
 \le \frac{3g_3}{\sqrt{2{\cal V}c}}E(E-c).
\]
Unit primitive rays with one-row Schur vectors attain this bound for every integer weight. Thus \(D(H_0^2)\subset D(H_{\rm res})\) and the inclusion is continuous in the corresponding graph norms. It is strict. Single phonons along distinct primitive vectors \((n,1,0)\) have no resonant transition and admit square-summable superpositions outside \(D(H_0^2)\). The resonant operator is unbounded relative to \(H_0\) on the finite-energy core, since the exact one-ray extrema grow quadratically in free energy. For example, one-row Schur vectors on a unit ray with amplitudes \(N^{-2}\) give a vector in \(D(H_0)\) outside \(D(H_{\rm res})\). The cubic truncation \(H_0+\lambda H_{\rm res}\) has branches unbounded below at high ray weight for every nonzero real \(\lambda\).

With a sharp spatial cutoff, keep the other modes as free spectators. The resonant cutoff operator agrees with the full resonant operator on any bounded free-energy sector once the cutoff contains that sector. The same \(H_0^2\) bound holds uniformly, since the high omitted occupations are spectators and the retained ray blocks are compressions of the finite-weight matrices. This gives cutoff convergence on \(D(H_0^2)\) and strong resolvent convergence on the full Fock space. The unitary groups also converge strongly, uniformly over bounded time intervals, by exact agreement on the finite-energy core and unitary norm bounds. The result quantizes the selected resonant cubic of the pressure model. Metric backreaction and the evolution under the full pressure Hamiltonian remain open here.

## Replay

    python3 -B ch39-radiation-phonon-cut-join.py

The recorded replay used Python 3 and NumPy 2.5.5. It verifies the signed radiation vertex and the lattice resonance, then compares occupation-block eigenvalues with the Schur content sums. It checks the one-ray quadratic growth across increasing free weights.
