# Translation averaging changes the locality of curved Fock readouts

The free local-curl Fock state on the curved periodic LRS background has a well-defined projection to zero total momentum. This projection annihilates every linear curl insertion between invariant states. Averaging quadratic observables over spatial translations still gives nonzero invariant operators. Two such averages can have a nonzero commutator even when the original spacetime smearings are spacelike separated. [Local curl state](https://github.com/the-omega-institute/trureturing-experiments/tree/8c3c84423fff34937382adf2cb12e6e453b43f9f/experiments/quantum-geometry/curved-curl-state) · [Research issue #1807](https://github.com/the-omega-institute/trureturing-experiments/issues/1807)

## Momentum projection

On the marked spatial torus take the normalized real æther curl \(j=sM_P\sqrt\alpha\,(\partial_{x_1}\delta u_{x_2}-\partial_{x_2}\delta u_{x_1})\) on the exact LRS solution. It is one component of the normalized two-field curl. Its two-point and causal kernels are the corresponding components of \(-\Delta_\perp W_q\) and \(-\Delta_\perp E_q\). The auxiliary pair has positive-frequency Cauchy data invariant under spatial translations. The finitely many small Fourier modes can also be chosen translation invariant, by taking the same Gaussian in the two real cosine and sine copies of each opposite-momentum pair. The pure Fock state then carries the unitary torus translations \(\mathcal U(a)\) with invariant vacuum \(\Omega\). No spatially homogeneous oscillator occurs in \(j\).

Let \(\Pi_0=\int\mathcal U(a)\,da\) in probability Haar measure. This is the orthogonal projector to the invariant Fock subspace. The total momentum of a many-body basis vector is the sum of all its oscillator momenta, so this is the \(P=0\) projector. Work on the finite-particle domain, where the spatially or spacetime-smeared linear operators and their finite-degree products are defined. Integrals of translates are defined on each particle-number sector from their continuous one-particle coefficients.

The \(k\)-component of \(j(f)\) shifts total momentum by \(k\), with a common sign fixed by the convention for \(\mathcal U\). Every component has \(k\ne0\). Consequently \(\Pi_0 j(f)\Pi_0=0\), including for spacetime-smoothed tests. The vacuum expectation of \(\Pi_0 j(f)^2\Pi_0\) is \(\|j(f)\Omega\|^2>0\) for any \(f\) with nonzero positive-frequency component. The map \(A\mapsto\Pi_0 A\Pi_0\) thus fails to preserve multiplication on these polynomial insertions. Invariant quadratics preserve the invariant subspace and give operators there.

## Equal-time formula and spacetime localization

Use the orthonormal spatial Fourier basis \(V_{\mathrm{coord}}^{-1/2}e^{ik\cdot x}\) in the canonical coordinate measure \(d^3x\), with \(V_{\mathrm{coord}}\) the coordinate volume of the torus. Denote the Fourier coordinates by \(j_k(t)\), with \(j_k^*=j_{-k}\), and use the same basis for all spatial tests. Translation averaging still uses probability Haar measure. For a real smooth spatial test \(f\), put \(q_f=j(t_0,f)\) and \(v_f=\partial_t j(t_0,f)\) at an interior time. The equal-time relation follows from the canonical coordinate \(q\), whose momentum differs from \(\dot q\) by a configuration term, and from the one transverse Laplacian in the curl commutator. In Fourier coordinates it is
\[
 [j_k,j_\ell]=0,\qquad
 [j_k,\dot j_\ell]=i|k_\perp|^2\mathbf1_{\ell=-k}.
\]
Use normal ordering in the chosen translation-invariant vacuum. With \(\tau_a f\) the spatial translate of \(f\), define
\[
 A_f=\int :q_{\tau_a f}^{\,2}:\,da,\qquad
 B_g=\frac12\int :(q_{\tau_a g} v_{\tau_a g}+v_{\tau_a g}q_{\tau_a g}):\,da .
\]
Equivalently these are the zero-total-momentum parts of the two original quadratics. Haar integration pairs \(k\) with \(-k\) and gives the Fourier weights \(|\widehat f(k)|^2\) and \(|\widehat g(k)|^2\). Since the commutators of the linear fields are scalar, the equal-time relations give the exact vacuum matrix element
\[
 \langle\Omega,[A_f,B_g]\Omega\rangle
 =2i\sum_{k\in\Lambda}
 |\widehat f(k)|^2|\widehat g(k)|^2|k_\perp|^2
 \langle\Omega,j_k(t_0)j_{-k}(t_0)\Omega\rangle .
\]
Normal ordering subtracts scalar terms and leaves this commutator unaffected. Each summand after division by \(i\) is nonnegative. The covariance on retained nonaxial modes is positive, so the expression is nonzero if \(g\) is a translate of a real \(f\) with some nonzero nonaxial Fourier coefficient. The sums converge because \(f,g\) are smooth and the mode covariances grow at most polynomially.

Take \(f\) supported in a small ball, with nonzero transverse derivative, and choose a translate \(g\) supported in a disjoint ball with positive separation. Let \(h_\delta\) be a real smooth approximate delta supported in a time window of radius \(\delta\) about \(t_0\), with integral one. Replace \(q_f,v_f\) by the spacetime fields \(j(h_\delta f)\) and \(j(-h_\delta' f)\), and likewise for \(g\). For sufficiently small \(\delta\) all points of the two original supports are metric-spacelike separated, by the finite coordinate speed on the compact interior slab. Their local polynomial operators commute by the causal kernel. Haar averaging each polynomial separately produces invariant operators with the full spatial torus available to their translated tests.

The two vacuum contractions of the spacetime-smoothed averages converge to the equal-time expression. For every Fourier label the configuration and velocity mode evaluations converge by smooth time evolution and by integration by parts in the time smearing. Polynomial bounds on their Cauchy-data matrices, uniform on the compact time window, combine with the rapidly decreasing \(f,g\) coefficients and give an integrable majorant for each finite Wick contraction sum. Since the equal-time matrix element is nonzero, the two spacetime-smoothed averages already have a nonzero commutator for small positive \(\delta\). The vacuum and the two averaged operators lie in the invariant sector, so the same matrix element certifies noncommutativity there. The time-regularized polynomial tests are smooth compact spacetime kernels. [Acoustic polynomial Wick algebra](https://github.com/the-omega-institute/trureturing-experiments/pull/1795)

This result concerns the free translation projection and separately averaged local polynomials. Local relational readouts carrying a reference system and the interacting constraint algebra remain open.

## Replay

The replay uses the two opposite-momentum occupation oscillators and evaluates the required finite-particle vectors algebraically. It checks the one-particle projection, the nonzero pair creation contribution, and the commutator coefficient in the invariant vacuum using exact complex rational coefficients. The exact spacetime-locality and small-window results use the analytic proof.

~~~sh
python3 -B ch39-translation-average-locality.py
~~~
