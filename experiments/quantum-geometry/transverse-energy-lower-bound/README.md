# A lower bound for the sampled transverse energy

In the all-order homogeneous Gaussian of the aligned transverse model, the positive-measure operator has a state-independent lower bound when its temporal weight is \(g^2\) for real smooth \(g\) supported in the interior of the conformal interval. The bound is finite for a spatial point mass and uniform in the Fourier cutoff. It extends to the self-adjoint strong resolvent limit. [Research issue #2124](https://github.com/the-omega-institute/trureturing-experiments/issues/2124) · [Positive spatial measure operators](https://github.com/the-omega-institute/trureturing-experiments/pull/2127) · [All-order Gaussian frame](https://github.com/the-omega-institute/trureturing-experiments/pull/2123)

## A positive-frequency identity at finite cutoff

Use the local completed-square density of #2120 on the expanding aligned radiation branch with \(c_2\ge0\) and \(M^2\ge0\). Absorb its positive factor \(\lambda/2\) into the squared linear fields. Thus at cutoff \(R\) its projected quantum density in the selected Gaussian is \(\sum_a :\Phi_{a,R}(\eta,x)^2:\), where the real fields \(\Phi_{a,R}\) are components of the shifted momenta, the two curls, and the two undifferentiated covectors with their nonnegative potential weights. All their prefactors are smooth. For example the two potential square roots are proportional to \(\sqrt{3c_2/c_{14}}\,\ell h\) and \(|M|\ell\), with zero components omitted. The fields evolve with the isolated transverse Hamiltonian. Here all operators and cutoff compressions are normal ordered in the same Gaussian.

For \(\alpha\in\mathbb R\), put
\[
 O_{a,\alpha,R}(x)=\int e^{i\alpha\eta}g(\eta)\Phi_{a,R}(\eta,x)\,d\eta .
\]
On finite particle vectors, Parseval gives the integral of \(g^2:\Phi_{a,R}^2:\) as the all-frequency integral of
\[
 \big\|O_{a,\alpha,R}(x)\psi\big\|^2
       -\big\|O_{a,\alpha,R}(x)\Omega\big\|^2\|\psi\|^2
\]
with factor \(1/(2\pi)\). This difference of quadratic forms is even in \(\alpha\). In fact \(O_{a,-\alpha,R}=O_{a,\alpha,R}^*\), and the commutator of these two linear fields is a scalar, which cancels between the two terms. Let \(\nu\) be a finite nonnegative spatial measure on the torus. Summing over \(a\) and integrating in \(x\) yields
\[
 \langle\psi,H_R\psi\rangle\ \ge\
 -\frac{\|\psi\|^2}{\pi}\int d\nu(x)\int_0^\infty
       \sum_a\big\|O_{a,\alpha,R}(x)\Omega\big\|^2\,d\alpha .
\]
Only the creation part of each field contributes on the vacuum. This is the worldline frequency-splitting argument applied to the specified positive local squares. [Worldline quantum inequality](https://arxiv.org/abs/gr-qc/9910060) · [Flat-spacetime frequency-splitting bound](https://arxiv.org/abs/gr-qc/9805024)

## Uniformity in the Fourier cutoff

Use the all-order frame of #2118. For each mode with \(r=|k|\) in the common high sector, its creation coefficient splits into a smooth row of size \(O(\sqrt r)\) times the block-diagonal creation propagator, plus a remainder rapidly decreasing in \(r\) with every fixed number of time derivatives. To verify the derivative bounds for the remainder, differentiate the evolution difference \(V_r-U_r\) using
\[
 \partial_\eta(V_r-U_r)=G_r(V_r-U_r)+E_r V_r.
\]
The diagonal \(G_r\) has size \(O(r)\), its correction derivatives have bounded size, and \(E_r\) decreases rapidly in every fixed time derivative norm. Duhamel gives the zeroth-order rapid bound. The differential identity and the polynomial derivative bounds for the full propagator yield the other derivative bounds by induction. Multiplication by the smooth local field symbol does not affect rapid decrease.

The creation generator is \(+iD_{r,-}(\eta)\), with \(D_{r,-}\ge c r I\). For \(\alpha\ge0\) the inverse of \(i(\alpha I+D_{r,-})\) has size \(O((\alpha+r)^{-1})\), as do its derivatives of every fixed order since the leading frequency matrix is time independent. Repeated time integration by parts against the compactly supported \(g\) thus gives arbitrary inverse powers of \(1+\alpha+r\) for the coefficient of \(O_{a,\alpha,R}(x)\Omega\). For the rapidly decreasing remainder, time derivatives and the factor \(e^{i\alpha\eta}\) give arbitrary inverse powers in both \(\alpha\) and \(r\). The spatial point contributes a phase of modulus one. The estimates are uniform in \(x\) and retain both species and polarizations.

Consequently for any \(N\),
\[
 \sum_a\big\|O_{a,\alpha,R}(x)\Omega\big\|^2
    \le C_{N,g}\sum_k (1+\alpha+|k|)^{-2N}.
\]
For \(2N>4\), the right-hand side is integrable on \([0,\infty)\) after summing the three-dimensional lattice. As \(R\) increases, the vacuum norm sum increases to its full one-particle value. The value is spatially constant because the frame and the dynamics are homogeneous. Therefore one admissible finite lower bound is \(-\nu(\mathbb T^3)b_g\), where
\[
 b_g=\frac1\pi\int_0^\infty
        \sum_a\|O_{a,\alpha}(0)\Omega\|^2\,d\alpha .
\]
The statement holds on a core for each cutoff and hence for its self-adjoint realization. Strong resolvent convergence of the positive-measure construction preserves this common spectral lower bound. For example the continuous functional calculus gives zero for every compactly supported function supported strictly below it. The bound applies to the isolated transverse quadratic with the specified square time weight. The nonlinear dynamics of the complete marked constraint remain open.

## Replay

    python3 -B ch39-transverse-energy-lower-bound.py

The replay compares the frequency-integral lower bound with the exact lowest energy of a sampled oscillator. The analytic fixture uses a Gaussian time profile to make the Fourier integrals explicit, while the continuum argument above uses compact interior support.
