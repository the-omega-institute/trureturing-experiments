# Coherence on faster-than-radiation expansion

On a prescribed smooth spatially flat tail \(a(\eta)\asymp\eta^q\), where \(q>1\) and space is \(\mathbb R^3\), assume \(\partial_\eta^j a=O(a\eta^{-j})\) for the derivatives used. For each scalar \(m>0\), let \(t'(\eta)=a\) and
\[
 \omega^2=k^2+m^2a^2+(6\xi-1)a''/a,\qquad
 \theta(\eta,k)=mt(\eta)-\int_\eta^\infty(\omega(s,k)-ma(s))\,ds .
\]
For late time \(\omega>0\), and \(\theta'=\omega\). The phase integral converges since \(|\omega-ma|\lesssim (k^2+\eta^{-2})/a\). Fix the exact out phase using \(v\sim(2\omega)^{-1/2}e^{-i\theta}\) and its first derivative. Consider homogeneous and isotropic quasifree state differences from this out basis with time-independent rapidly decaying \(n(k)\) and \(z(k)\). A choice of proper-time origin \(t\) fixes the phase in \(z\); the product \(z e^{-2imt}\) is invariant if the origin and phase convention change together.

With \(\delta=(\eta\omega)^{-1}\), the Liouville integral gives \(O(\delta)\) relative errors uniformly in \(k\) at large \(\eta\). To see this \(\omega\asymp (k^2+m^2a^2)^{1/2}\), \(\partial_\eta^j\omega=O(\omega\eta^{-j})\), and \(\omega(s)\gtrsim\omega(\eta)\) for \(s\ge\eta\); integrate \(O(1/(\eta^2\omega))\) against \(d\eta\). The phase choice satisfies \(\left|\theta-mt\right|\lesssim (1+k^2)\eta^{1-q}\). Thus dominated convergence with momentum moments gives
\[
 a^3\Delta\rho \longrightarrow \hbar m M,\qquad
 a^3\Delta P-\hbar m(4\xi-1)\operatorname{Re}(e^{-2imt}Z)\longrightarrow0,
 \qquad (M,Z)=\int(n,z)\frac{d^3k}{(2\pi)^3}.
\]
The proper-energy mode factor is \(S_\rho=|v'|^2+(k^2+(ma)^2)|v|^2+(6\xi-1)(\mathcal H (|v|^2)'-\mathcal H^2|v|^2)\). In the following mode limits each fixed \(k\) is held constant. For out modes \(S_\rho/a\to m\) and \(S_\rho^{\mathbb C}/a\to0\), where polarization replaces Hermitian products by symmetric complex products. In the pressure the leading complex-polarized bracket is \((1-4\xi)v'^2+(4\xi-1)m^2a^2v^2\), which gives \(m a(4\xi-1)e^{-2i\theta}+o(a)\). The corresponding two Hermitian terms cancel at order \(a\). The terms from \(k^2,\mathcal H,\mathcal H'\) are lower order. This bracket has the overall proper \(1/(2a^4)\) normalization, and the relative covariance has weights \(2n\) and \(2\operatorname{Re}(z\,\cdot)\).

For a finite signed list define \(D=\hbar\sum_i c_i m_i M_i\) and \(Z_m=\hbar m\sum_{i:m_i=m}c_i(4\xi_i-1)Z_i\). The relative pressure divided by \(a^{-3}\) tends to zero if and only if all \(Z_m=0\). Necessity follows by testing the finite trigonometric sum against \(e^{2imt}\) in normalized long intervals \([T,2T]\), using \(m>0\) and the frequency separation. For \(n(k)=s(k)^2,\ z(k)=s(k)\sqrt{1+s(k)^2}\) with a smooth nonzero radial \(s\ge0\) of compact support, the corresponding pure squeezed covariance obeys \(|z|^2=n(n+1)\) and \(Z>0\). Thus a positive dust energy coefficient does not itself imply small pressure on this faster tail.

On a putative smooth dust tail take \(q=2\), \(a=B\eta^2(1+o(1))\), \(\eta a'/a\to2\), \(\eta^2a''/a\to2\) and symbol bounds through the requisite derivative orders. The proper Einstein pressure is proportional to \( -(2\mathcal H'+\mathcal H^2)/a^2=o(a^{-3})\) since the \(\eta^{-2}\) terms cancel. The ideal classical pressure is \(O(a^{-4})\), as is any homogeneous radiation part of the conformal vacuum stress. Its remaining geometric terms are of fourth curvature order. A curvature-squared local tensor is \(O((\eta a)^{-4})\) here. For massive fields, the uniform WKB construction bounds the physical-mass fourth-order-subtracted out stress by \(O((\eta a)^{-6})\) at fixed m. Use \(\omega_0=\sqrt{k^2+m^2a^2}\) at degree zero and \((6\xi-1)a''/a\) at degree two. At fixed \(k\), each derivative costs \(\eta^{-1}\) in the symbol bounds. Canceling through degree six leaves a relative oscillator residual \(O((\eta\omega_0)^{-8})\). The future Volterra estimate then gives \(O((\eta\omega_0)^{-7})\) relative errors in the first jets. The trial stress after subtracting degrees zero, two and four is \(O(\omega_0(\eta\omega_0)^{-6})\). The integrable error is controlled by \(a^{-4}\int k^2\omega_0(\eta\omega_0)^{-6}\,dk\), as in the radiation out estimate. Fix total \(\Lambda=0\). The time-time Einstein equation requires \(D=3B/(2\pi G)>0\), since \(a^3H^2=a'^2/a\to4B\). The spatial equation requires every \(Z_m=0\). This constrains smooth expansion with classical dust leading derivatives; it leaves open a solution with fast subleading metric oscillations that contributes at leading order to \(a''\).

The adiabatic subtraction is the physical-mass prescription of Parker and Fulling. Their stress construction and later sixth-order FLRW calculations provide the local coefficients used here. [Parker and Fulling, homogeneous stress](https://doi.org/10.1103/PhysRevD.9.341) · [Kaya and Tarman, sixth adiabatic order](https://arxiv.org/abs/1104.5562)

## Replay

Run from this directory.

    python3 ch39-fast-expansion-coherence.py

The fixture uses a conformally coupled massive field on \(a=\eta^2\). It checks the momentum-integrated, phase-rotated coefficient with two quadrature meshes, then checks frequency isolation for a signed list. The first-jet replay uses the leading trial frequency. The exact-mode errors are bounded in the proof. [The radiation phase threshold](https://github.com/the-omega-institute/trureturing-experiments/blob/c84b97c636afcf5a1b70cf075ec56c7b6bcd4542/experiments/quantum-geometry/radiation-pressure-coherence/README.md) · [Absolute subtracted stress on radiation](https://github.com/the-omega-institute/trureturing-experiments/blob/9edbd64f9b1e9eff28f1f4d9fee0eec01247a0c0/experiments/quantum-geometry/radiation-out-vacuum/README.md)
