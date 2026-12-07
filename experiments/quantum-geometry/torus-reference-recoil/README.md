# Local readouts with a quantum position reference on the torus

A static quantum position reference retains the local curl algebra under the combined zero-total-momentum constraint. Giving that reference finite free mass changes the observables anchored to its instantaneous position. Their unequal-time commutator has a nonzero vacuum-to-two-quanta matrix element even when the underlying relative spatial and time windows are metric-spacelike. [Curved curl field](https://github.com/the-omega-institute/trureturing-experiments/pull/1788) · [Field-only averaging](https://github.com/the-omega-institute/trureturing-experiments/issues/1807) · [Quantum reference-frame dynamics](https://arxiv.org/abs/1712.07207)

## The combined translation constraint

Use the translation-invariant curved free curl Fock representation \(\mathcal F\), with \(U(a)=\exp(-ia\cdot P)\) for its marked spatial translations. Add a reference with position \(a\) in the same torus and Hilbert space \(L^2(\mathbb T^3,da)\) for probability Haar measure. On \(\mathcal F\)-valued functions the joint translation by \(b\) acts as \(\Psi(a)\mapsto U(b)\Psi(a-b)\). The invariant space consists of
\[
(\mathcal I\psi)(a)=U(a)\psi,\qquad \psi\in\mathcal F .
\]
Indeed multiplication pointwise by \(U(a)^*\) trivializes the joint action to translations of the argument alone. Haar-invariant square-integrable functions are constant almost everywhere, and Haar probability gives an isometry. In these coordinates \(P_{\rm ref}\mathcal I=-\mathcal I P\).

For a spacetime field observable with point or smeared time label \(t\), its fiberwise operator anchored at the reference position is
\[
(\mathcal A(t)\Psi)(a)=U(a)A(t)U(a)^*\Psi(a).
\]
It commutes with the joint translations and restricts to \(A(t)\) under \(\mathcal I\). This construction applies to the curved free fields in the fixed Fock representation, on their finite-particle domain. With a static reference the exact relative operators therefore have the original commutator and its metric causal support. Every invariant state can be represented this way, independently of any spatial localization of a reference-coordinate wavefunction.

## Free reference recoil

Take a fixed positive reference mass \(M\) with \(H_{\rm ref}=P_{\rm ref}^2/(2M)\), the Euclidean square in the marked coordinate torus. Evolve the independent reference from \(t_0\) to \(t\), while using the original freely evolved curved field \(A(t)\). The resulting anchored operator on the invariant space is
\[
 A_M(t)=e^{i(t-t_0)P^2/(2M)} A(t)e^{-i(t-t_0)P^2/(2M)}.
\]
Only the reference translation dynamics introduce the new unitary, so the formula uses the existing curved field modes on the fixed Fock representation. No choice of instantaneous Fock identification is needed.

Take \(A(t)\) and \(B(t')\) to be one real normalized curl component smeared with real smooth spatial profiles \(f,g\), respectively. Let \(|1_k\rangle\) be a selected one-particle state at a nonaxial spatial momentum \(k\), and \(|2_k\rangle\) its normalized double occupation state. Write
\(a_k(t)=\langle 1_k|A(t)|0\rangle\) and
\(b_k(t')=\langle 1_k|B(t')|0\rangle\).
The only terms contributing to a vacuum-to-\(|2_k\rangle\) matrix element are two creations of that particular oscillator. The successive total momentum squares are \(0,|k|^2,4|k|^2\). Putting
\(\delta_t=(t-t_0)|k|^2/(2M)\) gives the exact expression
\[
 \langle 2_k|[A_M(t),B_M(t')]|0\rangle
 =\sqrt2\,a_k(t)b_k(t')\!
   \left[e^{i(3\delta_t+\delta_{t'})}
                  -e^{i(\delta_t+3\delta_{t'})}\right].
\]
The factor \(\sqrt2\) is the second creation coefficient. The leading difference for small time separation is \(i\sqrt2\,a_k(t)b_k(t')(t-t')|k|^2/M\) up to the common phase at coincident times. When \(t'=t_0\) the common phase tends to one at coincidence, and for fixed \(t,t'\) the same leading expression holds as \(M\) grows.

Choose a real smooth \(f\) supported in a ball with a nonzero horizontal Fourier coefficient. Such profiles can be chosen with nonzero coefficient at a specified nonaxial \(k\) by taking a short nonnegative bump on a region where the real part of the Fourier exponential has fixed sign. Since the free curl covariance in this mode is positive, one may choose a one-particle oscillator with \(a_k(t_0)\ne0\). Choose \(g\) as a translate of \(f\) to a separated ball. Then \(b_k(t_0)\) differs from \(a_k(t_0)\) by a phase and both stay nonzero for nearby times. On a compact interior slab the metric coordinate speed is uniformly bounded. Hence nearby distinct \(t,t'\) still have metric-spacelike pairs between the two spatial supports. Choose the separation small enough that \((t-t')|k|^2/M\) is nonzero and has magnitude less than \(2\pi\). The displayed matrix element is then nonzero. By continuity one can use smooth time weights supported in sufficiently small disjoint neighborhoods of \(t,t'\) and keep a nonzero matrix element. The corresponding original field smearings have zero commutator by the curved causal kernel. The comparison uses the same spatial and temporal windows before and after incorporating the shared quantum reference.

An equivalent infinitesimal check takes \(t'=t_0\). Define \(A_i=i[P_i,A(t_0)]\) and \(B_i=i[P_i,B(t_0)]\). Derivatives of translated tests have the same supports. Their equal-time spacelike commutativity gives
\[
 \partial_t[A_M(t),B(t_0)]\big|_{t=t_0}
 =\frac{i}{2M}[[P^2,A(t_0)],B(t_0)]
 =-\frac{i}{M}\sum_i A_iB_i.
\]
The free time derivative has separated support and vanishes in this commutator. The selected two-quanta matrix element of the last expression has the same sign and coefficient as the exact phase formula. This calculation requires only the finite-particle smooth-mode domain for differentiated tests.

An epoch-fixed readout can instead use the fiberwise anchored observable conjugated by the inverse reference kinetic evolution before the time-\(t\) reference evolution. The two reference unitaries cancel. This translation-invariant prescription evaluates the reference position at the chosen epoch \(t_0\), and its invariant-space observable is \(A(t)\) with the original local algebra. These are two different readings for a moving reference in the fixed-background model. Construction of local covariant readouts using dynamical material labels remains open. [Exact classical material labels](https://github.com/the-omega-institute/trureturing-experiments/pull/1734)

## Replay

The replay checks the exact discrete charges, phase exponents and creation factors. A test at \(\delta_t=\pi/2,\delta_{t'}=0\) uses the fourth roots of unity. Polynomial arithmetic checks the leading phase difference independently. This finite fixture tests the coefficient. The analytic support argument uses arbitrarily short separations and the exact curved modes.

~~~sh
python3 -B ch39-torus-reference-recoil.py
~~~
