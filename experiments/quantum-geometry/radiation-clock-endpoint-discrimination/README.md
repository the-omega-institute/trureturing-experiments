# Sharp high-energy distance between two clock endpoint measurements

The homogeneous volume-clock endpoint and the endpoint prescription from the scalar-clock reflection phase define two normalized measurements on the positive-charge sector. Their high-energy difference is of order \(\hbar/E_0\) on inputs supported above energy \(E_0\). The optimal distance with a retained qubit is exactly the sine of half the relative phase range. Coherent charge packets give a lower bound of at least a factor \(1/\sqrt2\) of this distance when the scalar outcome is recorded alone.

## Setting and distinguishability

Fix shear \(p\) and write \(E(J)=(p^2+C_sJ^2)^{1/2}\) for \(J>0\), with \(C_s>0\). Take \(E_0>|p|\) and restrict to \(E\ge E_0\). Use the endpoint measurements constructed by zero extension in \(J\), followed by the spectral measurement of \(i\hbar\partial_J\) on the full line. The two prescriptions first multiply by phases \(S(E)\) and \(M_\theta(E)\), where \(\theta\) is the reflecting scalar-clock boundary phase. Precomposing both measurements with the unitary multiplier \(S^*\) reduces the comparison to the same Fourier position measurement with phases \(1\) and \(D_\theta(E)=e^{i\Delta_\theta(E)}\). This precomposition preserves the high-energy space. [Volume and scalar clock endpoint measurements](https://github.com/the-omega-institute/trureturing-experiments/blob/d0dac5033b8372fa9e5391c08d5b1804318ca60c/experiments/quantum-geometry/radiation-volume-scalar-endpoint-readout/README.md)

Use total variation distance for scalar probability laws, with convention \(\sup_A|\mu(A)-\nu(A)|\). When an ancilla is retained, compare the scalar outcome together with the ancilla quantum state. The distance is then the optimal total variation after any outcome-dependent ancilla measurement. It equals half the integrated trace norm of the difference of the two unnormalized conditional ancilla densities. Indeed at each scalar outcome the effect projecting onto the positive part of the matrix difference realizes the positive variation. The total trace of the difference is zero after integration. The formula applies directly to the qubit construction below, which has continuous conditional matrices. The upper bound for any ancillary Hilbert space also follows by contractivity of trace distance under any subsequent measurement.

From the endpoint comparison, choose the continuous relative phase with \(\Delta_\theta(E)\to0\) as \(E\to\infty\). Uniformly in \(\theta\) at high energy, it satisfies
\[
 \Delta_\theta(E)=\frac{\hbar}{24E}
       +O((\hbar/E)^3)+O(e^{-2\pi E/\hbar}),
 \qquad
 \Delta_\theta'(E)=-\frac{\hbar}{24E^2}
       +O(\hbar^3/E^4)+O(e^{-2\pi E/\hbar}/\hbar).
\]
In particular for sufficiently large \(E_0/\hbar\), \(\Delta_\theta\) is strictly decreasing and positive on the high-energy space, for all \(\theta\). Write \(\omega=\Delta_\theta(E_0)\). The essential range lies on the phase arc \([0,\omega]\), with closure containing both endpoints. In this regime \(0<\omega<\pi\).

## Upper bound for all inputs

For a pure joint input \(f\) supported on the high-energy space, including any ancillary component, the overlap of the two premeasurement states is
\[
 \langle f,(D_\theta\otimes 1)f\rangle
      =\int e^{i\Delta_\theta(E(J))}\|f(J)\|^2\,dJ .
\]
After multiplication by the scalar \(e^{-i\omega/2}\) the real part is at least \(\cos(\omega/2)\) by the phase-arc property. The trace distance of the two pure states is consequently at most \(\sin(\omega/2)\). The Fourier position measurement and subsequent ancilla readout can only decrease this distance. For a mixed input one can purify in an additional ancilla and apply the same bound. This trace-distance upper bound is the numerical range argument for phase unitary discrimination. [Strategies for optimal single-shot discrimination of quantum measurements](https://arxiv.org/abs/1804.05856)

## A retained qubit approaches the supremum

Choose \(J_1,J_2>0\) distinct with \(E_i=E(J_i)>E_0\), and normalized smooth charge packets \(f_{i,\epsilon}(J)=\epsilon^{-1/2}w((J-J_i)/\epsilon)\), where \(w\) is a fixed smooth compactly supported \(L^2\)-unit vector. Use \(\epsilon\) small enough to keep the supports disjoint and in the high-energy space. Let \(g_\epsilon(x)\) be the common Fourier envelope, so the positions of the two translated packets in Fourier representation have amplitudes \(g_\epsilon(x)e^{iJ_i x/\hbar}\). The sign of the Fourier representation is chosen to diagonalize \(i\hbar\partial_J\). Its overall normalization gives \(\int|g_\epsilon|^2=1\).

In the two-dimensional ancilla with orthogonal basis \(0,1\), prepare
\[
       \frac{f_{1,\epsilon}\otimes|0\rangle+
             f_{2,\epsilon}\otimes|1\rangle}{\sqrt2}.
\]
On the support of packet \(i\) the phase multiplier approaches the constant \(e^{i\Delta_\theta(E_i)}\) uniformly as \(\epsilon\downarrow0\). Replacing it by this constant therefore changes the joint input after phase application by a vector with norm tending to zero. After the Fourier measurement the reference conditional qubit at \(x\) is the pure state with amplitudes \((e^{iJ_1 x/\hbar},e^{iJ_2 x/\hbar})/\sqrt2\) and scalar density \(|g_\epsilon(x)|^2\). Under the constant phase replacement the conditional amplitudes acquire the two phases \(e^{i\Delta_\theta(E_i)}\), with the same density. The conditional trace distance at every \(x\) is
\[
   \left|\sin\left(\frac{\Delta_\theta(E_1)-\Delta_\theta(E_2)}2\right)\right|.
\]
It is attainable by a qubit measurement conditioned on \(x\), for instance by undoing the known \(x\)-dependent diagonal phase on the qubit and then using the fixed optimal binary effect. Integration over \(x\) leaves the same distance. Trace-distance contractivity makes the error from the replacement vanish as \(\epsilon\downarrow0\). Taking \(E_1\) down to \(E_0\) and \(E_2\) to infinity therefore gives the exact assisted supremum
\[
 d_{\mathrm{qubit}}(E_0,\theta)=\sin(\omega/2)
          =\frac{\hbar}{48E_0}
              +O((\hbar/E_0)^3)+O(e^{-2\pi E_0/\hbar}).
\]
The packets are chosen at finite distinct energies in each approximation. A qubit suffices to approach the bound, and the upper bound already applies to arbitrary ancillary systems.

## Scalar outcomes alone

Without the qubit, use the normalized coherent sum \((f_{1,\epsilon}+f_{2,\epsilon})/\sqrt2\). The disjoint supports ensure this normalization. Up to the phase replacement above, the two scalar densities differ by
\[
 |g_\epsilon(x)|^2
       \left[\cos((J_2-J_1)x/\hbar+\delta)
                  -\cos((J_2-J_1)x/\hbar)\right],
 \qquad \delta=\Delta_\theta(E_2)-\Delta_\theta(E_1).
\]
Half its \(L^1\) norm is \(|\sin(\delta/2)|\) times the mean of the absolute sine with weight \(|g_\epsilon|^2\). The common density has the scaling \(|g_\epsilon(x)|^2=(\epsilon/\hbar)\rho(\epsilon x/\hbar)\), where \(\rho\) is an integrable probability density. For fixed \(J_2-J_1\ne0\), the oscillation frequency in this rescaled coordinate tends to infinity as \(\epsilon\downarrow0\). The weighted mean converges to \(2/\pi\), by the Fourier series of the absolute sine and the Riemann–Lebesgue lemma. The phase replacement again costs a vanishing total variation error.

The scalar lower bound can be strengthened with a finite train of high-charge packets. Keep the first packet, centered at \(J_1\), and replace the second by packets centered at \(J_1+nK\) for positive odd \(n\le N\), with fixed relative coefficients and \(K>0\). In position space the high-charge component has the common envelope times an analytic trigonometric polynomial \(P_N(Kx/\hbar)\), relative to the low-charge carrier. Normalize its coefficients so that the mean of \(|P_N|^2\) on the circle is one. Take \(K\) large with \(N\) fixed. All high-charge phases then approach zero, uniformly over the finitely many centers. After freezing the phases and using the same periodic averaging, the distance tends to \(\sin(\Delta_\theta(E_1)/2)\) times the circle mean of the absolute value of a fixed real projection of \(P_N\). The common coefficient phase can be chosen to make this projection \(\operatorname{Re}P_N\).

For a specific choice, let \(s_N\) be the Fourier truncation of the real square wave \(\operatorname{sgn}(\sin x)\) to frequencies \(|n|\le N\), with circle probability measure. Its mean is zero. Twice its positive-frequency part is an analytic trigonometric polynomial with real part \(s_N\) and norm \(\sqrt2\|s_N\|_2\). Normalize by this norm. Since \(s_N\) converges to the square wave in \(L^2\), the circle mean of \(|\operatorname{Re}P_N|\) tends to \(1/\sqrt2\). The packet limits can be taken at each fixed \(N\) first and the high-charge phases then made arbitrarily small. Thus the scalar-only supremum obeys
\[
       \frac{1}{\sqrt2}\sin(\omega/2)
              \le d_{\mathrm{scalar}}(E_0,\theta)
              \le \sin(\omega/2).
\]

Both bounds are uniform in \(\theta\) at high energy. In particular the order \(O(\hbar/E_0)\) is sharp even for unassisted scalar laws. The optimal unassisted coefficient remains open.

The comparison uses the same fixed-shear positive-charge sector for both endpoint prescriptions.

## Replay

The standard-library companion verifies the pinned endpoint comparison, computes the overlap and qubit trace distance for finite phase pairs, and checks scalar fringe averaging and the normalized square-wave construction.

~~~sh
python3 -B ch39-radiation-clock-endpoint-discrimination.py
~~~
