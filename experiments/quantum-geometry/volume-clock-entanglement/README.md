# Two-mode entanglement in a reduced volume-clock constraint

In a reduced volume-clock model, two modes with an additive positive Hamiltonian can entangle at a fixed clock reading. The selected frequency generates evolution by the square root of the total energy. Joint energies \(1,25,25,49\) give an exact controlled-\(Z\) gate up to a global phase. [Research issue #1480](https://github.com/the-omega-institute/trureturing-experiments/issues/1480)

## Homogeneous trace and clock branch

Use units with \(\hbar=c=1\), a flat spatial torus with reference volume \(V\), a homogeneous lapse \(N>0\), and a spatial metric \(h_{ij}=e^{2\alpha}\bar h_{ij}\), where \(\bar h\) is a fixed flat metric. With vanishing shift in this reduction, \(K_{ij}=\dot\alpha h_{ij}/N\). The ADM kinetic combination is
\[
 K_{ij}K^{ij}-K^2=-6(\dot\alpha/N)^2.
\]
Freeze the volume coefficient at its reference value. The retained trace Lagrangian is \(L_{\alpha}=-B\dot\alpha^2/N\), with \(B=3V/(8\pi G)\). Hence \(p_\alpha=-2B\dot\alpha/N\), and its contribution to the lapse constraint is \(-p_\alpha^2/(4B)\). Including the supplied matter-plus-TT Hamiltonian \(H\) gives
\[
 -b p_\alpha^2+H=0,\qquad b=\frac1{4B}=\frac{2\pi G}{3V}.
\]
Assume the retained modes have vanishing total spatial translation charges. The reduced two-system factorization, the positive operator \(H\), and the readout of \(\alpha\) are supplied data. The ADM term fixes the sign and scale of this clock constraint within the reduction. [ADM action](https://arxiv.org/abs/gr-qc/0405109) · [Homogeneous lapse calculation #1478](https://github.com/the-omega-institute/trureturing-experiments/issues/1478)

Quantize \(p_\alpha=-i\partial_\alpha\) on a finite-dimensional system Hilbert space. The constraint equation is \((b\partial_\alpha^2+H)\psi=0\). On the positive spectral subspace let \(\omega=\sqrt{H/b}\) and take
\[
 \psi(\alpha)=e^{-i(\alpha-\alpha_0)\omega}\psi(\alpha_0).
\]
This positive-frequency convention has \(p_\alpha=-\omega<0\), which selects the expanding branch for positive lapse. The deparametrized physical inner product is \(\langle\psi_1(\alpha),\psi_2(\alpha)\rangle\) at any equal clock reading. The evolution preserves it. Equivalently, the current \(i(\langle\chi_1,\partial_\alpha\chi_2\rangle-\langle\partial_\alpha\chi_1,\chi_2\rangle)\) has this normalization for \(\chi=(2\omega)^{-1/2}\psi\). States and observables in that current representation are related to the deparametrized ones by the same isometry. At zero energy the classical constraint gives \(p_\alpha=0\), so \(\dot\alpha=0\). The constant solution obtained at the endpoint of the selected branch has zero current. The branch construction uses \(H>0\). [Positive-frequency Wheeler–DeWitt comparator](https://arxiv.org/abs/1006.3837)

## Mixed square-root phase

Take \(H=H_A\otimes I+I\otimes H_B\). Use two nondegenerate levels of each factor with gaps \(d_A,d_B>0\), and call the ground-pair energy \(E_0>0\). In the ordered energy basis \(00,01,10,11\), the four energies are \(E_0,E_0+d_B,E_0+d_A,E_0+d_A+d_B\). Let \(\tau_\alpha=(\alpha-\alpha_0)/\sqrt b\). The phase of the \(11\) diagonal entry relative to the product of local diagonal phases is \(-\tau_\alpha D\), with
\[
 D=\sqrt{E_0+d_A+d_B}-\sqrt{E_0+d_A}
     -\sqrt{E_0+d_B}+\sqrt{E_0}.
\]
After applying the diagonal gate to \(|+\rangle_A|+\rangle_B\), the pure-state concurrence is twice the modulus of the determinant of its \(2\times2\) amplitude matrix. This gives
\[
 C=\left|\sin\frac{\tau_\alpha D}{2}\right|.
\]
The mixed finite difference has the exact integral and bounds
\[
 D=-\frac14\int_0^{d_A}\int_0^{d_B}(E_0+x+y)^{-3/2}\,dy\,dx,\qquad
 \frac{d_A d_B}{4(E_0+d_A+d_B)^{3/2}}
 \le |D|\le \frac{d_A d_B}{4E_0^{3/2}}.
\]
Thus with fixed gaps and clock interval the concurrence is at most \(|\tau_\alpha|d_A d_B/(8E_0^{3/2})\). At large baseline the leading mixed phase is \(\tau_\alpha d_A d_B/(4E_0^{3/2})\). With \(E_0=10^4\), \(d_A=d_B=24\), and \(\tau_\alpha=\pi/2\), the concurrence bound is \(9\pi/250000\).

## Exact controlled-\(Z\) witness

Take \(H_A=H_B=\operatorname{diag}(1/2,49/2)\). The square roots of the four joint energies are \(1,5,5,7\), giving \(D=-2\). At \(\tau_\alpha=\pi/2\), the gate has diagonal \((-i,-i,-i,i)\). Up to a global phase, the state prepared from \(|++\rangle\) is
\[
 |\Phi\rangle=\frac{|00\rangle+|01\rangle+|10\rangle-|11\rangle}{2}
             =\frac{|0+\rangle+|1-\rangle}{\sqrt2}.
\]
Both reduced states are \(I_2/2\), so \(C=1\). The projector onto \(|\Phi\rangle\) has expectation one on this state and at most \(1/2\) on every product state, by its Schmidt coefficients. The bound extends to all separable mixtures. For each value of a shared classical time, local evolution of the product input produces a product output. Averaging over any classical distribution of those times obeys the same witness bound. The projector therefore gives a trace-distance lower bound of \(1/2\). The shared-time model attains this bound for the same input and gaps by assigning equal probability to times with local excitation phases \(+i\) and \(-i\). The corresponding product states are orthogonal and their span contains \(|\Phi\rangle\). Their equal mixture is half the identity on that span, giving trace distance exactly \(1/2\).

The factorization, initial product preparation, and entanglement readout all use the deparametrized equal-\(\alpha\) Hilbert space. The parameter \(\tau_\alpha\) is a rescaled volume-clock reading. A proper-time interpretation and a continuum Einstein evolution require additional dynamical and measurement inputs.

## Exact replay

The standard-library script checks the constraint and current normalization, the four phases using integer quarter turns, the reduced states, a rational partial-transpose witness, and the shared-time mixture that attains the trace-distance bound. It also checks the mixed-difference bounds at high baseline using exact rational square-root brackets.

~~~sh
python3 ch39-volume-clock-entanglement.py
~~~
