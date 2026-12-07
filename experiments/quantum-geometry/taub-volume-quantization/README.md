# A volume-clock quantum code in the periodic Taub constraint

The quadratic translation constraints of the finite modified Einstein–æther mediator give a physical Hilbert space with a logarithmic volume clock on its expanding branch. The spatial constraints select zero total momentum. Two tensor-mode pairs furnish a logical two-qubit space in that sector. Evolution in volume time can entangle the two codes, with fidelity above \(63/64\) to a maximally entangled state for a class of normalizable shape packets. [Periodic Taub charges](https://github.com/the-omega-institute/trureturing-experiments/pull/1731) · [Earlier finite volume-clock calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/1481) · [Research issue #1741](https://github.com/the-omega-institute/trureturing-experiments/issues/1741)

## Canonical charges

Use the marked flat three-torus with reference volume \(V_0\), aligned æther, \(c_{13}=0\), and finite mediator parameters in the stable nonzero-mode regime. In the homogeneous metric sector put \(a=(\log(V/V_0))/3\) and \(g_{ij}=\delta_{ij}+2a\delta_{ij}+2\sum_{A=1}^5q_A T^A_{ij}\) at first order, with the \(T^A\) real orthonormal trace-free matrices. The quadratic model retains these six homogeneous canonical pairs and the nonzero radiative modes. Other homogeneous modes are set to zero in the classical quadratic truncation. The quadratic action at the flat background splits by momentum, and the volume and shape directions are invariant free sectors. Write \(\mathcal I=M_P^2V_0\). The trace velocity is \(3\dot a\), and the homogeneous quadratic kinetic Lagrangian is
\[
L_{\rm hom}=\frac{\mathcal I}{2}\left(\sum_A\dot q_A^2-9(2/3+c_2)\dot a^2\right).
\]
Its Hamiltonian is \(|p|^2/(2\mathcal I)-b p_a^2\), where \(p=(p_A)_{A=1}^5\) and \(b=[18\mathcal I(2/3+c_2)]^{-1}\). The homogeneous generators of spatial translations vanish. Translation invariance of the quadratic reduced action gives the canonical energy and total momentum of the nonzero modes as the other terms in the Taub charges. [Shape normalization](https://github.com/the-omega-institute/trureturing-experiments/pull/1728) · [Volume and translation charges](https://github.com/the-omega-institute/trureturing-experiments/pull/1731)

Use the regular quasifree ground representation on the nonzero modes, with nonnegative mode energies \(\omega_{k,j}\), and take the charges as normally ordered operators in this representation. This fixes the vacuum energy to zero and is a quantization choice. In the convention that a quantum in mode \(k\) contributes \(k\) to the momentum operator, the constraints on the homogeneous Schrödinger and nonzero Fock factors are
\[
C=-b p_a^2+E,\qquad E=|p|^2/(2\mathcal I)+d\Gamma(\omega),\qquad P=d\Gamma(k).
\]
A reversal of the spatial translation generator leaves the zero momentum condition unchanged. The four operators commute in the common spectral representation. [Nonzero-mode state](https://github.com/the-omega-institute/trureturing-experiments/pull/1740)

## Reduction on the expanding branch

Spatial Haar averaging projects exactly onto the Fock states with \(P=0\). In the joint occupation and shape-momentum representation, write \(\boldsymbol n\) for an allowed occupation vector and \(E(p,\boldsymbol n)\) for its total positive energy. For \(E>0\) the time-translation average with Haar measure \(dt/(2\pi)\) gives the distribution \(\delta(E-b p_a^2)\). The expanding branch has \(p_a<0\) since \(\dot a=-2b p_a\). Its root is \(p_a=-\sqrt{E/b}\), with weight \(w(E)=1/(2\sqrt{bE})\). For smooth seeds supported away from \(E=0\), the physical norm is the \(p,\boldsymbol n\) integral and sum of \(w(E)|\psi(-\sqrt{E/b},p,\boldsymbol n)|^2\) in the zero-momentum sector. Smooth compactly supported shell values away from \(E=0\) are realized by smooth seeds near the root. Multiplying the on-shell values by \(\sqrt{w(E)}\) gives a dense isometry into \(L^2(\mathbb R^5,dp)\otimes\mathcal F_{P=0}\), with that space as completion. [Marolf, single-constraint group averaging](https://arxiv.org/abs/gr-qc/9508015) · [Higuchi and Schmieding, torus translation averaging](https://arxiv.org/abs/1912.12246)

For the Fock vacuum \(E=|p|^2/(2\mathcal I)\), the radial shell weight near \(p=0\) scales as \(r^3dr\) after the five-dimensional measure is included. It is locally integrable and gives no point mass at \(E=0\). At that classical endpoint \(\dot a=0\), so this branch provides a volume-time evolution on the strictly positive-energy spectrum used in the construction. In normalized physical coordinates the unitary advancing the clock by \(s\) is
\[
U(s)=\exp(-is\sqrt{E/b}).
\]
For an observable on the zero-momentum data at a given clock reading, transport it by the above shell isometry and unitary. This implements the conditional readout on physical states. It also accounts for the energy dependence of the physical norm when a readout changes the occupation number.

## Two zero-momentum tensor codes

Take a cube of side \(4\pi\), in units \(\hbar=1\), so the least nonzero momentum magnitude is \(1/2\). Tensor frequency equals momentum magnitude. A fixed tensor pair at \(\pm\tfrac12 e_z\) contributes energy \(1\) and \(P=0\). For logical subsystems \(A\) and \(B\), use two orthogonal tensor polarizations at \(\pm12e_z\). Each pair factor has logical zero equal to its vacuum and logical one equal to one excitation at each opposing momentum. This gives gaps of \(24\) in both factors. All four logical states lie in the exact quadratic momentum kernel. Their matrix units extend to bounded operators acting within each zero-momentum pair sector. These are mode readouts in volume time.

At a fixed reading the physical two-code state is \(|+\rangle_A|+\rangle_B\), tensored with a normalized shape-momentum packet supported in \(e=|p|^2/(2\mathcal I)\le1/4\). For a fixed \(p\), the four energy levels are \(1+e,25+e,25+e,49+e\). Take \(s/\sqrt b=\pi/2\). At \(e=0\) the square roots are \(1,5,5,7\). Up to a common phase this gives amplitudes \((1,1,1,-1)/2\), a maximally entangled two-qubit state.

For \(e\in[0,1/4]\) the extra phase in each component has magnitude at most \((\pi/2)e/(2\sqrt{1})\le\pi/16\), with the same sign in all components. After centering this phase interval, the real part of the overlap with the ideal state is at least \(\cos(\pi/32)\). Tracing out shape gives the mixture weighted by the packet's momentum density. Its fidelity \(F\), defined as the expectation of the ideal rank-one projector, satisfies
\[
F\ge\cos^2(\pi/32)>63/64.
\]
In particular the logical partial-transpose negativity exceeds \(31/64\), since the partially transposed ideal projector has operator norm \(1/2\) and hence \(F\le\|\rho^{T_B}\|_1/2\). The volume clock entangles two mode factors that satisfy the spatial constraint individually. The construction is a quantization of the quadratic Taub model with a selected branch and vacuum-energy convention. Higher-order constraint dynamics and a spacetime-local interacting realization of these readouts remain open.

## Replay

The rational fixture checks the volume normalization, distinct nonzero momenta, the occupation energies and momentum constraints, the exact relative phase at the center of the shape packet, and the rational fidelity and negativity bounds. The physical norm and the packet-independent fidelity bound use the shell and overlap arguments above.

~~~text
python3 ch39-taub-volume-quantization.py
~~~
