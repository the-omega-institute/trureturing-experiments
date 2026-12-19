# Bell measurements on finite qubit windows

Measure the Bell projector on each pair of a window of \(L\) adjacent pairs, and declare Bell when every pair passes. The ideal infinite Bell preparation passes with probability \(1\). An arbitrary site product passes with probability at most \(2^{-L}\), with equality for the all-zero product. Moving the window past every fixed prefix gives strong limits \(I\) and \(0\) in the respective representations of one fixed qubit UHF algebra.

## Fixed algebra and readout

Fix the original labelled qubits \(0,1,\ldots\), the prefixes \(A_n=M_2(\mathbb C)^{\otimes n}\), and the inclusions \(a\mapsto a\otimes I\). Set \(A=\overline{\bigcup_n A_n}^{\|\cdot\|}=M_{2^\infty}\). Use the same site embeddings and bases for every preparation and effect. The Bell state \(\omega_{\mathrm B}\) is the unique extension of the compatible vector states on \(A_{2N}\) of \(\Phi^{\otimes N}\), where \(\Phi=(|00\rangle+|11\rangle)/\sqrt2\). The even prefixes are cofinal, and their pure restrictions force any convex decomposition of \(\omega_{\mathrm B}\) to agree on all of \(A\). A site product \(\rho\) is the extension of \(\bigotimes_{k<n}\sigma_k\) on every \(A_n\), with arbitrary density matrices \(\sigma_k\) that can vary with \(k\). No purity premise is needed for the one-site factors.

On the pair \((2j,2j+1)\), measure the two-outcome projection \(Q_j=|\Phi\rangle\langle\Phi|\) with the identity on other sites. In the marked basis its two-qubit matrix is
\[
Q=\tfrac12
\begin{pmatrix}
1&0&0&1\\
0&0&0&0\\
0&0&0&0\\
1&0&0&1
\end{pmatrix}
=\tfrac14(I\otimes I+X\otimes X-Y\otimes Y+Z\otimes Z).
\]
Prepare each Bell pair from \(00\) with Hadamard on the earlier site followed by CNOT with that site as control. For the readout, apply CNOT then Hadamard and measure both sites in the computational basis. Accept local outcome \(00\). For integers \(M\ge0\) and \(L\ge1\), perform this joint readout on pairs \(M,\dots,M+L-1\) within \(A_{2(M+L)}\). Accept when they all pass. The projection is \(S_{M,L}=\prod_{j=M}^{M+L-1}Q_j\), with identity on the first \(2M\) sites. The unshifted prefix test uses \(M=0\).

With \(\sigma=\sigma_{2j}\) and \(\tau=\sigma_{2j+1}\), the Born probability is
\[
p_j=\tfrac12\operatorname{Tr}(\sigma^{\mathsf T}\tau)
 =\tfrac14(1+r_xs_x-r_ys_y+r_zs_z),
\]
where \(r,s\) are the two Bloch vectors, and transpose is in the measured basis. The trace formula follows by expanding \(Q=\frac12\sum_{a,b=0}^1 E_{ab}\otimes E_{ab}\). Because \(0\le \sigma^{\mathsf T}\le I\) and \(\tau\) is positive of trace one, \(0\le p_j\le1/2\). This also follows from \(|u_0v_0+u_1v_1|^2/2\le1/2\) for unit product vectors and convexity. Pair factors are independent in every site product, so the joint probability and cap are
\[
\omega_{\mathrm B}(S_{M,L})=1,\qquad
\rho(S_{M,L})=\prod_{j=M}^{M+L-1}p_j\le 2^{-L}.
\]
The cap extends by linearity and continuity to states whose reduction on the entire measured window is fully separable across its individual qubits. Joint outcomes implement this all-pass probability directly.

## Exact predictions and finite discrimination

| Repeated pair preparation | One pair | \(L\) pairs |
| --- | ---: | ---: |
| Bell \(\Phi\) | \(1\) | \(1\) |
| Matched product \(00\) | \(1/2\) | \(2^{-L}\) |
| Opposite product \(01\) | \(0\) | \(0\) |
| Both one-site states maximally mixed | \(1/4\) | \(4^{-L}\) |
| Both Bloch vectors \((2/5,0,1/5)\) | \(3/10\) | \((3/10)^L\) |
| Opposite \(Y\) eigenstates \((|0\rangle\pm i|1\rangle)/\sqrt2\) | \(1/2\) | \(2^{-L}\) |
| Both positive \(Y\) eigenstates | \(0\) | \(0\) |

For a nonidentical site-product example, repeat the three pair types \(00\), the \((2/5,0,1/5)\) mixed pair, and the maximally mixed pair. The prefix probabilities at \(L=1,2,3,4\) are \(1/2,3/20,3/80,3/160\). Use those lengths with \(M=0\) for the initial controls, then use shifted windows beyond the last pair touched by any local filter or finite defect. Record the window, preparation, pair pass bits, and all-pass bit in each replicate. In the ideal model \(L=20\) uses 40 measured qubits and caps false Bell acceptance at \(1/1{,}048{,}576\) per replicate, with zero Bell rejection. The integer \(20\) is an illustrative choice of window length.

On the measured window this rule also minimizes the worst-case equal-prior misclassification probability against an unknown site product, even among all binary effects on the window. Put \(d=2^L\) and let \(D\) be the \(d\)-dimensional span of the matched strings \(|x_0x_0,\ldots,x_{L-1}x_{L-1}\rangle\). The uniform mixture of these site-product densities is \(P_D/d\). Write \(S=|\Phi^{\otimes L}\rangle\langle\Phi^{\otimes L}|\) on the window. For every acceptance effect \(0\le E\le I\), its largest site-product acceptance is at least \(\operatorname{Tr}(EP_D/d)\), the mean over those strings. Since
\[
S-P_D/d=(1-1/d)S-(P_D-S)/d
\]
with orthogonal projection terms, \(\operatorname{Tr}(E(S-P_D/d))\le1-1/d\). The maximum error of \(E\), with prior \(1/2\) on each hypothesis, is therefore at least \(1/(2d)\). The all-pass effect achieves \(1/(2d)=2^{-(L+1)}\). This optimality concerns the uniform guarantee against the product class, on the measured qubits.

A finite-defect control is Bell on the first \(K\) pairs and \(00\) on all later pairs. It agrees with \(\omega_{\mathrm B}\) on \(A_{2K}\), and its unshifted pass probability is \(2^{-\max(0,L-K)}\). Its shifted probability for \(M\ge K\) is \(2^{-L}\). The control is obtained from the all-zero state by conjugation with a unitary in \(A_{2K}\), so its GNS representation is equivalent to the all-zero representation. Every finite prefix of the ideal Bell preparation can therefore be reproduced by a preparation from the all-zero sector.

## GNS disjointness and norm on the closure

For a local operator \(a\in A_{2K}\) and \(M\ge K\), the finite support cut gives
\[
\begin{aligned}
\|\pi_\rho(S_{M,L})\pi_\rho(a)\Omega_\rho\|^2
 &= \rho(a^*S_{M,L}a)
  = \rho(a^*a)\prod_{j=M}^{M+L-1}p_j\\
 &\le \|a\|^2\,2^{-L}.
\end{aligned}
\]
This holds for arbitrary local \(a\), including one that entangles qubits inside its support. For the experiment use a contraction \(a\) as the successful filter outcome. Dividing by its positive success probability \(\rho(a^*a)\) gives the same all-pass probability as the unfiltered window. For a state that satisfies the window cap, the unnormalized weight obeys the same bound. Commutation of \(a\) with \(S_{M,L}\) gives \(0\le a^*S_{M,L}a\le\|a\|^2 S_{M,L}\), which gives that bound without assuming independence of the prefix and window.

Take \(S_{m,m}\) for positive integers \(m\). In the Bell representation each such projection fixes \(\Omega_{\mathrm B}\) because its expectation is \(1\), and commutes with a fixed local \(a\) once \(m\ge K\). It therefore fixes \(\pi_{\mathrm B}(a)\Omega_{\mathrm B}\) for all such \(m\). In the product representation the squared-norm bound tends to zero. Local cyclic vectors are dense in each GNS space by the norm density of the prefixes, and these projections are contractions. Thus \(\pi_{\mathrm B}(S_{m,m})\to I\) and \(\pi_\rho(S_{m,m})\to0\) strongly. A bounded intertwiner \(T\) would satisfy \(T\pi_{\mathrm B}(S_{m,m})=\pi_\rho(S_{m,m})T\). Taking strong limits gives \(T=0\), exactly the disjointness criterion, also for mixed site products. [Existing definition of disjoint GNS representations](https://github.com/the-omega-institute/trureturing/blob/78e7aa03a4c5a8a24a24a6b8bd604b1851336731/D5/S3/Quantum/Analysis/NullConeGravity/PureGNSExtensionSectors.lean#L344)

The Bell state is pure. A site-product state with pure one-site densities is also pure by the same finite-prefix argument. In that case both GNS representations are irreducible. The disjointness argument also applies to mixed site products.

The observable \(2S_{0,L}-I\) has norm \(1\) and expectation gap at least \(2(1-2^{-L})\). Letting \(L\) grow gives \(\|\omega_{\mathrm B}-\rho\|_{A^*}=2\) using the bound of \(2\) for differences of states. The argument for disjointness uses the action on the dense local orbit and hence the strong limits. The projection sequences are genuinely finite effects on \(A\). In the prefix sequence, \(S_{0,L}-S_{0,L+1}\) is a nonzero projection of norm \(1\). In the moving sequence, \(S_{m,m}\) and \(S_{2m,2m}\) occupy disjoint windows and have norm distance \(1\), witnessed by a joint eigenvector passing only the first window. The strong limits refer to the specific GNS representations.

## Scope and reproduction

This is an exact finite-matrix experiment design and a mathematical closure argument for the marked qubit model. The physical interpretation requires compatible preparations and joint Bell readout on the same labelled finite observables across the prefixes. Applying it to the Chapter 39 spacelike or folded construction requires identifying those physical operations and the algebra they norm-generate. Site separability here uses individual original qubits. The Bell preparation is itself a product across the coarser two-qubit blocks. The finite results are ideal Born probabilities, and the infinite conclusion uses compatible preparations and readout at unbounded window sizes.

Run the standard-library checker from this directory with Python 3 and the command below. It uses exact rational arithmetic, with separate real and imaginary parts in the one-pair checks. Dense matrix checks cover windows through three pairs. The larger rows use the verified factorization formula. The proofs above establish the universal cap, minimax inequality and strong limits. [Exact checker](verify_bell_prefix.py) [Expected output](finite-results.json)

    python3 -B verify_bell_prefix.py

[Chapter 39 composition question](https://github.com/the-omega-institute/trureturing-books/issues/8449)

[Two Bell coverings of the same marked qubit register](two-matching-coverings.md)
