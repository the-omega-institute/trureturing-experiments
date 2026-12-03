# Recovery of the Wilson overlap index at fixed triple flux

For periodic spinors with \(k_{12}=k_{34}=3\), Wilson parameter \(r=1\) and light Wilson mass \(m=1\), the charge-one overlap index is \(0\) on \(3^4\) and \(-9\) on \(6^4\). On the prescribed \(6^4\) refinement the index and chirality agree with the smooth charge-one Dirac operator in the same flux. The grounded nineteen-point Behrend shell mass gives three light copies and fifteen heavy copies. Its total index is \(0\) on \(3^4\) and \(-27\) on \(6^4\). The evidence consists of an exact Weyl reduction, a written proof and interval-verified inertia (CERT). [Replay](replay.py) · [Certificate](certificate.json)

| Periodic lattice | Plaquette angle in planes 12 and 34 | Block dimension and copies per mass | Light inertia per block | Heavy inertia per block | Total shell inertia | Shell Wilson gap in lattice units |
| --- | --- | --- | --- | --- | --- | --- |
| \(3^4\) | \(2\pi/3\) | \(36\), nine copies | \((18,18,0)\) | \((18,18,0)\) | \((2916,2916,0)\) | \((0.2679491923,0.2679491926)\) |
| \(6^4\) | \(\pi/6\) | \(576\), nine copies | \((289,287,0)\) | \((288,288,0)\) | \((46683,46629,0)\) | \((0.4984965515,0.4984965519)\) |

Inertia lists positive, negative and zero eigenvalue counts. The overlap has an empty kernel on the coarse grid. On the fine grid it has exactly nine negative-chirality zero modes per \(m=1\) copy and 27 in the full shell.

## Fixed links and exact magnetic translation reduction

Take all four periods equal to \(L\), with periodic spinors in the lattice gauge below. In each ordered plane \((a,b)=(1,2),(3,4)\), use the charge-one forward shifts \((T_\mu f)(x)=U_\mu(x)f(x+\hat\mu)\) and
\[
 z=e^{2\pi i\,3/L^2},\qquad U_a(x)=z^{-x_b},\qquad
 U_b(x)=
 \begin{cases}
 z^{L x_a} & x_b=L-1,\\
 1 & x_b\ne L-1 .
 \end{cases}
\]
The oriented plaquette is \(z\) throughout each designated plane, and mixed-plane plaquettes are \(1\). The principal phase in each designated plane sums to \(2\pi\cdot 3\). These links are samples of the uniform connection and its transition function at fixed torus periods. Changing \(L\) changes the spacing and the plaquette angle while keeping the flux and dimensionless Wilson parameters fixed. The full line charge is \(Q_{\rm ext}=\frac12\langle c_1^2,[\mathbb T^4]\rangle=k_{12}k_{34}=9\) in orientation \(1234\). [Pinned link and spin conventions](https://github.com/the-omega-institute/trureturing-experiments/blob/62e30244895b3e3d5a04ec6eebbad3d065386436/experiments/ch39-omega-research/replay/ch39-grounded-overlap-unit-flux.md)

In either plane put \(A=T_a,\ B=T_b\) and let \(q=L^2/\gcd(3,L^2)\), the order of \(z\). The links give \(AB=zBA\). The action of \(A^L\) and \(B^L\) is multiplication by \(z^{-Lx_b}\) and \(z^{Lx_a}\), respectively. Since \(q=3\) for \(L=3\) and \(q=12\) for \(L=6\), \(L\) divides \(q\) in both cases and \(A^q=B^q=I\). The replay checks the relation and both powers over integer exponents for every site in one plane. The second plane uses the same construction on independent coordinates.

Choose an orthonormal basis of the \(1\)-eigenspace of \(A\). Each basis vector \(v\) gives an orbit \(e_j=B^{-j}v\) for \(0\le j<q\). The vectors have \(Ae_j=z^{-j}e_j\), and \(Be_j=e_{j-1\bmod q}\). The eigenvalues of \(A\) are \(q\)-th roots of unity, and \(B\) carries any one eigenspace unitarily to the next. Thus the orbit vectors over the chosen basis are an orthonormal basis of the plane Hilbert space. Each orbit carries the same pair, \(Zf(j)=z^{-j}f(j)\) and \(Sf(j)=f(j+1\bmod q)\). There are \(L^2/q=3\) copies per plane and \(9\) in their tensor product. Spin contributes a factor of four, so each Hermitian Wilson block has order \(4q^2\). [Earlier dimension argument for unit flux](https://github.com/the-omega-institute/trureturing-experiments/blob/c5fb1533735a99e6c6d852ad316b9996066c3cac/experiments/ch39-omega-research/replay/ch39-unit-flux-translation-rank.md)

## Wilson inertia and overlap nullity

Use \(\gamma_j=\sigma_1\otimes\sigma_j\) for \(j=1,2,3\), \(\gamma_4=\sigma_2\otimes I_2\), and \(\Gamma=\gamma_1\gamma_2\gamma_3\gamma_4\). The dimensionless kernel in a mass block is
\[
 W=\sum_\mu\bigl(I-(T_\mu+T_\mu^*)/2\bigr),\qquad
 K=\sum_\mu\gamma_\mu(T_\mu-T_\mu^*)/2,\qquad
 H_m=\Gamma(W+K-mI).
\]
The grounded shell projector \(P\) comes from the \(C_3\)-fixed lines in the \(11/1,17/1,19/1\) windows of the pinned finite Riemann-zero construction. The replay reconstructs \(P\) over the rationals and verifies the ranks of \(P\) and \(I-P\). The external links act as scalars on the shell, so the mass coupling \(M=2P-I\) gives \(m=1\) on \(P\) and \(m=-1\) on its complement. [Pinned arithmetic input and its construction](https://github.com/the-omega-institute/trureturing-experiments/blob/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.md)

For \(m=-1\), the Hermitian part of \(I+t(W+K)\) is at least \(I\) for \(0\le t\le1\), by \(W\succeq0\) and \(K^*=-K\). The least singular value is therefore at least 1. Multiplication by \(\Gamma\) preserves singular values, so the Hermitian homotopy to \(\Gamma\) proves the balanced heavy inertia and Wilson gap bound. On \(3^4\) the one-plane matrix \((Z+Z^*+S+S^*)/2\) is
\[
 \begin{pmatrix}1&1/2&1/2\\1/2&-1/2&1/2\\1/2&1/2&-1/2\end{pmatrix}
\]
with eigenvalues \(-1,(1\pm\sqrt3)/2\). The two-plane sum gives \(W\succeq(3-\sqrt3)I\). Thus the real part of \(W+K-I\) is positive on the coarse grid. In either mass sector with this positivity, the polar unitary of \(W+K-mI\) has no eigenvalue \(-1\). Such an eigenvector would give a negative expectation of \(W+K-mI\), since the positive polar factor is positive definite. Consequently the overlap \(D_m=I+\Gamma\operatorname{sgn}H_m\) has no zero modes in the heavy sectors or in the coarse light sector.

For each \(H_1\), the certificate builds the kernel using Arb enclosures of the roots of unity. A numerical diagonalization proposes columns \(X\) and real diagonal \(J\), whose binary entries are then treated as exact dyadics. Interval products certify that \(X^*X-I\) and \(X^*H_1X-J\) each have maximum row sum strictly below \(\epsilon=2^{-38}\). The defects are Hermitian, so the same bounds hold in operator norm. The Gram bound implies \(X\) is invertible. At each rational shift \(t\), if every \(|J_{ii}-t|\) exceeds \((1+|t|)\epsilon\), the exact inertia of \(H_1-tI\) is the inertia of \(J-tI\) by continuous perturbation and Sylvester's law of inertia. The certificate checks \(t=0\) and both signs of the gap endpoints. The gaps fall below 1, so they also give the full shell gaps.

On the fine grid the replay also applies the pinned bound \(\|\operatorname{sgn}H_1-X\operatorname{sgn}(J)X^*\|<210\epsilon\), which uses the verified gaps above \(1/4\) for \(H_1\) and \(J\) and \(\|J\|<10\). The bound follows from the polar orthonormalization of \(X\) and the sign function resolvent integral. Applying interval congruence at \(-1\) and \(1\) to \(\Gamma+X\operatorname{sgn}(J)X^*\), with this extra error, gives exactly one eigenvalue of \(\Gamma D_1\) in \((-1,1)\) per block. The index \(n_+-n_-=-\frac12\operatorname{Tr}\operatorname{sgn}H_1=(N_--N_+)/2=-1\) forces that eigenvalue to be a negative-chirality zero. The index formula follows by tracing \(\Gamma(I-V)\) for \(V=D_1-I\). Nonreal conjugate eigenspaces of \(V\) are exchanged by \(\Gamma\), the \(+1\) sector contributes zero, and the \(-1\) sector contributes \(2\Gamma\) on the overlap kernel. The certified block counts multiply by nine and then by the shell ranks. [Congruence and resolvent bounds](https://github.com/the-omega-institute/trureturing-experiments/blob/62e30244895b3e3d5a04ec6eebbad3d065386436/experiments/ch39-omega-research/replay/ch39-grounded-overlap-unit-flux.md#finite-certificate)

## Smooth index and the four questions

For the corresponding continuum connection write \([\nabla_a,\nabla_b]=iF_{ab}=iB_{ab}\) in the two positive-flux planes. With \(S_{ab}=i\gamma_a\gamma_b\), the product Dirac square satisfies
\[
 D_{\rm cont}^*D_{\rm cont}
 =\sum_{(a,b)}
 \left[(\nabla_a-i\nabla_b)^*(\nabla_a-i\nabla_b)+B_{ab}(I-S_{ab})\right].
\]
Both terms in each plane are positive semidefinite. Every zero mode therefore has \(S_{12}=S_{34}=1\) and \(\Gamma=-S_{12}S_{34}=-1\). The smooth Dirac index has magnitude \(\frac12\langle c_1^2,[\mathbb T^4]\rangle=9\) by the twisted Dirac index theorem on the flat spin torus. In the pinned chirality convention it equals \(-9\). This comparison establishes recovery at \(L=6\) among the two selected sizes. The experiment samples only \(L=3\) and \(L=6\).

1. Gauge-threshold closure and Higgs calibration require the lattice-to-continuum matching, higher-loop terms, gravitational operators, and Higgs coupling and scale from the same partition function.
2. The fixed refinement certifies a charge-one index and its zero-mode chirality in an imposed background. Deriving three physical families requires a microscopic selection of the gauge sector, the full chiral gauge representation and anomaly-free Weyl measure, and a mechanism that produces a unique family multiplicity. Here the periodic geometry, Cartan line, flux, and projector-to-Wilson-mass coupling are prescribed. The shell multiplier three is the input projection rank, whereas flux produces nine modes per light copy.
3. The Yukawa singular values and flavor mixing, neutrino operator, and the Planck-suppressed baryon-number selection rule require an interaction derivation from that same action.
4. Lorentzian helicity-\(\pm2\) propagation, \(G_N\) normalization, and the sign and scale of the cosmological constant without a prescribed horizon remain open. [Original four questions](https://github.com/the-omega-institute/trureturing-books/blob/c16b9d94416890713657d8affd0493334cf8f5fa/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## Replay

Use Python 3.12, NumPy 2.5.4 and python-flint 0.9.0. Save the replay and certificate with the two pinned inputs in one directory, using the original input filenames. The replay checks both input SHA-256 digests, sets the numerical libraries to one thread, and uses 96-bit Arb precision. Its largest dense matrices are \(576\times576\). [Replay](replay.py) · [Expected output](certificate.json) · [Pinned kernel source](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/62e30244895b3e3d5a04ec6eebbad3d065386436/experiments/ch39-omega-research/replay/ch39-grounded-overlap-unit-flux.py) · [Pinned shell input](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.json)

~~~sh
python3 -B replay.py > replayed.json &&
diff -u certificate.json replayed.json
~~~
