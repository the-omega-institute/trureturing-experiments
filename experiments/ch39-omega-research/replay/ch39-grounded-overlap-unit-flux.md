# The grounded arithmetic overlap in an imposed four-dimensional unit flux

On the periodic \(3^4\) lattice, the charge-one Wilson overlap with the mass \(M=2P-I\) of the grounded free construction has index \(n_+-n_-=-3\). Its full Hermitian Wilson kernel has inertia \((2919,2913,0)\) in positive, negative, zero order. The least absolute Wilson eigenvalue is strictly between \(0.3455097810\) and \(0.3455097812\) in lattice units. The overlap itself has exactly three negative-chirality zero modes. These statements use a finite matrix proof and interval-validated inertia. [Replay](ch39-grounded-overlap-unit-flux.py) · [Certificate](ch39-grounded-overlap-unit-flux.json)

## Fixed shell, Wilson mass and external links

Use the grounded 18-site subspace of the nineteen-point Behrend shell. The fixed earlier calculation retains the \(11/1,17/1,19/1\) windows in the corrected finite Riemann-zero readout. The \(C_3\)-fixed line in each retained band has an integer generator \(u_j\). In the pinned grounded site order these generators are mutually orthogonal and have squared norms \(6,6,90\). The replay reconstructs \(P=\sum_j u_j u_j^{\mathsf T}/\|u_j\|^2\) over the rationals and checks its symmetry, idempotence and rank. The Wilson parameter is \(r=1\), the lattice spacing is \(1\), and \(M=2P-I\) has eigenvalues \(+1\) and \(-1\) with multiplicities \(3\) and \(15\). [Fixed arithmetic construction](https://github.com/the-omega-institute/trureturing-experiments/blob/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.md)

Take \(\Lambda=(\mathbb Z/L)^4\) with periodic spinors, \(\zeta=e^{2\pi i/L^2}\) and forward translation \(T_\mu\psi(x)=U_\mu(x)\psi(x+\hat\mu)\). In each of the ordered planes \((a,b)=(1,2),(3,4)\), use
\[
 U_a(x)=\zeta^{-x_b},\qquad
 U_b(x)=
 \begin{cases}
 \zeta^{Lx_a}&x_b=L-1,\\
 1&x_b\ne L-1.
 \end{cases}
\]
The oriented plaquette \(U_a(x)U_b(x+\hat a)\overline{U_a(x+\hat b)U_b(x)}\) equals \(\zeta\), including at the corner by \(\zeta^{L^2}=1\). Every mixed-plane plaquette is \(1\). Thus the sum of the principal plaquette angles in each plane is \(2\pi\), and \(k_{12}=k_{34}=1\) for both \(L=3\) and \(L=2\). Equivalently the shifts within each plane obey \(T_aT_b=\zeta T_bT_a\), and the two plane algebras commute and act on the two separate \(L^2\)-dimensional coordinate factors. Every link acts on the shell as a scalar times its identity. A sitewise unitary \(U(1)\) change of gauge conjugates the kernel and overlap.

In the orientation \(1234\) the imposed line bundle has
\[
 Q_{\rm ext}=\tfrac12\langle c_1^2,[\mathbb T^4]\rangle
   =\frac1{8\pi^2}\int F\wedge F
   =k_{12}k_{34}=1.
\]
Here \(\int_{\mathbb T^2_{ab}}F=2\pi k_{ab}\), and the wedge square contains twice the product of the two plane terms. This fixes the normalization of the external charge and flux. The finite sign of the fermion index below uses \(\Gamma=\gamma_1\gamma_2\gamma_3\gamma_4\) and counts \(n_+-n_-\).

## Simultaneous factorization and signed trace

Use \(\gamma_j=\sigma_1\otimes\sigma_j\) for \(j=1,2,3\) and \(\gamma_4=\sigma_2\otimes I_2\), as in the fixed source. Write
\[
 K=\sum_\mu\gamma_\mu(T_\mu-T_\mu^*)/2,\qquad
 W=\sum_\mu \bigl(I-(T_\mu+T_\mu^*)/2\bigr),\qquad
 A_m=K+W-mI .
\]
Then \(K^*=-K\), \(W\succeq0\), and \(A_m^*=\Gamma A_m\Gamma\). Both magnetic plane actions and the spin operators commute with the shell projections. Thus \(A\), \(H=\Gamma A\), and their sign or polar constructions use the very same simultaneous reduction. In shell coordinates the full Hermitian kernel is
\[
 H=H_+\otimes P+H_-\otimes(I-P),\qquad H_m=\Gamma A_m .
\]
The two scalar-mass matrices each have complex dimension \(4L^4\). Each is a four-dimensional kernel coupling the two plane factors through the shared spin operator.

For invertible \(H\) the normalized overlap is \(D=I+\Gamma\operatorname{sgn}H=I+A(A^*A)^{-1/2}\). Put \(V=D-I\) and \(\widehat\Gamma=\Gamma(I-D)=-\operatorname{sgn}H\). The matrix \(V\) is unitary and \(\Gamma V\Gamma=V^*\). On eigenvalues of \(V\) other than \(\pm1\), \(\Gamma\) exchanges the orthogonal conjugate eigenspaces, which give zero trace in \(\Gamma(I-V)\). The \(+1\) eigenspace contributes zero and the \(-1\) eigenspace is exactly \(\ker D\), on which \(\Gamma(I-V)=2\Gamma\). Since \(\operatorname{Tr}\Gamma=0\),
\[
 n_+-n_-=\tfrac12\operatorname{Tr}(\Gamma+\widehat\Gamma)
        =-\tfrac12\operatorname{Tr}\operatorname{sgn}H .
\]
All traces and multiplicities use the complex Hilbert space.

For the negative-mass sector, \(A_-(t)=I+t(W+K)\) has Hermitian part at least \(I\) throughout \(0\le t\le1\). By Cauchy–Schwarz its smallest singular value is at least \(1\), so \(H_-(t)=\Gamma A_-(t)\) has constant inertia, equal to the balanced inertia of \(\Gamma\) at zero. There are no overlap zero modes in this sector. Indeed if \(Vx=e^{i\theta}x\) for its polar unitary \(V\), then \(\langle x,A_-x\rangle=e^{i\theta}\langle x,|A_-|x\rangle\) in the convention linear in the second slot. Its positive real part forces \(\cos\theta>0\); consequently each eigenvalue of \(I+V\) has modulus greater than \(\sqrt2\).

| \(L=3\), unit flux | Copies | Positive \(H\) | Negative \(H\) | \(\min|\lambda(H)|\) | Index per copy |
| --- | ---: | ---: | ---: | --- | ---: |
| \(m=+1\) | 3 | 163 | 161 | \((0.3455097810,\ 0.3455097812)\) | \(-1\) |
| \(m=-1\) | 15 | 162 | 162 | \((1.6428631757,\ 1.6428631760)\) | \(0\) |

The rank-weighted index is \(3(-1)+15(0)=-3\). On the full 5832-dimensional complex space, \(\operatorname{Tr}\widehat\Gamma=-6\), its normalized trace is \(-1/972\), and the index per complex dimension is \(-1/1944\). The index per site, averaging over the whole lattice, is \(-1/27\).

## Finite certificate

The replay builds interval matrices from the exact plaquette exponents, integer Pauli entries and Arb enclosures of the roots of unity. The eigensolver proposes a matrix of columns \(X\) and a real diagonal \(J\). Each stored binary floating-point component is taken as an exact dyadic in the verification. Complex interval matrix products certify strict row-sum bounds \(\epsilon=2^{-38}\) on
\[
 X^*X-I,\qquad X^*H_mX-J .
\]
The row bounds use \(|\Re z|+|\Im z|\) for each complex entry. Both defects are Hermitian, so their spectral norms obey the same bounds. The Gram bound implies \(X\) is invertible. At rational \(t\), the congruence \(X^*(H_m-tI)X\) differs from \(J-tI\) in norm by at most \((1+|t|)\epsilon\). When each \(|J_{ii}-t|\) exceeds this bound, eigenvalue perturbation and Sylvester's law give the exact inertia at \(t\). With tested thresholds \(t=0,\pm a,\pm b\), equal negative counts at \(-a,a\) and a strictly larger count at \(b\) than at \(-b\) certify \(a<\min|\lambda(H_m)|<b\).

A second congruence certifies the zero-mode multiplicity of the overlap on \(L=3\), \(m=+1\). Denote \(G=X^*X\), \(R=G^{-1/2}\), \(U=XR\) and \(E=X^*H_+X-J\). The Gram bound gives \(\|R-I\|\le2\epsilon\) and \(\|G^{1/2}-I\|\le\epsilon\). The replay checks \(\|J\|<10\) and both \(J\) and \(H_+\) have gaps above \(1/4\). It follows that
\[
 \|U^*H_+U-J\|\le \|R\|^2\epsilon+
          10\|R-I\|(\|R\|+1)<50\epsilon .
\]
For Hermitian matrices \(C_1,C_2\) with gaps at least \(h>0\), the integral formula
\[
 \operatorname{sgn}C=\frac1{\pi}\int_0^\infty
       [(C-isI)^{-1}+(C+isI)^{-1}]\,ds
\]
and the resolvent identity give \(\|\operatorname{sgn}C_1-\operatorname{sgn}C_2\|\le\|C_1-C_2\|/h\). Indeed the relevant integral is \(2\int_0^\infty ds/(h^2+s^2)=\pi/h\). With \(h=1/4\) and \(X=UG^{1/2}\), the sign differs from \(X\operatorname{sgn}(J)X^*\) by less than \(200\epsilon+(2+\epsilon)\epsilon<210\epsilon\). Use the congruence procedure on \(\Gamma+X\operatorname{sgn}(J)X^*\) at \(t=\pm1\), allowing the additional error \(210(1+\epsilon)\epsilon\) after congruence. The two verified negative counts for the true \(\Gamma D-tI\) differ by \(1\). Thus the already proved index \(-1\) accounts for the only overlap eigenmode in that interval for \(\Gamma D\). Since \(\Gamma D\) is Hermitian and \(\Gamma\) is unitary, its absolute eigenvalues are the singular values of \(D\). The full overlap has precisely three negative-chirality zero modes and all its nonzero singular values exceed \(1\).

## Neutral and coarser lattices

For unit links on \(L=3\), write \(x_\mu=1-\cos p_\mu\), \(W(p)=\sum_\mu x_\mu\). The exact Fourier identity is
\[
 H_m(p)^2=\left[1+2\sum_{\mu<\nu}x_\mu x_\nu
                    +\mathbf 1_{\{m=-1\}}\,4W(p)\right]I_4 .
\]
Every momentum block has trace zero and square strictly positive, so the neutral inertia is balanced. Its Wilson gap is exactly \(1\), attained at \(p=0\). At momentum \(p\), \(D_m\) has a zero precisely when all sine components vanish and \(W(p)<m\). The only such momentum on this lattice is the origin in the positive-mass sector. Its three Dirac spin spaces give six zero modes of each chirality and total index \(0\).

On \(2^4\) with the same mass and the same imposed flux integers, the plaquette angle is \(\pi/2\). The interval calculation gives balanced inertia \((32,32,0)\) in each mass block and full Wilson gap in \((0.1715728751,0.1715728754)\). The two discretizations share \(Q_{\rm ext}=1\) and an open Wilson gap, with indices \(0\) on \(2^4\) and \(-3\) on \(3^4\).

## Scope and replay

The two-plane unit flux and its charge-one representation are inputs, as are periodic four-dimensional geometry and the coupling of the shell projector to the Wilson mass. The result establishes the chiral kernel of one background-coupled bilinear in question 2. A physical Weyl theory needs a gauge-covariant choice of field space and measure across gauge backgrounds. A Standard Model derivation would also need the full gauge representation, all weight-by-weight chiral multiplicities, and anomaly cancellation with the same microscopic action. The three identical scalar-charge copies here arise from the imposed link action and the rank of \(P\). The separate magnetic-shell mass bounds concern threshold matching for bridge fields in specified representations. Gauge and Higgs matching, flavor and proton selection, and continuum gravity and vacuum normalization remain open under the common-action requirement. [Four questions](../README.md#统一问题研究图谱) · [Fixed magnetic-shell threshold study](https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-bridge-magnetic-mass.md)

Run with Python 3.12, NumPy and python-flint 0.9.0, with assertions enabled. The published certificate was replayed with NumPy 2.5.4. The script sets the numerical libraries to one thread and uses 96-bit Arb precision. Keep the three linked files in the same directory. The original arithmetic certificate is pinned by SHA-256 inside the script and its upstream replay is documented in the fixed construction. [Source](ch39-grounded-overlap-unit-flux.py) · [Expected output](ch39-grounded-overlap-unit-flux.json) · [Pinned input](https://github.com/the-omega-institute/trureturing-experiments/blob/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.json)

~~~sh
python3 -B ch39-grounded-overlap-unit-flux.py > replayed.json &&
diff -u ch39-grounded-overlap-unit-flux.json replayed.json
~~~
