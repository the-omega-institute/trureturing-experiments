# Sharp positive cyclic bound at rank three

On Frobenius-unit complex tests of rank at most three, the exact minimum of the
normalized Choi pairing of the positive cyclic ray is
\[
\frac{1-4t x_3}{16},\qquad x_3=\frac{7+\sqrt{33}}8,\qquad t\ge0.
\]
The qutrit-amplified map is positive exactly for \(0\le t\le t_3\) on this ray,
where \(t_3=1/(4x_3)=(7-\sqrt{33})/8\). In particular \(t=1/6\) lies above the
qutrit cutoff and below the qubit cutoff.

## Source and normalization

The landed #43902 commit is 81bb20ab84c94d8e65c469f0ed50b587105288c8. Its
public qubit result is \((5-\sqrt{17})/4\) and covers rank at most two.
The proof here uses the same weighted Cauchy estimate with rank three and
constructs a rank-three attainer.
[PR #43902](https://github.com/the-omega-institute/trureturing/pull/43902)
[Qubit theorem](https://github.com/the-omega-institute/trureturing/blob/81bb20ab84c94d8e65c469f0ed50b587105288c8/D5/S3/Quantum/QuantumChannels/CyclicPauli/CyclicQubitPositivity.lean#L719)

Set \(U=\mathrm{unitFrame}(\mathrm{true})\), \(A=U^*XU\) for a physical test
\(X\), \(N(A)=\|A\|_F^2\), and \(S(A)=\operatorname{Re}\langle
\mathrm{vec}(A),\mathrm{sector2}\,\mathrm{vec}(A)\rangle/2\).
Unitary conjugation preserves rank and Frobenius norm. The physical pairing
is \(N(A)/16-tS(A)/4\). The sector square completion gives
\[
xN(A)-S(A)= W_x(A)-\tfrac12|\operatorname{tr}(RA)|^2
+\tfrac12\bigl(\mathrm{mixedSkewSq}(A)+\mathrm{tripletSkewSq}(A)\bigr),
\]
where \(R=\operatorname{diag}(-1,1,1,1)\) and \(W_x\) gives the \(00\),
mixed, and triplet entries weights \(x+2,x-1,x\).
[Normalized transport](https://github.com/the-omega-institute/trureturing/blob/81bb20ab84c94d8e65c469f0ed50b587105288c8/D5/S3/Quantum/QuantumChannels/CyclicPauli/CyclicChoiModel.lean#L820)
[Sector square completion](https://github.com/the-omega-institute/trureturing/blob/81bb20ab84c94d8e65c469f0ed50b587105288c8/D5/S3/Quantum/QuantumChannels/CyclicPauli/CyclicChoiModel.lean#L670)

## Weighted Cauchy estimate

Let \(P\) project orthogonally onto \((\ker A)^\perp\), set
\(r=\operatorname{rank}P\), \(u=P e_0\), and \(\tau=\|u\|^2=P_{00}\).
The row vectors, written as columns \(A^*e_i\), lie in \(\operatorname{ran}P\).
The row metrics of \(W_x\) on that subspace are
\((x-1)I+3uu^*\) on row zero and \(xI-uu^*\) on each triplet row.
For \(x>1\) they are positive definite because \(0\le\tau\le1\).

Apply Cauchy–Schwarz on the direct sum of the four row spaces, with the
inverse row metrics acting on \(R_{ii}Pe_i\). The resulting estimate is
\[
|\operatorname{tr}(RA)|^2\le D_r(x,\tau)W_x(A),
\quad
D_r(x,\tau)=\frac{\tau}{\alpha}
+\frac{r-\tau}{x}+\frac{\tau-\tau^2}{x\beta}
=\frac{r-1}{x}+\frac{\tau}{\alpha}+\frac{1-\tau}{\beta},
\]
where \(\alpha=x-1+3\tau\), \(\beta=x-\tau\). The row-zero term follows
from the eigenvalue \(\alpha\) along \(u\). For the triplet rows the
inverse is \(x^{-1}I+(x\beta)^{-1}uu^*\). Sum
\(\|Pe_i\|^2\) and \(|\langle Pe_i,u\rangle|^2\) over \(i=1,2,3\)
to obtain \(r-\tau\) and \(\tau-\tau^2\), respectively. These formulas also
apply when \(u=0\).

The scalar identity is
\[
\frac4{4x-1}-\frac{\tau}{\alpha}-\frac{1-\tau}{\beta}
=\frac{(x-1)(1-4\tau)^2}{(4x-1)\alpha\beta}.
\]
Thus \(D_r(x,\tau)\le 4/(4x-1)+(r-1)/x\).
At \(x=x_3>1\), \(4/(4x_3-1)+2/x_3=2\) since
\(8x_3^2-14x_3+2=0\). For \(r\le3\), the square completion yields
\(S(A)\le x_3N(A)\). More explicitly,
\[
x_3N(A)-S(A)\ge
\left(
\frac{3-r}{2x_3}+
\frac{(x_3-1)(1-4\tau)^2}{2(4x_3-1)\alpha\beta}
\right)W_{x_3}(A)
+\tfrac12\bigl(\mathrm{mixedSkewSq}(A)+\mathrm{tripletSkewSq}(A)\bigr).
\]
All quantities are evaluated on complex matrices. For any nonzero equality
case, the bound forces \(r=3\) and \(\tau=1/4\).

## Exact attainer

Let \(d=(1+\sqrt{33})/2\) and set
\[
A_*=
\begin{pmatrix}
-1&i\sqrt3&0&0\\
i\sqrt3&3&0&0\\
0&0&d&0\\
0&0&0&d
\end{pmatrix}.
\]
The leading block has rank one and the other two diagonal entries are
nonzero, giving rank three. The right support has \(P_{00}=1/4\),
as the adjoint of the first row spans the right support of that block
and has squared norm four. The skew terms vanish. Directly from the sector
outer products, \(N(A_*)=16+2d^2\) and
\(S(A_*)=((4+2d)^2+8)/2=12+8d+2d^2\). Since \(d^2=d+8\) and
\(x_3=(d+3)/4\), these give \(S(A_*)=x_3N(A_*)\).

Use the physical test \(UA_*U^*/\sqrt{16+2d^2}\). It attains the floor for
every \(t\ge0\), vanishes at \(t_3\), and has normalized Choi pairing
\((5-\sqrt{33})/192<0\) at \(t=1/6\). The equivalence with qutrit
amplification applies over the full PSD input cone.
[Amplification rank criterion](https://github.com/the-omega-institute/trureturing/blob/81bb20ab84c94d8e65c469f0ed50b587105288c8/D5/S3/Quantum/QuantumChannels/CyclicPauli/CyclicChoiModel.lean#L772)

The companion replay uses exact rational and Gaussian-integer arithmetic.
It checks the cleared scalar identities and independently constructs the
physical cyclic Choi slope from the Pauli double commutator, using a real
triplet rotation of the trial to make its entries Gaussian integers at
integer \(d\). The trial pairing is quadratic in \(d\), so three exact
evaluations determine it. This is a mathematical proof and an arithmetic
replay for the thinking stage.
