# Sharp three-positivity for negative-determinant isotropic coefficients

Let \(M\in M_4(\mathbb C)\), let \((X,Y,Z)=(j,k,i)\) be the calibrated Pauli axes, and put
\[
T_a(H)=[\sigma_a,H]/(2\mathrm i),\qquad
\Lambda_K(M)=\operatorname{tr}(M)I_4/4+\sum_{a,b}K_{ab}(T_a\otimes T_b)(M).
\]
Take \(K=-tO\) with \(O\in SO(3)\) and \(t\ge0\). For \(t>0\) these are precisely the real \(3\times3\) matrices with three equal singular values and negative determinant. Three-positivity means positivity of \(\mathrm{id}_3\otimes\Lambda_K\) on all positive matrices over the reference and both physical sites. The threshold and the sharp unit Schmidt-rank-at-most-three Choi floor are
\[
 t_3=\frac{2-\sqrt2}{4},\qquad
 \min_{\operatorname{rank}(A)\le3,\;\|A\|_F=1}
 \langle\operatorname{vec}(A),J_K\operatorname{vec}(A)\rangle
 =\frac{1-4t(1+1/\sqrt2)}{16}.
\]
In particular \(\Lambda_K\) is three-positive exactly for \(t\le t_3\), and completely positive exactly for \(t\le1/(4\sqrt3)\). The cut places the entire reference on one side and both physical sites on the other. The two hypotheses on the coefficient are essential to the scope of this calculation.

## Choi normalization and proper rotations

Use \(\Omega_4=\sum_{r=0}^3 |r,r\rangle/2\), \(J_K=(\mathrm{id}_4\otimes\Lambda_K)(|\Omega_4\rangle\langle\Omega_4|)\) and \(\operatorname{vec}(A)=\sum_{r,o} A_{or}|r,o\rangle\). The physical test on input \(\sum_j|j\rangle x_j\) and test vector \(\sum_j|j\rangle y_j\) has expectation \(4\langle\operatorname{vec}(A),J_K\operatorname{vec}(A)\rangle\) for \(A=\sum_j y_jx_j^\dagger\), by expansion in matrix units. The rank of \(A\) is at most the reference dimension, and every matrix of that rank has such a factorization. Normalizing both physical vectors rescales the expectation by a positive number. The spectral decomposition extends the pure-input test to all positive inputs. Dimension four then tests every matrix \(A\) and hence complete positivity.

For any \(O\in SO(3)\) choose a qubit unitary \(U\) with \(U\sigma_bU^\dagger=\sum_a O_{ab}\sigma_a\). With \(G=U\otimes I_2\), conjugating \(\Lambda_{-tI_3}\) on input and output by the respective inverse and forward conjugations of \(G\) gives \(\Lambda_{-tO}\). The Choi rank-constrained tests are carried by \(A\mapsto GAG^\dagger\). Physical witness columns transform by \(x_j\mapsto Gx_j\), \(y_j\mapsto Gy_j\). The fixtures below take \(O=I_3\) so all physical vectors can be chosen rational in the fixed calibrated frame.

## Signed resolvent compression

Set \(W=-4(J_{-I_3}-I_{16}/16)\) acting on the Hilbert–Schmidt space \(M_4(\mathbb C)\) by vectorization. In the Pauli product basis the trace-to-double-Pauli block couples \(I_4/2\) to \(-\sum_i\sigma_i\otimes\sigma_i/2\), and the two single-Pauli sectors couple by \(+I_3\). Indeed the normalized local Choi matrix for \(T_i\) is \((|i\rangle\langle0|-|0\rangle\langle i|)/(2\mathrm i)\) where \(|i\rangle=\operatorname{vec}(\sigma_i)/\sqrt2\) and \(\sigma_0=I_2\). Thus \(W\) has eigenvalues \(\pm\sqrt3\) once each, \(\pm1\) three times each and \(0\) eight times. This gives the asserted complete-positivity threshold.

Write \(s=(|01\rangle-|10\rangle)/\sqrt2\) and \(t_i=(\sigma_i\otimes I_2)s\). In the orthonormal basis \((s,t_x,t_y,t_z)\) write \(A=\begin{pmatrix}a&b\\c&D\end{pmatrix}\). Since \(-\sum_i\sigma_i\otimes\sigma_i=4ss^\dagger-I_4\), the normalized trace-sector coordinates \((a,\operatorname{tr}D/\sqrt3)\) have block \(\begin{pmatrix}3/2&\sqrt3/2\\\sqrt3/2&-3/2\end{pmatrix}\). The symmetric mixed singlet–triplet entries have eigenvalue \(-1\), and transpose-skew triplet entries have eigenvalue \(+1\). To see the signs, the single-Pauli block contributes \((|L_i+R_i\rangle\langle L_i+R_i|-|L_i-R_i\rangle\langle L_i-R_i|)/8\) in unnormalized vectorization, for \(L_i=\sigma_i\otimes I_2\) and \(R_i=I_2\otimes\sigma_i\). The difference exchanges \(s,t_i\) with coefficient 2. The sum has entries \(2\mathrm i\epsilon_{ikl}\) taking \(t_k\) to \(t_l\). Both have squared Hilbert–Schmidt norm eight. The orthogonal complement of those sectors has eigenvalue zero. [Frozen double-cross Choi convention](https://github.com/the-omega-institute/trureturing-experiments/blob/00fbdd6140981b72671027135c373e2258ce96f6/experiments/ch39-omega-research/replay/ch39-native-double-cross.md#L70)

The determinant method for the positive isotropic ray applies to \(M_x=xI_{16}-W\), which is invertible with one negative direction for \(1<x<\sqrt3\). Fix any unit right-kernel vector \(v=(u,w)\in\mathbb C\oplus\mathbb C^3\), taking \(u\) real by a common phase. Let \(R_v(A)=Av\), \(R_v^\dagger z=zv^\dagger\), and \(B_v=R_v M_x^{-1}R_v^\dagger\). If \(z^\dagger B_vz\le0\) for some \(z\ne0\), the nonzero vector \(M_x^{-1}R_v^\dagger z\) has nonpositive \(M_x\)-norm squared and is \(M_x\)-orthogonal to \(\ker R_v\). Put the form into coordinates \(\operatorname{diag}(I_{15},-1)\). A nonzero nonpositive vector \((p_0,q_0)\) has \(q_0\ne0\) and \(\|p_0\|\le|q_0|\). Every orthogonal vector \((d,e)\) satisfies \(|e|=|p_0^\dagger d|/|q_0|\le\|d\|\). Consequently the restriction to \(\ker R_v\) is nonnegative. [Qutrit-reference comparison](ch39-native-reference-qutrit.md)

Let \(\ell=w^\dagger w\), so \(u^2=1-\ell\). Invert the trace block and the mixed and skew sectors just computed. With \(\delta=x^2-3\), the coefficients are
\[
\begin{gathered}
 a_0=(x+3/2)/\delta,\quad h=1/(2\delta),\\
 p=((x+1)^{-1}+x^{-1})/2,\quad q=((x+1)^{-1}-x^{-1})/2,\\
 r=(x^{-1}+(x-1)^{-1})/2,\quad s_0=(x^{-1}-(x-1)^{-1})/2,\quad
 j_0=(x-3/2)/(3\delta)-1/(3x).
\end{gathered}
\]
On \(A\), the inverse has entries \(a_0 a+h\operatorname{tr}D\), \(pb+qc^{\mathsf T}\), \(pc+qb^{\mathsf T}\), and \(rD+s_0D^{\mathsf T}+(ha+j_0\operatorname{tr}D)I_3\). Apply this to \(zv^\dagger\) and multiply by \(v\). This gives
\[
 B_v=
 \begin{pmatrix}
  a_0(1-\ell)+p\ell&u(hw^\dagger+qw^{\mathsf T})\\
  u(hw+q\bar w)&(p(1-\ell)+r\ell)I_3+s_0\bar w w^{\mathsf T}+j_0ww^\dagger
 \end{pmatrix}.
\]
For \(\ell=0\), its singlet entry \(a_0\) is negative. For \(\ell>0\), compress to the singlet and the unit triplet vector \(w/\sqrt{\ell}\). With \(\zeta=w^{\mathsf T}w/\ell\), its two diagonals and the modulus squared of its off-diagonal are
\[
 a'=a_0(1-\ell)+p\ell,\qquad
 b'=p(1-\ell)+(r+j_0)\ell+s_0\ell|\zeta|^2,\qquad
 c'=\ell(1-\ell)|h+q\zeta|^2,\qquad |\zeta|\le1.
\]
In the signed case the second diagonal is maximized at the complex-isotropic value \(\zeta=0\) when \(\ell=1\). Choose \(x_*=1+1/\sqrt2\), the larger root of \(2x^2-4x+1=0\). Direct substitution gives
\[
 r+j_0=\frac{(x+1)(2x^2-4x+1)}{2x(x-1)(x^2-3)}=0
 \quad\text{at } x_*.
\]
Here \(a_0<0\), \(s_0<0\), and \(p>0\). The first diagonal is already a nonpositive test if \(a'\le0\). Otherwise \(a'b'\le p^2\ell(1-\ell)\), using \(a'\le p\ell\) and \(b'\le p(1-\ell)\). Also
\[
 |h+q\zeta|\ge |h|-|q|>p .
\]
The strict inequality follows from \(p+|q|=1/x\) and \(|h|=1/[2(3-x^2)]>1/x\) for \(3/2<x<\sqrt3\). Hence the determinant \(a'b'-c'\) is negative for \(0<\ell<1\) in the case \(a'>0\). At \(\ell=1\), \(b'=s_0|\zeta|^2\le0\). These cases produce a nonpositive direction for every \(B_v\). Inertia on \(\ker R_v\) gives \(\langle A,WA\rangle\le x_*\|A\|_F^2\) for every singular complex \(A\).

## Attainment and exact physical witnesses

Write \(P_f=ff^\dagger\) for a unit column \(f\) and \(e_j=|j\rangle\) in computational order \(00,01,10,11\). The triplet-coordinate vector \(w=(1,\mathrm i,0)/\sqrt2\) represents \(-e_0\), and \(\bar w\) represents \(e_3\). At \(u=0\) it has \(\zeta=0\), and \(B_vv=0\) for \(v=(0,w)\). The inverse applied to \(vv^\dagger\) gives coefficients \(h,r+j_0,s_0+j_0,j_0\) on \(P_s,P_{e_0},P_{e_3},P_{t_z}\) respectively. At \(x_*\) their negatives are \(3+2\sqrt2,0,\sqrt2,1\). Thus
\[
 A_*=(3+2\sqrt2)P_s+\sqrt2 P_{e_3}+P_{t_z}
\]
has rank exactly three, right kernel \(e_0\), and \(\langle A_*,(x_*I-W)A_*\rangle=0\). Rescaling to unit Frobenius norm attains the claimed Choi floor for every \(t\ge0\). Physical equality at the boundary uses the three input and test columns \(\sqrt{a}s,\sqrt{b}e_3,t_z\), all divided by \(\sqrt{a+b+1}\), for \(a=3+2\sqrt2\), \(b=\sqrt2\).

At \(t=7/48\) the sharp three-positive floor is \((10-7\sqrt2)/384>0\). A four-dimensional reference detects failure of complete positivity. Use \(\Omega_4\) as input and \(\operatorname{vec}((37P_s+5(I_4-P_s))/38)\) as test. Both are unit rational vectors of Schmidt rank four. The physical expectation and the unit Choi expectation are both \(-3/5776\).

At \(t=47/320\) use the same qutrit input and test with ordered columns
\[
 (28(e_1-e_2),\,21e_3,\,10(e_1+e_2))/47 .
\]
Both are unit rational vectors of Schmidt rank three. The physical expectation is \(-4791/195187240\). The unit Choi expectation is \(-4791/430896800\) and the slope is \(4584824/2693105\). This point remains strictly two-positive. In the two-positivity bound \(1+(\sqrt3-1)p_2\) for the slope, \(p_2=2/3+\sqrt3/6\) is the sum of the two largest squared Schmidt coefficients of the top eigenvector, proportional to \(\operatorname{vec}(I_4+(4P_s-I_4)/\sqrt3)\). The bound follows by projecting onto the two-dimensional Schmidt support and using the spectral ceiling \(1\) on the orthogonal complement of that top eigenvector. It simplifies to \(5/6+\sqrt3/2<80/47=1/(4t)\). Thus the two rational fixtures separate successive levels of the positivity hierarchy. Their unassisted floors by formula (4) are \(1/32\) and \(19/640\) respectively, both attained at the singlet input and test. [Qubit-reference comparison](ch39-native-reference-qubit.md)

## Native realization and book scope

Use both calibrated labeled cells and their inherited reverses, all independent right Hopf representatives, ordinary preparation affinity on product mixtures, both standalone reset calibrations and both matched one-body resets, and pointwise cancellation of the axial pair and both mixed axial–tangent moments. In the attaining law the block pair may depend jointly on both lifts, first signs are uniform given the block pair, the unconditional second signs are jointly uniform, each second single sign is fair given both full first histories, and zero masses are allowed. The native criterion is \(t\le\rho^2\) and \(2g t\le d^4\) with \(c=7/25\), \(d=24/25\), \(\rho=72/125\), \(g=\sqrt{2-c^2}\). The thresholds and rational controls here lie strictly within the stronger fibre-constant full joint-table bound \(t\le d^4/4\). The all-state floor in formula (4) has domain the physical \(M_4\) alone. At \(t=47/320\) its positive value \(19/640\) coexists with the negative qutrit test above. [Frozen double-cross hypotheses and feasibility](https://github.com/the-omega-institute/trureturing-experiments/blob/00fbdd6140981b72671027135c373e2258ce96f6/experiments/ch39-omega-research/replay/ch39-native-double-cross.md#L15)

The pinned bilingual hosted book merge describes the single-cell reset and the product-lift model with one uniform parity mask. The hypotheses for the present general transverse tensor come from the double-cross experiment. The signed cutoff is a result for the complex-linear extension with an entangled reference. [English hosted book](https://github.com/the-omega-institute/trureturing-books/blob/f9e5c9abe1936cff78e1661959ebf34aa7cf9cae/books/quantum-geometry/en/ch39-s43-world-operator-complementarity-and-quantum-gravity-closure.md#L644) · [Chinese hosted book](https://github.com/the-omega-institute/trureturing-books/blob/f9e5c9abe1936cff78e1661959ebf34aa7cf9cae/books/quantum-geometry/zh/ch39-s43-world-operator-complementarity-and-quantum-gravity-closure.md#L645)

## Exact replay

Run from the experiment repository with Python 3 and SymPy 1.14.0.

    python3 -BS experiments/ch39-omega-research/replay/ch39-native-negative-three-positive.py

The replay evaluates the inverse and compression symbolically and checks the rank-three equality fixture and both physical expectations by direct application and Choi pairing. [Replay source](ch39-native-negative-three-positive.py)
