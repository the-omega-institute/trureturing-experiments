# Four probes certify the exact Pell marginals

For Book #8453, four fixed full-rank preparations on the normalized complex four-slot Pell code suffice to qualify the four sharp binary marginals. The 16 exact conditional plus probabilities force a constant success probability \(h>0\) and the ideal marginal effects on every code input. At least three probes are necessary. The four-probe design has sharp square-root stability under bounded conditional probability error.

## Code and preparations

Use left-then-right order \((A_Z,A_X,B_Z,B_X)\) from the landed #3756 experiment. In its product coordinates the axes \(S_1,\ldots,S_4\) are \((-Z\otimes I_2,\ X\otimes I_2,\ I_2\otimes Z,\ -I_2\otimes X)\), where \(Z=\operatorname{diag}(1,-1)\) and \(X\) exchanges the two basis vectors. The ideal plus effects are \(P_i=(I+S_i)/2\), with \(I=I_4\). Each same-wing pair anticommutes and opposite-wing axes commute. [Two-region compatibility experiment](ch39-pell-two-region-compatibility.md)

Set \(L=S_1+S_2\) and \(R=S_3+S_4\). Prepare
\[
64\rho_j=16I-4LR+4S_j-(L+R),\qquad j=1,2,3,4.
\]
Each numerator has trace 64, since the axes and the products of opposite-wing axes are traceless. The relations \(L^2=R^2=2I\) and \(LR=RL\) imply \(\|LR\|=2\). The two terms of \(4S_j-(L+R)\) on \(j\)'s wing have coefficients \(3,-1\) and anticommute, so their sum has norm \(\sqrt{10}\). The opposite-wing sum has norm \(\sqrt{2}\). Therefore \(64\rho_j\succeq(8-\sqrt{10}-\sqrt{2})I\succ 2I\). In particular all four preparations are positive definite.

In quaternion order \(1,i,j,k\), use
\[
(Q_1,Q_2,Q_3,Q_4)=(-\mathrm i L_k,\ \mathrm i L_j,\ -\mathrm i R_k,\ \mathrm i R_i),
\]
where \(L_r,R_r\) are quaternion left and right multiplication and \(\mathrm i\) is the complex scalar. The same preparation formula with \(Q_i\) in place of \(S_i\) gives Gaussian-rational matrices. The coordinate change from quaternion to product coordinates is
\[
U=\frac1{\sqrt2}\begin{pmatrix}
0&\mathrm i&1&0\\
1&0&0&-\mathrm i\\
\mathrm i&0&0&-1\\
0&-1&-\mathrm i&0
\end{pmatrix},
\qquad UQ_i=S_iU.
\]

Since \(\operatorname{tr}(S_iS_j)=4\delta_{ij}\) and \(\operatorname{tr}(S_iLR)=0\), the signed targets and conditional plus targets are
\[
m_{ij}=\operatorname{tr}(S_i\rho_j)=\frac{4\delta_{ij}-1}{16},
\qquad
\operatorname{tr}(P_i\rho_j)=
\begin{cases}
19/32 & i=j,\\
15/32 & i\ne j.
\end{cases}
\]
Rows are readouts and columns are preparations, both in the axis order above.

## Accepted branch and certificate

The test uses one accepted branch \(\mathcal E\), committed before the terminal setting, and a fixed terminal plus effect \(F_i\) for each signed axis. On the code let \(H=\mathcal E^*(I_{\mathrm{out}})\) and \(G_i=\mathcal E^*(F_i)\). The operator hypotheses used in the proof are \(0\ne H\le I\) and \(0\le G_i\le H\) for all \(i\). The full-rank preparations give \(p_j=\operatorname{tr}(H\rho_j)>0\). Exact agreement with the plus targets is equivalent to
\[
\operatorname{tr}(M_i\rho_j)=p_j m_{ij},\qquad M_i=2G_i-H.
\]

For each \(i\), write \(T_i\) for the sum of the two axes on the opposite wing and define
\[
D_i=S_i-\tfrac12 T_i,\qquad K_i=S_iD_i=I-\tfrac12S_iT_i.
\]
Then \(K_i\) commutes with \(S_i\) and satisfies \(K_i\succeq(1-\sqrt{2}/2)I\succ I/4\). Expanding the preparations gives
\[
D_i=\sum_j w_{ij}\rho_j,\qquad
w_{ij}=
\begin{cases}
16 & i=j,\\
0 & i\ne j\text{ on the same wing},\\
-8 & \text{opposite wings}.
\end{cases}
\]
Every column satisfies \(\sum_i w_{ij}m_{ij}=4\). Also
\[
\sum_i K_i=4I-LR=4\sum_j\rho_j.
\]
The four trace defects therefore sum to
\[
\sum_i\operatorname{tr}(HK_i-M_iD_i)
=4\sum_j p_j-\sum_j p_j\sum_i w_{ij}m_{ij}=0.
\]
Each defect is nonnegative because it equals
\[
\operatorname{tr}\bigl(G_i\,2(I-P_i)K_i\bigr)
+\operatorname{tr}\bigl((H-G_i)\,2P_iK_i\bigr).
\]
The two factors multiplying the positive pullbacks are positive and have kernels \(\operatorname{ran}P_i\) and \(\operatorname{ran}(I-P_i)\), respectively. For positive \(C,B\), \(\operatorname{tr}(CB)=\|B^{1/2}C^{1/2}\|_{\mathrm{HS}}^2\), so vanishing forces the range of \(C\) into the kernel of \(B\). Thus \(G_i\) is supported on \(P_i\) and \(H-G_i\) on \(I-P_i\). This gives \(G_i=HP_i\) and \([H,P_i]=0\).

The two signed axes on each wing and their ordered product, together with the identity, span \(M_2(\mathbb C)\) on that wing. The four axes consequently generate \(M_4(\mathbb C)\). An operator commuting with all of them is scalar, so
\[
H=hI,\qquad G_i=hP_i,\qquad 0<h\le 1 .
\]
Conversely, these pullbacks give the target probabilities. They are realized by \(\mathcal E(\rho)=h\rho\) with terminal effects \(P_i\).

## Relation to the parent in #3756

A parent for the exact same-wing marginals would have positive pulled-back sign effects summing to \(H\). Each such effect would be bounded by both signed marginal effects \(h(I+s_iS_i)/2\) on that wing. Its support would lie in the intersection of the two corresponding eigenspaces. Anticommutation forces this intersection to be zero for every pair of signs, contradicting \(H\ne0\). This also excludes a four-sign parent of actual joint laws with these marginals. The qualification is a test on exact marginal probabilities in the finite-dimensional model.

## Two probes cannot qualify the four marginals

Let \(W\) be the real span of at most two full-rank density matrices. With the identity accepted map, the success operator is \(I\). If the probes qualify all four marginals, then for each \(i\) the pairings of \(P_i\) with \(W\) must determine \(P_i\) among effects \(0\le A\le I\). A different effect with the same pairings can replace \(P_i\) alone.

The linear map from a Hermitian effect to its pairings with a basis of \(W\) maps \([0,I]\) onto a compact convex set with nonempty interior. If the image of \(P_i\) were interior, extend the segment from the image of \(I/2\) slightly past that target. Mixing a preimage of the extended point with \(I/2\) would realize the target with a strict effect. If the images coincide, \(I/2\) already realizes it. Thus a nonzero supporting form \(J_i\in W\) must be maximized at \(P_i\).

Diagonalizing \(J_i\) shows that its positive support lies in \(\operatorname{ran}P_i\) and its negative support in \(\operatorname{ran}(I-P_i)\). Each sign subspace must attain the corresponding endpoint of the effect interval, and positivity forces the off-diagonal entries incident to a zero diagonal to vanish. Therefore \(U_i=S_iJ_i=|J_i|\) is nonzero and positive, and commutes with \(S_i\).

The four-by-four matrix with entries \(\operatorname{tr}(J_iS_j)/\operatorname{tr}(U_i)\) has block form
\[
\begin{pmatrix}I_2&C\\D&I_2\end{pmatrix}.
\]
The same-wing off-diagonal entries vanish by anticommutation. Every row of \(C\) and \(D\) has Euclidean norm at most one. Indeed, the dot product with any unit vector in the opposite wing equals \(\operatorname{tr}(U_iS_iR)/\operatorname{tr}(U_i)\) for an opposite-wing Hermitian involution \(R\). The commuting product \(S_iR\) has norm one. The matrix has rank at most \(\dim W\le2\), so the identity diagonal blocks give rank two and \(DC=I_2\). Hadamard's determinant bound then forces every row of \(C\) and \(D\) to have norm one.

For any row \(i\), choose \(R\) from its unit row of opposite-wing coefficients. Equality in \(\operatorname{tr}(U_iS_iR)\le\operatorname{tr}(U_i)\) places the support of \(U_i\) in the \(+1\) eigenspace of \(S_iR\). Its kernel, also the kernel of \(J_i\), contains the \(-1\) eigenspace. That space contains unit \(u,v\) with \(S_i u=u\) and \(S_i v=-v\), since the two involutions act on different factors and each has both signs.

For an original full-rank probe \(\rho_0\), put \(q_u=\langle u,\rho_0u\rangle>0\) and \(q_v=\langle v,\rho_0v\rangle>0\). The nonzero direction
\[
D_*=-|u\rangle\langle u|/q_u+|v\rangle\langle v|/q_v
\]
pairs to zero with \(\rho_0\) and \(J_i\). These span \(W\), since \(\dim W=2\) and \(J_i\) has a nonzero kernel. For \(0<t<\min(q_u,q_v)\), the effect \(P_i+tD_*\) is feasible and matches every probe. This contradicts qualification. The minimum lies between three and four.

## Stability of the four-probe design

Write \(B_i=H-G_i\), \(Q_i=I-P_i\), and \(h=\operatorname{tr}(H)/4\). A conditional plus error bounded by \(\epsilon\) gives
\[
\operatorname{tr}(M_i\rho_j)=p_j(m_{ij}+\delta_{ij}),\qquad |\delta_{ij}|\le 2\epsilon .
\]
Each column of the witness weights has absolute sum \(32\). For \(\kappa=1-1/\sqrt 2\), the trace defects satisfy
\[
0\le\sum_i\operatorname{tr}(HK_i-M_iD_i)
=-\sum_{ij}w_{ij}p_j\delta_{ij}
\le64\epsilon\sum_j p_j .
\]
Each defect is at least \(2\kappa\ell_i\), where \(\ell_i=\operatorname{tr}(Q_iG_i)+\operatorname{tr}(P_iB_i)\) is the total weight in the two wrong blocks. Set \(\Lambda=32\epsilon\sum_j p_j/\kappa\). Then \(\sum_i\ell_i\le\Lambda\).

For \(0\le C\le H\), Cauchy–Schwarz applied to \(C^{1/2}\) yields \(\|P_i C Q_i\|\le\sqrt{\|H\|\operatorname{tr}(Q_i C)}\). Apply this to \(G_i\) and with the blocks interchanged to \(B_i\). Adding the two bounds gives \(\|P_i H Q_i\|\le\sqrt{2\|H\|\ell_i}\).

Define \(E_i(X)=(X+S_iXS_i)/2\). These are contractions in operator norm. Conjugations by the Pauli axes commute as maps and \(E_1E_2E_3E_4\) averages over the two-qubit Pauli conjugations. It maps \(H\) to \(hI\). Telescoping the four contractions gives
\[
\|H-hI\|
\le\sum_i\|H-E_i(H)\|
=\sum_i\|P_iHQ_i\|
\le\sqrt{8\|H\|\Lambda}.
\]
The diagonal part of \(G_i-P_iHP_i\) has norm at most \(\ell_i\). Its off-diagonal part has norm at most \(\sqrt{\|H\|\ell_i}\). Hence
\[
\|G_i-hP_i\|\le\sqrt{8\|H\|\Lambda}+\Lambda+\sqrt{\|H\|\Lambda}.
\]
The probes sum to \(I-LR/4\), whose eigenvalues are \(1/2\) and \(3/2\). It follows that \(\sum_j p_j\le6h\) and \(\|H\|\le4h\). Dividing by \(h\) gives relative bounds of order \(\sqrt{\epsilon}\) for small \(\epsilon\), uniformly over nonzero success yields.

### A rational filter attains the square-root order

Let \(T=Y\otimes Y\) in product coordinates, with \(Y=\begin{pmatrix}0&-\mathrm i\\\mathrm i&0\end{pmatrix}\). This real symmetric involution anticommutes with all four axes and is trace orthogonal to the probes. For rational \(0<t<1\) use the common positive contraction \(V=(I+tT)/2\) and terminal plus effects \(P_i\). The success operator is \(H=V^2\) and \(p_j=(1+t^2)/4\) for every probe. The conditional signed marginal is
\[
\frac{\operatorname{tr}(VS_iV\rho_j)}{p_j}
=\frac{1-t^2}{1+t^2}\,m_{ij}.
\]
The worst conditional plus error is \(\epsilon_t=3t^2/[16(1+t^2)]\). The eigenvalues of \(H\) are \((1\pm t)^2/4\), so its distance from the scalar operators is \(t/2\). The ratio of that distance to \(\sqrt{\epsilon_t}\) tends to \(2/\sqrt3\). The filter uses one accepted map for every setting and has rational entries.

## Replay

From the experiment repository root, run the standalone standard-library replay with assertions enabled.

~~~sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-pell-four-probe-certificate.py
~~~

The replay checks the signed coordinate change, all 16 conditional targets, the trace identities for the certificate, and the 16-word trace Gram matrix for the scalar commutant. It emits the positive rational Schur pivots of \(64\rho_j-2I\) and \(K_i-I/4\), the yield coefficient for each column, and all four quaternion probe numerators as real and imaginary integer matrices over 64. It also checks yields, conditional errors and distances from scalar success for four rational instances of the common filter.
