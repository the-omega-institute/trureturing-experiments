# The unrestricted rank-five complex readout near zero slack

Let \(q(\rho)\) be the maximum expectation of a Hermitian \(\rho\) on complex unit products in \(\mathbb C^5\otimes\mathbb C^5\). For \(\epsilon\ge 0\), set \(b=1/25+\epsilon\), and let \(F(\epsilon)\) maximize the sum of the five largest eigenvalues over \(\rho\succeq 0\) with \(\operatorname{Tr}\rho=1\) and \(q(\rho)\le b\). Then
\[
F(\epsilon)=\frac15+\kappa_5\epsilon\quad(0\le\epsilon\le 2/875),
\qquad
5+\frac{25(1+\sqrt{17})}{4}\le \kappa_5<\frac{7909}{200}=39.545.
\]
For every \(\epsilon>0\), \(F(\epsilon)<1/5+(7909/200)\epsilon\).

Haar compression variance sharpens the upper slope to \(\kappa_5<395279/10000=39.5279\). [Improved proof and exact replay](compression-variance.md)

## Block-positive formulation and the Haar identities

Write \(I=I_{25}\), and use the real Frobenius inner product \(\langle H,K\rangle=\operatorname{Tr}(HK)\) on Hermitians. Write \(H_A=\operatorname{Tr}_B H\) and \(H_B=\operatorname{Tr}_A H\). Define
\[
m_5=\max_{T,P}[-\operatorname{Tr}(PT)],
\]
where \(T\) is Hermitian, trace one and block positive on all complex products, and \(P\) is a rank-five orthoprojector.

For a Haar unit vector \(x\) on the first factor, write \(H_x=(\langle x|\otimes I_5)H(|x\rangle\otimes I_5)\). The second Haar moment \(\mathbb E[(|x\rangle\langle x|)^{\otimes 2}]=(I+\mathsf S)/30\), with \(\mathsf S\) the swap, follows from unitary invariance and normalization on the dimension-15 symmetric square. Its two contractions give
\[
\begin{aligned}
30\,\mathbb E\,\operatorname{Tr}(H_x K_x)
   &=\operatorname{Tr}(HK)+\operatorname{Tr}(H_B K_B),\\
30\,\mathbb E\,(\operatorname{Tr}H_x)^2
   &=(\operatorname{Tr}H)^2+\|H_A\|_F^2 .
\end{aligned}
\]
If \(H\) is block positive then \(H_x\succeq 0\), so \((\operatorname{Tr}H_x)^2-\operatorname{Tr}(H_x^2)\ge 0\). Thus
\[
0\le (\operatorname{Tr}H)^2-\|H\|_F^2+\|H_A\|_F^2-\|H_B\|_F^2 .
\]
Adding the inequality with the factors swapped gives \(\|H\|_F^2\le(\operatorname{Tr}H)^2\). The trace-one section is closed and bounded, so compact. The rank-five projector set is compact as well and \(m_5\) is attained. At zero slack, \(I/25-\rho\) is block positive with trace zero, so this norm inequality gives \(\rho=I/25\). [Frozen zero-slack theorem](https://github.com/the-omega-institute/trureturing/blob/5418493513a97139c139f7530365e7f72a0ec90d/Golden/Frozen/state/D5/S3/Quantum/Information/GramGeometry/ComplexProductCapEndpoint.lean.json)

For \(\epsilon>0\), set \(T=(bI-\rho)/(25\epsilon)\). The trace and cap conditions give exactly the trace-one and block-positivity conditions on \(T\), while \(\rho\succeq 0\) is equivalent to \(T\preceq bI/(25\epsilon)\). The Ky Fan variational principle and
\[
\operatorname{Tr}(P\rho)=\frac15+(5+25m)\epsilon,\qquad m=-\operatorname{Tr}(PT),
\]
give \(F(\epsilon)\le 1/5+(5+25m_5)\epsilon\) for every \(\epsilon>0\).

## Graph lower bound and the physical affine interval

Let \(G=\{12,13,14,23,24\}\) and \(P_*\) project onto the antisymmetric unit vectors \(f_{ij}=(|ij\rangle-|ji\rangle)/\sqrt 2\) for \(ij\in G\). Put \(r=(1+\sqrt{17})/2\), \(w=(r,r,2,2,0)\), \(D=2r^2+8\), and \(S_w|ij\rangle=w_iw_j|ji\rangle\). Then \(T_*=S_w/D\) is trace one and block positive, since the product expectation of \(S_w\) at \(x\otimes y\) is \(\left|\sum_i w_i\overline{x_i}y_i\right|^2\). Using \(r^2=r+4\) gives
\[
-\operatorname{Tr}(P_*T_*)=\frac{r^2+8r}{2r^2+8}=\frac r2>\frac{32}{25}.
\]

For a maximizing pair, take \(P\) on the five lowest eigenvalues of \(T\), choosing any five corresponding eigenvectors at a tie. With \(L=\lambda_{\max}(T)\le 1\), Cauchy–Schwarz on those five eigenvalues and on the nineteen after removing one largest eigenvalue gives
\[
1\ge \|T\|_F^2\ge \frac{m_5^2}{5}+L^2+\frac{(1+m_5-L)^2}{19}.
\]
For \(m_5\ge 32/25\) and \(L\le 1\) the right side increases with \(m_5\). At \(m_5=32/25\) it increases for \(L\ge 37/50\), and its value at \(L=37/50\) is \(59381/59375>1\). Hence \(L<37/50\). Since \(b/(25\epsilon)=1/25+1/(625\epsilon)\ge 37/50\) for \(0<\epsilon\le 2/875\), a maximizing \(T\) is physically feasible on that interval. This proves the stated affine equality with \(\kappa_5=5+25m_5\), including zero by the norm argument.

## Local reflection and filtering at a maximizer

Fix an unrestricted maximizing pair \((T,P)\) with \(m=m_5=-\operatorname{Tr}(PT)\) and \(P\) chosen as above, so \(TP=PT\). Set \(X=T-I/25\) and \(Y=P-I/5\). For a traceless Hermitian \(H\), define its orthogonal projection onto the traceless local subspace and the reflection across the orthogonal complement by
\[
H_{\mathrm{loc}}=\frac{H_A\otimes I_5+I_5\otimes H_B}{5},\qquad
H_\perp=H-H_{\mathrm{loc}},\qquad JH=H-2H_{\mathrm{loc}} .
\]
The two local summands are orthogonal because the marginals are traceless. The partial traces of \(H_{\mathrm{loc}}\) equal those of \(H\), so \(J\) preserves the Frobenius norm, \((JH)_i=-H_i\), and \(\|H_{\mathrm{loc}}\|_F^2=(\|H_A\|_F^2+\|H_B\|_F^2)/5\).

For \(i\in\{A,B\}\), set
\[
d_i=\langle X_i,Y_i\rangle-(m-1),\qquad d=d_A+d_B.
\]
For instance \(d_B=\operatorname{Tr}(T_B P_B)-m=30\,\mathbb E\,\operatorname{Tr}(T_xP_x)\ge 0\) by the Haar contraction, since both compressions are positive semidefinite. Swapping factors gives \(d_A\ge 0\). From \(\langle X,Y\rangle=-m-1/5\) and the local projection formula we get
\[
-\langle X,JY\rangle=\frac{9m-3+2d}{5}.
\]
Since \(\|X\|_F^2\le 24/25\) and \(\|Y\|_F^2=4\), Cauchy–Schwarz gives \(m\le (3+4\sqrt 6)/9<711/500\). The strict rational comparison follows from \((4899/2000)^2-6=201/4000000>0\).

For \(\gamma>0\), let \(R=X+\gamma JY\), \(Q_i=\gamma Y_i\) and let a bar denote the mean over \(i=A,B\). Then \(R_i=X_i-Q_i\) and
\[
\begin{aligned}
\|R\|_F^2
   &\le K(m)=\frac{24}{25}+4\gamma^2-\frac{2\gamma}{5}(9m-3),\\
v&=\overline{\langle X_i,Q_i\rangle}=\gamma(m-1+d/2),\\
e^2&=\overline{\|X_i-Q_i\|_F^2}=\frac52\|R_{\mathrm{loc}}\|_F^2
       \le \frac52\|R\|_F^2 .
\end{aligned}
\]

Let \(N=-TP\). For Hermitian \(H\) on the first factor set \(L_H=H\otimes I_5\). For small real \(t\) of either sign, filtering by \(I+tL_H\) on both sides of \(T\) preserves block positivity because it maps products to products. Its trace is positive near \(t=0\), so division by the trace yields a feasible trace-one curve. The derivative of the fixed-\(P\) objective vanishes at \(t=0\) by global maximality. Since \(\operatorname{Tr}T=1\) and \(TP=PT\), that derivative equals \(2\operatorname{Tr}[L_H(N-mT)]\). Testing every Hermitian \(H\) and then filtering the second factor gives \(N_i=mT_i\) for \(i=A,B\).

Consequently the traceless Hermitian \(U=N-(m/5)P\) satisfies \(UP=PU=U\) and
\[
U_i=m(X_i-\theta Q_i),\qquad \theta=\frac{1}{5\gamma}.
\]
Indeed \(X_i=T_i-I_5/5\) and \(Y_i=P_i-I_5\). Its support gives \(\langle U,Y\rangle=0\) and \(\langle U,X\rangle=\operatorname{Tr}(UT)=-\operatorname{Tr}(UN)=-\|U\|_F^2\). These identities hold also at a tie.

## Exact square identity from the rank-five support

The support identities and the definition of \(J\) give
\[
\langle U,R\rangle=-\|U\|_F^2-\frac25\sum_{i=A,B}\langle U_i,Q_i\rangle.
\]
It follows that \(\|R\|_F^2/4=\|U+R/2\|_F^2+(2/5)\sum_i\langle U_i,Q_i\rangle\). Split the squared norm into its orthogonal components. The local contribution for each factor, after multiplication by five, is
\(\|U_i+(X_i-Q_i)/2\|_F^2+2\langle U_i,Q_i\rangle
 =\|U_i+(X_i+Q_i)/2\|_F^2-\langle X_i,Q_i\rangle\).
Thus the exact equality is
\[
\frac{\|R\|_F^2}{4}
 =\|U_\perp+R_\perp/2\|_F^2
 +\frac15\sum_{i=A,B}
    \left(\|U_i+(X_i+Q_i)/2\|_F^2-\langle X_i,Q_i\rangle\right).
\]
Putting \(a=m+1/2\), \(c=m\theta-1/2\) and using \(U_i=m(X_i-\theta Q_i)\), we obtain
\[
\overline{\|aX_i-cQ_i\|_F^2}-v\le\frac58\|R\|_F^2. \tag{1}
\]

## Rational certificate for the strict upper bound

Choose
\[
\gamma=\frac{67}{125},\qquad \eta=\frac{23}{40},\qquad \mu=\frac{217}{250},
\qquad m_*=\frac{6909}{5000},\qquad k=1+2\eta+\mu.
\]
Suppose \(m\ge m_*\). On \([m_*,711/500]\), the real symmetric matrix
\[
M(m)=\begin{pmatrix}
a^2+\eta & -ac-k/2\\
-ac-k/2 & c^2+\eta
\end{pmatrix}
\]
is positive definite. Its first diagonal entry is positive. Its determinant is the quadratic
\[
\det M(m)=\eta(a^2+c^2)-kac+\eta^2-k^2/4,
\]
whose leading coefficient is \(\eta(1+\theta^2)-k\theta=-10573/22445\). Concavity bounds the determinant from below by the smaller of its two positive endpoint values
\[
\det M(m_*)=\frac{716918587}{561125000000},
\qquad
\det M(711/500)=\frac{3926077}{5611250000}.
\]

Apply the positive quadratic form to each pair \((X_i,Q_i)\) in an orthonormal basis of the real Hermitian space and take the mean. Expanding the terms gives
\[
0\le\overline{\|aX_i-cQ_i\|_F^2}+\eta e^2-(1+\mu)v .
\]
Using (1), \(e^2\le (5/2)\|R\|_F^2\), \(v\ge \gamma(m-1)\) and \(\|R\|_F^2\le K(m)\) yields
\[
\mu\gamma(m-1)
 \le \left(\frac58+\frac{5\eta}{2}\right)K(m).
\]
The left side increases with \(m\), and the right side decreases. At the left endpoint the inequality already fails by the exact amount
\[
\mu\gamma(m_*-1)-\left(\frac58+\frac{5\eta}{2}\right)K(m_*)
   =\frac{79579}{625000000}>0.
\]
Thus \(m_5<m_*\) and \(\kappa_5<5+25m_*=7909/200\). The coefficient bounds the physical problem strictly at every positive slack by the block-positive formulation. The exact unrestricted value of \(\kappa_5\) remains open.

## Exact replay

Run the following command from this experiment directory with Python 3.10 or later.

    python3 -IBS verify.py

The script checks the rational comparisons for the affine interval and the strict upper slope. Its JSON output matches [the recorded execution](replay.json). The analytic argument above proves the inequalities over all Hermitian matrices in the stated model.
