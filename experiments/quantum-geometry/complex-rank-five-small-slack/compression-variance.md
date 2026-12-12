# Improved upper slope from Haar compression variance

Let \(F(\epsilon)\) maximize the leading-five eigenvalue sum over positive semidefinite trace-one matrices on \(\mathbb C^5\otimes\mathbb C^5\) with maximum unit-product expectation at most \(1/25+\epsilon\). Then
\[
5+\frac{25(1+\sqrt{17})}{4}\le\kappa_5<\frac{395279}{10000},
\qquad F(\epsilon)=\frac15+\kappa_5\epsilon\quad(0\le\epsilon\le2/875).
\]
For every \(\epsilon>0\), \(F(\epsilon)<1/5+(395279/10000)\epsilon\). The exact unrestricted slope and unrestricted optimality of the graph witness remain open.

Use the block-positive formulation from [the affine interval and elementary slope bound](README.md). Let \(m_5\) be its unrestricted optimum. The slope is \(5+25m_5\). For a Hermitian matrix \(H\), use \(H_x=(\langle x|\otimes I_5)H(|x\rangle\otimes I_5)\), the two partial traces \(H_A,H_B\), and the real Frobenius pairing. Write \(q_x=(\operatorname{Tr}T_x)^2-\operatorname{Tr}(T_x^2)\).

## Marginal budget with a variable coefficient

Fix a maximizing pair, write \(m=m_5\), \(X=T-I/25\), \(Y=P-I/5\), and \(U=-TP-(m/5)P\). Local filtering by \(I+\tau(H\otimes I)\), with normalization by the trace, is feasible for both signs near zero. Its fixed-\(P\) derivative at zero is \(2\operatorname{Tr}[(H\otimes I)(-TP-mT)]\). It vanishes for all Hermitian \(H\) and in each orientation, so \(U_i=mD_i\), where \(D_i=X_i-Y_i/5\) and \(i=A,B\). Let \(e^2=\overline{\|D_i\|_F^2}\), \(u=\overline{\|X_i\|_F^2}\), \(d=d_A+d_B\), \(d_i=\langle X_i,Y_i\rangle-(m-1)\), and \(\Delta=1-\|T\|_F^2\). A bar denotes the orientation mean. In the first orientation \(d_B=30\mathbb E\operatorname{Tr}(T_x P_x)\), and the swapped formula holds for \(d_A\). In particular \(d_i\ge0\). The two nonnegative Haar averages of \(q_x\) also give \(|\|X_A\|_F^2-\|X_B\|_F^2|\le\Delta\).

Take \(c=26683/50000\), \(k=(1+5c)/2\), \(a=k-1\), \(j=a/m\), and \(\alpha=1-2k/5\). On traceless matrices use the orthogonal local projection \(H_{\rm loc}=(H_A\otimes I+I\otimes H_B)/5\). Set \(E=X+cY+jU\), so \(E_i=k(X_i+Y_i/5)\). Put \(w_U=j(2-j)\), \(w_d=4k^2/25\), and \(w(m)=2k^2/5+(2/5)a(2m-a)\). The budget identity for this \(c\) and gives
\[
K(m)=\|E_\perp\|_F^2+\Delta+w_d d+w_U\|U_\perp\|_F^2+w(m)e^2,
\qquad K(m)=\frac{24}{25}+4c^2-2c(m+1/5)-\frac{8k^2}{25}(m-1).
\]
Indeed \(Y\) and \(U\) are orthogonal, \(\langle X,Y\rangle=-m-1/5\), \(\|Y\|_F^2=4\), and \(\langle X,U\rangle=-\|U\|_F^2\) by support. Expand \(\|E\|_F^2\), then subtract \(\|E_{\rm loc}\|_F^2=(2k^2/5)\left(e^2+(4/5)(m-1+d/2)\right)\) and use \(\|U_{\rm loc}\|_F^2=(2/5)m^2e^2\).

At a proposed slope \(s_*\), set \(m_*=(s_*-5)/25\) and suppose \(m\ge m_*\). In the two comparisons below \(m_*>a>0\) gives \(0<j<1\), so every term of the budget is nonnegative. Write \(K_*=K(m_*)\), \(w=w(m_*)\), \(b_K=2c+8k^2/25\). Then \(m\le m_*+K_*/b_K=:M\) and \(e\le\sqrt{K_*/w}\). With \(v=(m-1)/5+d/10\), Cauchy–Schwarz gives \(|u-v|\le e\sqrt u\). Thus \(v\le v_{\max}=(M-1)/5+K_* /(10w_d)\), and
\[
\max_i\|X_i\|_F\le \sqrt{r_{\max}^2+K_*/2},
\qquad r_{\max}=\frac{e_{\max}+\sqrt{e_{\max}^2+4v_{\max}}}{2},
\qquad e_{\max}=\sqrt{K_*/w}.
\]
Use any directed rational upper rounding of this marginal bound, denoted by \(R\) below.

## Upper compression variance with traceless coefficients

For the first orientation let \(S=T_x\), \(t=\operatorname{Tr} S\), \(C=(X_B+cY_B)/5\). Compressing \(X+cY\) gives
\[
(C-\alpha t I)\sqrt S
=(S-tI)\sqrt S+cP_x\sqrt S
 -(E_\perp)_x\sqrt S+j(U_\perp)_x\sqrt S+c\langle x,D_Ax\rangle\sqrt S.
\]
It follows from \(X_A+cY_A=2kX_A-5cD_A\) by compressing \(X+cY\). The scalar terms cancel because \(2k=1+5c\). Let \(\mathcal L\) be the orientation-averaged Haar integral of the squared Frobenius norm of the left side.

The first two terms have nonpositive real cross product since \(SS-tS\preceq0\) and \(P_x\succeq0\). Their squared norms are at most \((4/5)tq_x\) and \(c^2\operatorname{Tr}(SP_x)\), respectively. The first uses the normalized compression eigenvalues and \(e_3\le e_2^2/2\), \(e_2\le2/5\), so \(e_2+3e_3\le (8/5)e_2\). For the second use \(0\preceq P_x\preceq I\).

To estimate \(\mathbb E[tq_x]\), write \(a_i\) for the eigenvalues of \(T_A\) and \(p_i=|x_i|^2\) in an eigenbasis. The \(p_i\) have the uniform simplex law, obtained by normalizing five independent exponential squared magnitudes of complex Gaussians. Conditioning on \(p_i=z\) leaves independent uniform phases and the remaining squared magnitudes distributed as a uniform simplex scaled by \(1-z\). Phase averaging the bidegree-\((2,2)\) polynomial \(q_x\) leaves a quadratic in the \(p_i\). Its conditional mean is therefore a nonnegative quadratic in \(z\). The marginal of \(z\) is beta \((1,4)\). The monic polynomial \(z^2-4z/7+1/21\) is orthogonal to \(1,z\), with one root in \((1/10,1/5)\) and one in \((1/5,19/40)\). The two nodes and the positive weights matching mass and mean integrate through degree three by polynomial division. Applying the formula to the conditional mean and its product with \(z\) shows
\[
1/10\le h_i=\frac{\mathbb E[p_i q_x]}{\mathbb E q_x}\le19/40
\]
when the denominator is positive. The vector \((19/40,9/40,1/10,1/10,1/10)\) majorizes \(h\), by these bounds and \(\sum h_i=1\). Its squared distance to uniform is \(17/160<(33/100)^2\). Since \(t=\sum_i a_i p_i\), centered Cauchy–Schwarz gives
\[
\mathbb E[tq_x]\le\Big(\frac15+\frac{33}{100}\|X_A\|\Big)\mathbb E q_x .
\]
If \(\mathbb E q_x=0\), the bound follows by nonnegativity. The orientation mean of \(\mathbb E q_x\) is \(\Delta/30\), and the mean of \(\mathbb E\operatorname{Tr}(SP_x)\) is \(d/60\).

Thus the first group costs at most \(A_1(\Delta+w_d d)\), where \(A_1=c^2/(60w_d)\) dominates \((4/150)(1/5+(33/100)R)\) at both certified comparisons.

For traceless Hermitian \(H\) the third Haar moment gives
\[
\mathbb E[t\langle x,Hx\rangle^2]
=\frac{\|H\|_F^2+2\operatorname{Tr}(T_AH^2)}{210}.
\]
The eigenvalues of \(H^2/\|H\|_F^2\) are nonnegative, sum to one and are at most \(4/5\) by tracelessness and Cauchy–Schwarz. Their vector is majorized by \((4/5,1/5,0,0,0)\). Consequently their squared distance from uniform is at most \(12/25\). Frobenius Cauchy–Schwarz now gives
\[
\operatorname{Tr}(T_AH^2)\le (1/5+\sqrt{12/25}\,R)\|H\|_F^2,\qquad
J=\frac{7/5+2\sqrt{12/25}\,R}{210}.
\]
For \(B=E_\perp,U_\perp\) each compression \(B_x\) is traceless because \(B_A=0\), so \(B_x^2\preceq(4/5)\|B_x\|_F^2 I\). Expanding \(B_x\) in a Hermitian orthonormal basis on the other factor gives coefficients \(\langle x,Hx\rangle\) with \(\operatorname{Tr}H=0\) because \(B_B=0\). Therefore \(\mathbb E\|B_x\sqrt S\|_F^2\le(4/5)J\|B\|_F^2\). Apply the same cubic contraction directly to \(H=D_A\) for the scalar term. Its averaged squared norm is at most \(c^2 Je^2\).

Use the triangle inequality for the orientation-averaged Haar \(L^2\) norm and weighted Cauchy–Schwarz for the first group and the two perpendicular terms. Since \(j^2/w_U=a/(2m-a)\le a/(2m_*-a)\), we obtain
\[
\sqrt{\mathcal L}\le\sqrt{A(K_*-we^2)}+Be,\qquad
A=A_1+\frac45 J\left(1+\frac{a}{2m_*-a}\right),\qquad B=c\sqrt J .
\]

## Exact scalar comparison and certificate decay

For the lower bound, in a \(C\)-eigenbasis \(f\) write \(\langle f,Sf\rangle=\langle x,H_f x\rangle\) with \(H_f\succeq0\) and \(\sum_f H_f=T_A\). In the \(T_A\)-eigenbasis with eigenvalues \(a_i\), phase averaging replaces those weights by \(\sum_i(H_f)_{ii}|x_i|^2\). Under the Haar law tilted by \(5|x_i|^2\), the variance of \(t\) is \((\|X_A\|_F^2+(5/6)(a_i-1/5)^2)/42\). This follows by subtracting the squared mean \(((1+a_i)/6)^2\) from \(((1+a_i)^2+\sum_r a_r^2+a_i^2)/42\). Summing the variance lower bound for each square with weights \((H_f)_{ii}/5\) and using Jensen with weights \(a_i\) and then on the two orientations gives \(\mathcal L\ge\alpha^2(u+(5/6)u^2)/210\).

Put \(q=(m_*-1)/5\), \(r=\sqrt u\), and \(g(r)=r\sqrt{1+(5/6)r^2}\). Since \(r^2+er\ge v\ge q\), we have \(r\ge(\sqrt{e^2+4q}-e)/2\ge\sqrt q-e/2\). The increasing convex function \(g\) on \([0,\infty)\) gives
\[
\sqrt{\mathcal L}\ge L_0-De,\qquad
L_0^2=\frac{\alpha^2q(1+5q/6)}{210},\qquad
D^2=\frac{\alpha^2(1+5q/3)^2}{840(1+5q/6)}.
\]
Combining gives \(L_0\le\sqrt{A(K_*-we^2)}+(B+D)e\). The right side has exact maximum \(\sqrt{K_*H}\) for \(H=A+(B+D)^2/w\), by Cauchy–Schwarz with equality at \(e=(B+D)\sqrt{K_*}/(w\sqrt H)\). At \(s_*=395279/10000\), the exact replay proves \(L_0^2-K_*H>11/500000000\); in particular \(m_5<345279/250000\). The verifier uses directed rational square-root enclosures and prints all reported margins. [Exact verifier](verify_compression_variance.py)

At \(s_*=197639/5000=39.5278\), with the same \(c\) and coefficient selection, the optimized tangent gap is in \((-155,-153)\times10^{-9}\). Even with the exact nonlinear lower \(r=(\sqrt{e^2+4q}-e)/2\), the feasible scalar split \(e=19/2500\) leaves more than \(7/50000000\) of excess upper variance. This split belongs to the scalar relaxation. For the coefficients frozen at \(39.5278\), the exact secant decay in the gap per unit decrease of proposed slope from \(39.5279\) to \(39.5278\) is
\[
\frac{\alpha^2}{26250}\left[1+\frac56(q_{\rm high}+q_{\rm low})\right]+\frac{b_K H}{25}
\in\left(\frac7{4000},\frac{177}{100000}\right).
\]
Here the first term is the secant of \(L_0^2\) since \(q=(s_*-30)/125\). The second comes from the affine budget. The exact optimization is over the displayed scalar budget at fixed \(c\) and fixed coefficients.

## Exact replay

Run the following command from this directory with Python 3.10 or later.

    python3 -IBS verify_compression_variance.py

The script verifies the quadrature bounds, uses directed rational square-root enclosures for the scalar inequality, and prints the [recorded result](compression-variance-replay.json).
