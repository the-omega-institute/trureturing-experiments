# Optimal conditional qualification on the four-slot Pell code

For one nontrivial sharp effect \(P\) on a finite-dimensional complex code, the minimum number of fixed full-rank probes is \(r^2+s^2\), where \(r=\operatorname{rank}P>0\) and \(s=\operatorname{rank}(I-P)>0\). On the #3754 code, the positive \(A_Z\) outcome has \(r=s=2\). The eight probes below force scalar success and the correct pullback of that outcome. Their worst-case operator-norm stability has order \(\sqrt{\epsilon}\) for conditional probability errors bounded by \(\epsilon\).

## Conditional residual

Let \(Q=I-P\), \(B=H-A\), and \(0\le A,B\), \(0\ne H=A+B\le I\). These inequalities hold for a common trace-nonincreasing CP branch with success effect \(H\) and outcome pullback \(A\). For a full-rank density \(\rho\), set \(x=\operatorname{tr}(P\rho)\) and \(p=\operatorname{tr}(H\rho)\). Then \(0<p\le1\) because \(p\ge\lambda_{\min}(\rho)\operatorname{tr}H>0\). The conditional error \(e\) and its linear residual obey
\[
L_\rho(A,B)=(1-x)\operatorname{tr}(A\rho)-x\operatorname{tr}(B\rho)=pe.
\]
In particular, exact agreement is equivalent to \(L_\rho(A,B)=0\). Throughout, the observed quantity is the conditional probability of this one effect on each fixed input.

## Sufficiency for every pair of positive ranks

Use the two full-rank mixtures
\[
\rho_x=xP/r+(1-x)Q/s,\qquad x=1/4,\ 3/4 .
\]
Put \(\alpha=\operatorname{tr}(QA)/s\), \(\beta=\operatorname{tr}(PB)/r\) and \(\gamma=\operatorname{tr}(PA)/r-\operatorname{tr}(QB)/s\). The normalized residual is
\[
M_x=\frac{L_{\rho_x}}{x(1-x)}
=\gamma+\frac{1-x}{x}\alpha-\frac{x}{1-x}\beta .
\]
Thus \(M_{1/4}-M_{3/4}=(8/3)(\alpha+\beta)\). Under exact agreement, both nonnegative leakage means vanish. For a positive matrix \(A\), \(\operatorname{tr}(QA)=\|A^{1/2}Q\|_{\mathrm{HS}}^2\), so \(AQ=0\). The same argument gives \(BP=0\). Either mixture equation now gives \(\gamma=0\). Write \(h\) for the common block mean.

Let \(d=r+s\) and \(\sigma=I/d\). In each block of dimension \(k\), use the traceless Hermitian basis consisting of \(E_{jj}-E_{kk}\) for \(j<k\) and \(E_{ij}+E_{ji}\), \(\mathrm i(E_{ji}-E_{ij})\) for \(i<j\). Extend each direction \(T\) by zero on the other block. Each direction has operator norm \(1\), so the probe \(\sigma+T/(2d)\) has smallest eigenvalue at least \(1/(2d)\) and unit trace. Its target is \(x_0=r/d\). After the mixture equations, \(L_\sigma=0\). For a \(P\)-direction the residual of the perturbed state is \((1-x_0)\operatorname{tr}(AT)/(2d)\), so exact agreement forces \(\operatorname{tr}(AT)=0\). For a \(Q\)-direction the residual is \(-x_0\operatorname{tr}(BT)/(2d)\), which similarly forces \(\operatorname{tr}(BT)=0\). The traceless parts on both blocks vanish by the trace inner product. Consequently \(A=hP\), \(B=hQ\) and \(H=hI\), with \(0<h\le1\). Such a pair gives exact agreement on every input. The number of probes is \(2+(r^2-1)+(s^2-1)=r^2+s^2\). Their entries are Gaussian rational in the adapted basis.

## Necessity for every fixed list of fewer probes

Take any \(n<r^2+s^2\) full-rank probes, with arbitrary entries, and let \(L\) collect their residuals. The real space \(V\) of Hermitian pairs \((D,E)\) satisfying \(D=PDP\), \(E=QEQ\) has dimension \(r^2+s^2\). The line through \(X_0=(P/2,Q/2)\) lies in \(\ker(L|_V)\).

If \(\operatorname{rank}(L|_V)\le r^2+s^2-2\), choose \((D,E)\in\ker(L|_V)\) independent of \(X_0\). The pair \(X_0+t(D,E)\) passes every probe. For \(0<t<1/[4(1+\|D\|+\|E\|)]\), its components are positive on their supporting blocks and its sum lies strictly between \(0\) and \(I\). The pair lies outside the line of qualified pairs.

If \(\operatorname{rank}(L|_V)=r^2+s^2-1\), then \(n=r^2+s^2-1\) and \(L|_V\) is onto \(\mathbb R^n\). Choose \((D,E)\in V\) with \(L(D,E)=-L(Q,0)\). Then
\[
A=P/2+t(D+Q),\qquad B=Q/2+tE
\]
passes every probe. The same bound on \(t\) keeps the supporting blocks positive and \(0<H<I\), while the added \(Q\)-block of \(A\) equals \(tQ\). Hence \(A\) cannot equal \(hP\).

Both pairs can serve as effects of a common accepted CP branch. For unit vectors \(u\in\operatorname{ran}P\) and \(v\in\operatorname{ran}Q\), the map
\[
\rho\longmapsto\operatorname{tr}(A\rho)|u\rangle\langle u|
+\operatorname{tr}(B\rho)|v\rangle\langle v|
\]
is CP by spectral decomposition of the two positive effects, with trace bounded by \(\operatorname{tr}\rho\) on positive inputs because \(A+B\le I\). Its success effect is \(H\), and its pullback of \(P\) is \(A\). The argument permits probes with off-block entries.

## Eight probes and their Gaussian-rational pullback

In the #3754 spinor order \((|10\rangle,|11\rangle,|00\rangle,|01\rangle)\), \(P=\operatorname{diag}(1,1,0,0)\). Use the two mixtures above with \(r=s=2\), and use \(I/4+T/16\) for each \(T\) in the two supported triples \(X,Y,Z\). The Pauli convention is \(X_{12}=X_{21}=1\), \(Y_{12}=-\mathrm i\), \(Y_{21}=\mathrm i\), \(Z=\operatorname{diag}(1,-1)\) in each local block. The two weights have target \(x=1/4,3/4\), respectively, with spectrum \((1,1,3,3)/8\) for each mixture. Every Pauli probe has target \(1/2\) and spectrum \((3,4,4,5)/16\). The exact sufficiency argument applies at the step \(1/16\).

The coordinate map from quaternion slots \((1,i,j,k)\) to spinor slots is \(U=M/\sqrt2\), with the #3754 matrix
\[
M=
\begin{pmatrix}
-1&0&0&-\mathrm i\\
0&-\mathrm i&1&0\\
0&\mathrm i&1&0\\
1&0&0&-\mathrm i
\end{pmatrix}.
\]
Here \(\mathrm i\) denotes the complex scalar and \(i\) denotes the quaternion basis label. Direct multiplication gives \(M^\dagger M=MM^\dagger=2I\). Left multiplication by \(k\) sends the four quaternion slots to \((k,j,-i,-1)\), which gives \(M^\dagger P M/2=P_{\mathbb H}=(I-\mathrm iL_k)/2\), the positive \(A_Z=-\mathrm iL_k\) projector. For any spinor matrix \(C\), its quaternion-coordinate pullback is \(C_{\mathbb H}=M^\dagger C M/2\). In particular the eight input densities are
\[
\frac{x}{2}P_{\mathbb H}+\frac{1-x}{2}(I-P_{\mathbb H})\quad(x=1/4,3/4),
\qquad
\frac I4+\frac{M^\dagger T M}{32}\quad(T\in\{X_P,Y_P,Z_P,X_Q,Y_Q,Z_Q\}).
\]
They have entries in \(\mathbb Q(\mathrm i)\). Conjugation preserves spectra, all target traces, and both numerator and denominator of every conditional probability when the effects are pulled back as well. The replay emits the eight explicit quaternion matrices.

## Square-root stability of these eight probes

Assume \(|e|\le\epsilon\) on each probe and use \(\alpha,\beta,\gamma\) with \(r=s=2\). Each mixture satisfies \(|M_x|\le16\epsilon/3\) by \(p\le1\). Taking the difference and mean of the two equations gives
\[
\alpha+\beta\le4\epsilon,\qquad
\left|\gamma+\tfrac53(\alpha-\beta)\right|\le\tfrac{16}{3}\epsilon .
\]
In particular \(|\gamma|\le12\epsilon\) and \(|\gamma+\alpha-\beta|\le8\epsilon\). Set \(D=A-B\). At \(\sigma=I/4\), \(\operatorname{tr}(D\sigma)=(\gamma+\alpha-\beta)/2\), so its absolute value is at most \(4\epsilon\). Each actual Pauli probe has \(x=1/2\), so \(|\operatorname{tr}(D(\sigma+T/16))|\le2\epsilon\). Subtracting the calculated trace at \(\sigma\) yields \(|\operatorname{tr}(DT)|\le96\epsilon\). In either block the three traceless Pauli coefficients are \(\operatorname{tr}(DT)/2\). By the Pauli anticommutation identities, the traceless part of the corresponding block of \(D\) has norm at most \(48\sqrt3\,\epsilon\).

The positive leakage blocks \(QAQ,PBP\) have means \(\alpha,\beta\), respectively. A positive \(2\times2\) block of mean \(m\) has norm at most \(2m\) and traceless part of norm at most \(m\). Since \(PHP=PDP+2PBP\) and \(QHQ=-QDQ+2QAQ\), each traceless diagonal block of \(H\) has norm at most \((48\sqrt3+8)\epsilon\). The difference of the two means is \(\gamma+\beta-\alpha\), of absolute value at most \(16\epsilon\). With \(h=\operatorname{tr}(H)/4\), the block-diagonal part of \(H-hI\) thus has norm at most \((48\sqrt3+16)\epsilon\). The traceless part of \(PAP=PDP+PBP\) has norm at most \((48\sqrt3+4)\epsilon\), and its mean differs from \(h\) by \((\gamma-\alpha-\beta)/2\), of absolute value at most \(8\epsilon\). Together with \(\|QAQ\|\le8\epsilon\), this bounds the block-diagonal part of \(A-hP\) by \((48\sqrt3+12)\epsilon\).

For any positive \(C\), Cauchy–Schwarz applied to \(C^{1/2}\) gives \(\|PCQ\|^2\le\|PCP\|\|QCQ\|\). Since \(A,B\le I\), this gives \(\|PAQ\|\le\sqrt{2\alpha}\), \(\|PBQ\|\le\sqrt{2\beta}\), and \(\|PHQ\|\le2\sqrt{\alpha+\beta}\le4\sqrt{\epsilon}\). The full Hermitian off-diagonal part has norm equal to that of its upper-right block. The following bound holds for the same \(h>0\):
\[
\max\{\|H-hI\|,\ \|A-hP\|\}
\le 4\sqrt{\epsilon}+(48\sqrt3+16)\epsilon.
\]

## Sharpness on the existing rational family

For rational \(0<t<1\), let \(h_0=1/[2(1+t^2)]\), \(\delta=t^2h_0\) and \(a=th_0\). In the spinor blocks take
\[
A=\begin{pmatrix}h_0I_2&aI_2\\aI_2&\delta I_2\end{pmatrix},
\qquad
B=\begin{pmatrix}\delta I_2&aI_2\\aI_2&h_0I_2\end{pmatrix}.
\]
Both are positive because \(a^2=h_0\delta\). Their sum has eigenvalues \(1/2\pm2a\) in \((0,1)\) since \(0<t<1\). Thus the family gives admissible branches by the same CP realization. All eight states are block diagonal in this basis. For any one of them with target \(x\), the success probability is \(1/2\) and \(\operatorname{tr}(A\rho)=h_0x+\delta(1-x)\). Its conditional error is \(2\delta(1-2x)\), giving errors \(+\delta,-\delta\) on the mixtures and zero on each Pauli probe. The scalar minimizing the operator distance to \(H\) is \(1/2\), the midpoint of its two eigenvalues, so
\[
\inf_{c\in\mathbb R}\|H-cI\|=2a=2\sqrt{(1/2-\delta)\delta}.
\]
Also \(\|A-cP\|\ge\|PAQ\|=a\) for any scalar \(c\). As positive rational \(t\) tends to zero, \(\epsilon=\delta\) tends to zero and the respective lower bounds divided by \(\sqrt{\epsilon}\) tend to \(\sqrt2\) and \(1/\sqrt2\). This proves the exponent is sharp for the eight probes. Pullback preserves this family, its conditional errors, and its distances in the four-slot code.

## Reproduce

Run the standard-library replay from the directory containing this proof. The optional repeatable argument accepts any rational family parameter in \((0,1)\).

~~~sh
python3 -IBS ch39-pell-eight-probe-qualification.py
python3 -IBS ch39-pell-eight-probe-qualification.py --t 7/13
~~~

The replay verifies the transported projector, all eight probe spectra and expectations, both mixture coefficients in the leakage difference, an exact qualifying branch, and feasible rational countermodels for all eight single deletions. On the supported space the eight equations have rank seven, and deletion gives rank seven for each removed mixture and rank six for each removed Pauli probe. It also verifies the rational family's effect identities, conditional errors, and scalar distance at the chosen parameters. The proof gives the arbitrary-rank minimum and the uniform stability estimate. The scope is the common-branch operator model on prescribed full-rank inputs.

## Sources

- The common accepted branch and quaternion coordinate convention are those of the midpoint experiment. Its exact test uses all full-rank densities. [Common-herald midpoint test](ch39-pell-common-herald-midpoint.md)
- The single-outcome experiment extends the implementation questions for the regional readout with a finite calibration criterion on prescribed code states. [Chapter 39 regional readout](https://github.com/the-omega-institute/trureturing-books/issues/8449)
