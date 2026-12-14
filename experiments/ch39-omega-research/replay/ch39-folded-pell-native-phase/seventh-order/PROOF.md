# Seventh-order deficit for the fixed Pell laboratory

For either loss convention, the infimum over finite native words, including the empty word, is
\[
\inf_w D(w,\eta)=P_6(\eta)+\frac{8147}{32768}\eta^7+O(\eta^8),
\qquad \eta\downarrow0,
\]
where
\[
P_5=\frac7{32}\eta^2+\frac{19}{64}\eta^3+\frac{621}{2048}\eta^4+
\frac{2269}{8192}\eta^5,\qquad P_6=P_5+\frac{15985}{65536}\eta^6 .
\]
The lower error is uniform over all finite words and the upper error is uniform over the full fractional phase. In particular every word eventually has \(D>P_6\). Exact \(P_6+(8147/32768)\eta^7\) feasibility, attainment at fixed retention and the global crossing remain open here.

## Model and inherited estimates

The seed is \(ww^{\mathsf T}/10\) for \(w=(2,1,1,-2)^{\mathsf T}\). An address conjugates by one of the 64 pinned real orthogonal gates \(G_g\), in chronological order. With \(Y=G_g\rho G_g^{\mathsf T}\), take \(M=cY+(1-c)\operatorname{diag}Y\) and update \(\rho\) to \(M^2/\operatorname{tr}(M^2)\). The real retention \(c=1-\eta\) is shared by all steps. The fixed reader is \(B=E_{02}+E_{21}+E_{20}-E_{12}\) in the model's square axes, with matrix
\[
B=\begin{pmatrix}1&1&1&-1\\1&-1&-1&-1\\1&-1&-1&-1\\-1&-1&-1&1\end{pmatrix}.
\]
For \(S=\operatorname{tr}(B\rho)\), the signed and absolute losses are \(1-S/(2\sqrt2)\) and \(1-|S|/(2\sqrt2)\). The model is pinned at commit 33b070763fe518b562f133e8d4abe9b2ea54f734 and tree 73d769caf4c5e6f478f8b8202b703f81be32292d. [Pinned model source](https://github.com/the-omega-institute/trureturing/blob/33b070763fe518b562f133e8d4abe9b2ea54f734/D5/S3/Quantum/AURICOmega/SheetBeat/PellLaboratoryTransport.lean)

Pull back by the cumulative gate product, which a new gate multiplies on the left. The state has blocks \((pI+uX+vZ)/2\oplus(qI+tZ)/2\), with Pauli \(X,Z\), \(p+q=1\), \(r=(u^2+v^2)^{1/2}=1-q-2b\) and \(y=\log(v/u)\). Here \(b\) is the minor eigenvalue of the plus block. The seed has \(u=4/5,v=3/5\). Set \(a=1-\eta/2\). On a side (rows 0 and 1, with \(\epsilon=1-2\,\mathrm{row}\)), the pinched coordinates are
\[
(\tilde p,\tilde q,\tilde u,\tilde v,\tilde t)=
(cp+\eta/2,cq+\eta/2,cu,av+\epsilon\eta t/2,at+\epsilon\eta v/2).
\]
At a center (row 2), only \(v,t\) are scaled, by \(c\).

Use the all-depth R579 invariant for \(\eta\le 1/20\). It gives \(b+q\le2\eta^2\), \(u,v>0\), \(|t|\le q\), \(|t|\le v\), and \(|\Delta y|\le-\log c\). The mass bound follows by induction since the pinch dominates \(c\rho\) in positive semidefinite order. The pinched plus leading eigenvalue is at least \(c(1-b-q)\ge 1-\eta-2\eta^2\). The sum of squares of the remaining eigenvalues is at most \((\eta+2\eta^2)^2\). Dividing by the trace of the square bounds their total normalized mass by \(2\eta^2\). The same bound applies to the nearby pure references used below. The reader-orbit estimate forces the pulled-back reader to be \(+B\) for near-zero signed loss and \(\pm B\) for near-zero absolute loss. In these cases
\[
D=1-rF(y),\qquad F(y)=\frac{1+e^y}{\sqrt{2(1+e^{2y})}}.
\]

The uniform terminal localization of R580–R582 is an input. On \(D\le P_5+K\eta^6\) for any fixed \(K>1\), it gives \(y=O_K(\eta^3)\) and final five rows \((f,g,j,2,1-j)\) with \(f\in\{0,1,2\}\), \(g,j\in\{0,1\}\). In the quintic estimate the nonnegative suffix gap times \(\eta^5\), plus \(y^2/8\), is bounded by \(O_K(\eta^6)+O_K(\eta^3|y|)\). Completing the square first rules out the positive quintic gaps and then bounds the angle. These constants are independent of depth and phase. The seed angle \(-\log(4/3)\) and the increment bound give \(n\ge\log(4/3)/(2(-\log c))\) in this window for sufficiently small \(\eta\). In particular six rows are available and their inlet angles are all \(O_K(\eta)\).

## Uniform comparison at the exact terminal angle

Put \(z=y/\eta^3\). For a suffix of \(s=5\) or \(6\) rows, start a pure plus reference at an inlet angle tuned to the actual terminal \(y=z\eta^3\). The pure angle map at \(\eta=0\) is the identity, so the analytic implicit function theorem gives the local tuning. The tuned inlet is \(O(\eta)\) for bounded \(z\). Both trajectories lie in a common box \(\|\mu\|\le C_0\eta^2,\ |y|\le C_0\eta\), with \(\mu=(b,q,t)\). Finitely many suffixes and bounded \(z\) allow a common \(C_0\) and a common small-\(\eta\) range.

If \(Z_M=\operatorname{tr}(M^2)\), the mass map is
\[
\mu'=(\tilde b^2,(\tilde q^2+\tilde t^2)/2,\tilde q\tilde t)/Z_M,\qquad
\tilde b=(\tilde p-\sqrt{\tilde u^2+\tilde v^2})/2 .
\]
On this analytic box \(Z_M\) is bounded below, the tilded quantities are \(O(\eta)\), and their derivatives in \(\mu,y\) are \(O(1),O(\eta)\), respectively. The latter follows from their independence of \(y\) at \(\eta=0\). Thus the output mass derivatives are \(O(\eta),O(\eta^2)\). The angle increments are \(\log c\) at a center and
\(\log(a/c)+\log(1+\epsilon\eta t/(2av))\) on a side. Their derivatives in \(\mu,y\) are \(O(\eta),O(\eta^3)\) because \(v\) is bounded below and \(t=O(\eta^2)\).

Write \(\delta\mu_i,\delta y_i\) for differences between the two trajectories. Put \(M_i=\max_{i\le j\le s}\|\delta\mu_j\|\) and \(Y_i=\max_{i\le j\le s}|\delta y_j|\). Sum increment differences back from \(\delta y_s=0\) and apply the one-step mass estimate forward. For a common constant \(C\) this gives
\[
Y_i\le C\eta M_i+C\eta^3Y_i,\qquad
M_i\le\|\delta\mu_i\|+C\eta M_i+C\eta^2Y_i .
\]
Absorption gives \(M_i=O(\|\delta\mu_i\|)\) and \(Y_i=O(\eta\|\delta\mu_i\|)\). Substitution into the one-step estimate yields \(\|\delta\mu_{i+1}\|\le C'\eta\|\delta\mu_i\|\). Since \(\delta\mu_0=O(\eta^2)\), the terminal mass and loss errors are \(O(\eta^{s+2})\), using \(r=1-q-2b\) and equal terminal angles. This comparison uses only the invariant at the inlet and the last \(s\) rows. It allows arbitrarily large \(n\eta\).

## Exact coefficients and the lower bound

The rational replay uses \(U=\sqrt2u,V=\sqrt2v,T=\sqrt2t\) and a pure inlet
\[
(U,V)=\frac{(1-2x-x^2,1+2x-x^2)}{1+x^2}.
\]
Pinching is linear and squaring is quadratic, so homogeneous block squaring followed by a single terminal trace normalization gives the same state. Solve \(V-e^{z\eta^3}U=0\) successively modulo \(\eta^9\) with initial derivative \(4\) in \(x\). Normalize to get \(r=\sqrt{(U^2+V^2)/2}/\operatorname{tr}\) and \(D=1-(U+V)/(2\operatorname{tr})\) for that reference. The analytic dependence in \((\eta,y)\) bounds the degree in \(z\) by two through degree eight after \(y=z\eta^3\). Values at \(-1,0,1\) recover these coefficients, and Taylor estimates are uniform for bounded \(z\). [Exact series checker](check_radial.py)

Among the twelve five-row references the degree-six loss is a constant plus \((z-3/16)^2/8\), with minimized constants \(15985,16033,16241,16289\) divided by \(65536\). The minimum occurs on \(00120,01021,10120,11021\), and the first positive gap is \(48/65536\). For sufficiently small \(\eta\), \(D\le P_6+\eta^7\) implies the earlier window with \(K=2\). The five-row comparison then forces a minimizing suffix and \(|z-3/16|=O(\sqrt\eta)\).

Prepend \(h\in\{0,1,2\}\) to each minimizing suffix, writing \(\sigma=(h,f,g,j,2,1-j)\). The six-row table gives
\[
1-r=P_5+\left(\frac{16273}{65536}-\frac{3z}{64}\right)\eta^6+
\left(A_\sigma-\frac{15z}{256}\right)\eta^7+O(\eta^8),
\quad
A_\sigma=\frac{8507+64\mathbf1_{f\ne j}+6\mathbf1_{h=2}}{32768}.
\]
The six-row comparison transfers this with the stated error. A five-row comparison only gives \(O(\eta^7)\) error. Its aligned radial seventh numerators for the four minimizing suffixes are \(8505\) or \(8569\), with denominator \(32768\).

Evenness and the Taylor series of \(F\) give \(1-F(y)=y^2/8-17y^4/384+O(y^6)\). Thus \(r(1-F(y))=z^2\eta^6/8-7z^2\eta^8/256+O(\eta^9)\) on the six-row references and the compared words. Through degree seven, completion of the square gives
\[
D=P_6+\left(A_\sigma-\frac{45}{4096}\right)\eta^7+
 \frac{\eta^6}{8}\left(z-\frac3{16}-\frac{15}{64}\eta\right)^2+O(\eta^8).
\]
The four seventh numerators are \(8147,8153,8211,8217\) over \(32768\). Outside the narrower window \(D>P_6+\eta^7\) already gives the claimed lower estimate because \(8147/32768<1\).

## Phase-uniform finite witness

Use the R583 lower integer edge and the bounded-horizon phase equation of R581 audited in R584. Let
\[
\ell=\log(a/c),\quad d=\log(a^2/c),\quad H=\log(4/3)/\ell=Q+\theta,\quad
Q=\lfloor H\rfloor,\quad x=(1+\theta)\ell/d,\quad T_*=2\log(4/3).
\]
Take \(k=Q-1\) and choose the one of \(\lfloor x\rfloor,\lfloor x\rfloor+1\) giving odd \(n=k+3m\), where \(m\) is the center count. Both counts are within distance 1 of \(x\), even at integer \(x\). With \(s=n-m\), the series for \(\ell=\eta/2+O(\eta^2)\) and \(d=\eta^2/4+O(\eta^3)\) give, uniformly for \(0\le\theta<1\),
\[
\eta m=2(1+\theta)+O(\eta),\quad
\eta n=T_*+6(1+\theta)+O(\eta),\quad
\eta s=T_*+4(1+\theta)+O(\eta).
\]

The identity blocks \(A=(0,10)\), \(F=(1,26)\), \(E=(8,0,1,58)\), \(L_1=(11,16)\) have rows \(00,10,2200,20\). For positive odd \(j\), \(L_j=(11)A^{(j-1)/2}(16)\) has rows \(2^j0\) and identity product. Each \(A\) resets the prefix to \(G_{11}\), and its first gate \(G_0\) permutes the coordinate lines so the mid-pair row is still 2. The odd tail \((0,0,0,8,8,1,37)\) preserves \(B\), has rows \(0001021\) and ends in \(001021\). The even control \((0,0,0,8,1,37)\) has rows \(000120\), preserves \(B\) and gives \(8211/32768\) at the sextic phase minimum. [Exact native checks](check_native.py)

Supply \(m-7\) centers by \(L_{m-7}\) if this many centers is odd or \(L_1L_{m-8}\) otherwise. Write \(p\in\{1,2\}\) for the number of these clusters. Append \(A G_1 A G_2 A G_3 A\), where the first \(\tau\) gadgets are \(E\) and the rest are \(L_1L_1\). This supplies six centers. Append \(N=\lfloor(5/2)/(32\eta)\rfloor\) copies of \(V=(AF)^8\), followed by \(A^{h-j}F^j\) and the parity tail. The tail supplies the final center. For \(\pi=n\bmod2\) the available side-pair length is \(2h=s-19-p-\pi-32N\). It is even because all blocks before the tail have even length. Uniformly,
\[
2h\eta=T_*+4(1+\theta)-5/2+O(\eta)
       \ge 2+(T_*-1/2)-O(\eta),\qquad T_*>4/7 .
\]
Here \(T_*=4\operatorname{artanh}(1/7)\), so the margin above 2 stays positive.

For the phase equation, give rows signs \(s_i=1,-1,0\) for \(0,1,2\), and put \(s_i=0\) for \(i\le0\). The nominal angle starts at \(\log(3/4)\) and adds \(\ell\) at sides and \(\log c\) at centers. Let \(Q_i^{(2)}=(1+e^{2y_{i-1}^0}/(1+e^{2y_{i-1}^0}))/8\) at a side and zero elsewhere, including \(i\le0\). Then
\[
\begin{split}
z&=\widehat z+O_M(\eta),\qquad
\widehat z=\frac{d(m-x)}{\eta^3}+\frac J8+\eta C,\\
J&=\sum_i s_i s_{i-1},\\
C&=\sum_i\left[
(3/16+Q_{i-2}^{(2)}/4)s_i s_{i-1}
+\mathbf1_{s_{i-1}\ne0}s_i s_{i-2}/16
\right].
\end{split}
\]
The inherited phase error is for any fixed \(n\eta\le M\). The invariant and angle increment bound give lower bounds on both directional components there. The local expansion has error \(O_M(\eta^5)\) in each increment, giving \(O_M(\eta^4)\) in \(y\) and \(O_M(\eta)\) in \(z\). Bounded weights give \(\eta C=O_M(1)\). The chosen counts admit one \(M\) for all phases.

The clusters contribute zero internally. The gadget strip contributes \(8+\tau\) including its incoming edge. Each reserve copy contributes zero including its incoming edge, each coarse pair contributes \(+2\) for \(A\) or \(-2\) for \(F\), and the tail contributes \(2-\pi\) including its incoming edge. Therefore \(J=2h-4j+\tau+10-\pi\). Ordering \((j,\tau)\) by increasing \(4j+3-\tau\) decreases \(J\) by one at each step. Changing a gadget preserves the nominal angle after it, and changing a side pair preserves nominal angles throughout. A step changes only a bounded number of terms of \(C\), including at a rollover. The coarse values of \(\widehat z\) decrease in steps \(1/8+O_M(\eta)\). Their endpoints bracket \(3/16\) with margin of order \(1/\eta\) since \(8|d(m-x)|/\eta^2\le2+O(\eta)\) and \(2h\eta\) exceeds 2 by a fixed margin.

Now replace reserve copies of \(V\) in order by \(U=A^8F^8\). They agree at the first and last two signs, keep the nominal angles and have the same internal adjacent sum \(-1\). The lag-two sum increases by 28. The affected adjacent weights differ among themselves by \(O_M(\eta)\) across the fixed 32 positions, and their constant part cancels by equal adjacent sums. Seam products are preserved at both lags, also beside already-swapped blocks. Thus each swap raises \(\widehat z\) by \((7/4)\eta+O_M(\eta^2)\), with total span \(35/256+O_M(\eta)\). The span exceeds the coarse step by \(3/256+O_M(\eta)\). Starting at the first coarse value at or below \(3/16\), take the first fine value reaching it. This gives \(z=3/16+O_M(\eta)\) through the phase reset and at integer count switches.

The tail preserves \(B\) and all preceding products are identity, so the positive \(u,v\) give signed score \(2(u+v)>0\). For its last six rows \(001021\) the coefficient is \(8147/32768\), and the squared term costs \(O(\eta^8)\). Its angle and masses meet the six-row comparison hypotheses directly. This proves the upper bound for each sufficiently small real \(\eta>0\) with one word for both losses. The archived finite parameter runs sample this construction. The uniform estimates above provide the conclusion over the continuous phase.
