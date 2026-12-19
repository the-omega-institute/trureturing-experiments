# The R101 floor supplier and the closed tag902 exclusion

This experiment stage ports the audited R155 physical proof and the R101 floor. The [tag902 checker](physical-tag902.py) checks the closed rational bands, and [the R101 checker](r101-floor.py) checks the Schur comparisons and spherical moments. The parent127 trace bounds used below are in the [parent127 proof](upper-frobenius-parent127-proof.md).

Let \(B\) be an arbitrary-rank real symmetric PSD Gram on \(\mathbb R^5\otimes\mathbb R^5\), capped at one on all unit real product vectors. Let the ordered raw leading eigenvalues, counted with multiplicity and padded with zeros, be \(\lambda_1,\ldots,\lambda_5\). For any choice \(G\) of spectral leading-five factor, let \(A(z)\) be the reshaped slice of \(G^Tz\). Its covariance is \(GG^T=\operatorname{diag}(\lambda)\). Since \(G^T G\preceq B\), Cauchy–Schwarz on the retained product evaluations gives \(\|A(z)\|_{\rm op}\le\|z\|\). In particular \(\|A(z)\|_{\rm F}^2=\sum_j \lambda_j z_j^2\). The same properties hold in any full left/right orthogonal frame on the inputs. The product evaluations in two orthonormal coefficient directions obey the joint cap by Bessel.

## Exact R101 supplier

The R101 geometric argument constructs the corner required by \(\texttt{Tag902.R101CornerSupplier}\) from these two pencil properties alone. For the guard \(\lambda_4\ge 4-\delta\), put \(\delta=43/2000\). In the four-dimensional leading coefficient space choose a unit \(a\) at a zero of the odd continuous determinant on its unit sphere. Its slice is singular and has energy at least \(4-\delta>3\), so it has rank four by contractivity. In a full left/right SVD frame \(A(a)=\operatorname{diag}(D_0,0)\), with \(P_0=I-D_0^2\succeq0\), \(\operatorname{tr}P_0\le\delta\) and \(\|I-D_0\|\le d=11/1000\). The constraint that the last diagonal entry vanish cuts the three-dimensional leading space perpendicular to \(a\) down to dimension at least two. In a plane therein take a unit \(c\) and write
\[
 A(c)=\begin{pmatrix}U&b\\ k^T&0\end{pmatrix},\qquad U=S_0+K_0
\]
with \(S_0\) symmetric and \(K_0\) skew. For each unit retained \(v\), the coefficient Gram minor yields
\[
 |\langle D_0v,Uv\rangle|^2
 \le (1-\|D_0v\|^2)(1-\|Uv\|^2-|k^Tv|^2).
\]
It first gives \(\|S_0\|\le\alpha=158/1000\), using \(\|U\|\le1\), \(\|I-D_0\|\le d\) and \(d+\sqrt{\delta}\le\alpha\).

For \(x>0\), average the Schur complements of the positive deficits \((1+x)I-A(a\pm\sqrt{x}c)^TA(a\pm\sqrt{x}c)\) and divide by \(x\). The last diagonal is \(\gamma=1+x(1-\|b\|^2)>0\), and the resulting retained matrix is
\[
 F_x=I-U^TU-kk^T+P_0/x
       -(D_0bb^TD_0+xU^Tbb^TU)/\gamma \succeq0.
\]
Here the two off-diagonal columns are \(\mp\sqrt{x}D_0 b-xU^Tb\), whose cross terms cancel in the average. For \(x=3/10\), dropping the \(xU^Tbb^TU\) term and using
\(\|bb^T-D_0bb^TD_0/\gamma\|\le 2d+x/4\) gives an upper bound on \(U^TU+bb^T+kk^T\). The transpose gives the companion bound with \(UU^T\). Consequently
\[
 M=K_0^TK_0+bb^T+kk^T\preceq(1+\beta)I,\qquad
 \operatorname{tr}M\ge4-\delta-4\alpha^2,\qquad \beta=253/1500.
\]
The trace follows from the leading-space energy of \(c\). On its unit circle choose \(c\) at a zero of the odd scalar coefficient of \(b^\flat\wedge k^\flat\wedge\omega_{K_0}\). When the borders are independent the skew compression to their common orthogonal two-plane \(V\) vanishes by the wedge identity. When the borders are dependent, their common orthogonal space has dimension at least three. Choosing a vector \(v\) therein and a second vector orthogonal to \(v,K_0v\) produces such a \(V\). Hence \(\operatorname{tr}(M|_V)\ge 2-\delta-4\alpha^2-2\beta\) and all of this trace is the squared norm of the block from \(V\) to \(V^\perp\) of \(K_0\). The opposite block has the same squared norm. Since the two paired singular squares of \(K_0\) are at most one, the minimum singular value is at least \(735/1000\). Feeding the resulting bound for \(U\) back through the Gram minor gives \(\|S_0\|\le 131/1000\) and \(\|I-U^TU\|\le636/1000\).

For this fixed \(c\), let \(\epsilon_0<1\) cap the operator norm of \(I-U^TU\), equivalently that of \(I-UU^T\). It bounds both border squares. With \(b_2=\|b\|^2\), the Schur complement of \(I-A(c)^TA(c)\) satisfies
\[
 F_\infty = I-U^TU-kk^T-U^Tbb^TU/(1-b_2)\succeq0,\quad
 \operatorname{tr}F_\infty\le\delta+\frac{b_2(\epsilon_0-b_2)}{1-b_2}.
\]
The trace uses the energy of \(A(c)\) and \(\|U^Tb\|^2\ge(1-\epsilon_0)b_2\). Test \(F_\infty-F_x+P_0/x=(D_0bb^TD_0-U^Tbb^TU/(1-b_2))/\gamma\) on \(b/\sqrt{b_2}\) for \(b_2>0\). The skew quadratic form vanishes. With \(H_0\) an upper bound for \(\|S_0\|\), this gives
\[
 1-\delta-H_0^2/(1-b_2)
 \le [1+x(1-b_2)]\big[\delta(1+1/x)/b_2+(\epsilon_0-b_2)/(1-b_2)\big].
\]
The transpose gives the same implication for \(k_2=\|k\|^2\). The right side is decreasing for \(0<b_2\le\epsilon_0\), while a current border bound gives a lower bound on the left. Each strict rational comparison in R101 rules out a closed upper interval of border squares. With the resulting new upper bound \(h_b\), the energy of \(A(c)\) gives \(\operatorname{tr}(I-U^TU)\le\delta+2h_b\) and \(\operatorname{tr}(I-U^TU-kk^T)\le\delta+h_b\). The initial Gram minor then gives \(\|S_0\|\le d+\sqrt{\delta(\delta+h_b)}\). The eleven directed comparisons in the original checker end at \(h_b=119/1000\), \(\operatorname{tr}(I-U^TU)\le519/2000\) and \(\|S_0\|\le66/1000\).

Write \(K_0=J_0 Q_0\) in its skew polar decomposition, where \(J_0\) is orthogonal and \(J_0^2=-I\), and \(Q_0\) is positive and commutes with \(J_0\). From \(K_0^TK_0+S_0^2=(U^TU+UU^T)/2\), the checked constants give \(Q_0\succeq(856/1000)I\) and \(D_0\succeq(989/1000)I\). There is a unit \(z\in\operatorname{span}(a,c)^\perp\) whose skew \(4\times4\) corner \(L_0\) commutes with \(J_0\). Indeed \((L_0+J_0L_0J_0)/2\) is the linear projection onto the skew anticommuting subspace, which has dimension two. In a frame where \(J_0=\operatorname{diag}(J_2,J_2)\) this subspace has zero diagonal blocks and one symmetric traceless off-diagonal block. Its domain of coefficient directions has dimension three.

Let \(T=S_1+L_0\) be the corner of \(A(z)\) in the original SVD frame of \(A(a)\). The polar decomposition is used to bound it in that frame. Put \(P_L=J_0^TL_0\), which is symmetric and has the same Frobenius norm as \(L_0\). The symmetric averages of the right and left mixed Gram forms on the retained physical space are
\[
 N_{D_0}=\operatorname{sym}(D_0S_1),\qquad
 N_U=\operatorname{sym}(S_0S_1+Q_0P_L).
\]
For a positive matrix \(R\), the entrywise multipliers of \(X\mapsto\operatorname{sym}(RX)\) on symmetric \(X\) in its eigenbasis are the pairwise means of its eigenvalues. This gives \(\|N_{D_0}\|_{\rm F}\ge (989/1000)\|S_1\|_{\rm F}\) and \(\|N_U\|_{\rm F}\ge\max(0,(856/1000)\|L_0\|_{\rm F}-(66/1000)\|S_1\|_{\rm F})\). The checked two-variable quadratic comparison gives
\[
 \|N_{D_0}\|_{\rm F}^2+\|N_U\|_{\rm F}^2\ge (18/25)\|T\|_{\rm F}^2 .
\]
For either reference \(X=D_0,U\), apply the coefficient Gram minor to \(X,T\) and their transposes. They are compressed corners of slices in orthonormal coefficient directions. Average the squared mixed forms using convexity and take the expectation over the twelve \(v=(e_i\pm e_j)/\sqrt2\), \(i<j\) in physical dimension four. Their second moment is \(I/4\), and their fourth moment on symmetric pairs \(M_1,M_2\) gives \((\operatorname{tr}M_1\operatorname{tr}M_2+2\operatorname{tr}(M_1M_2))/24\). On the deficit side take \(M_1=I-X^TX\) and \(M_2=I-T^TT\), or their transpose analogues. The trace \(\operatorname{tr}((I-X^TX)T^TT)\) is nonnegative, so the expectation is at most \((6-\|T\|_{\rm F}^2)\operatorname{tr}(I-X^TX)/24\) for either side. On the mixed side drop the square of the trace to obtain
\[
 2\|N_X\|_{\rm F}^2\le (6-\|T\|_{\rm F}^2)\operatorname{tr}(I-X^TX).
\]
The sum of reference deficits is at most \(281/1000\). Therefore
\[
 \|T\|_{\rm F}^2\le\frac{6(281/1000)}{2(18/25)+281/1000}=\frac{1686}{1721}.
\]
The full SVD input rotations \(U_c,V_c\) of \(A(a)\), and the unit \(z\) just constructed, are the exact guarded R101 witness on \(G(U_c\otimes V_c)\). Right multiplication by this orthogonal matrix leaves \(GG^T\) fixed. The last row and last column of \(A(z)\) cost at most one each by contractivity. Thus \(\lambda_5\le\|A(z)\|_{\rm F}^2\le5128/1721<3\), as in the R145 witness consumer. The corner existence argument is classical matrix geometry, with a replay of its exact rational constants and moments.

Now let \(S=\sum_{j=1}^5\lambda_j\ge19003/1000\), \(\lambda_1=4-s^2\), and \(h=3/1000+3s^2\). We have \(\lambda_5\ge S-4\lambda_1\ge3+3/1000+4s^2>3\). The guarded implication forces \(\lambda_4<7957/2000=4-43/2000\). Hence \(\lambda_5\ge S-3\lambda_1-\lambda_4>3+h+43/2000\). This is the strict floor for every entry of the very same spectrum used in R154. It applies to every physical frame on the retained factor.

## Independent Rayleigh proof on tag902

Assume a unit actual bottom collision \(u\) lies in the closed tag902 coordinate cell. In one full SVD frame of \(A(u)\), let \(P=A(u)=\operatorname{diag}(p_1,p_2,\sqrt{1-r},\sqrt t,\sqrt t)\). Use R154's common-frame selector and completion on the rotated retained factor. They give one actual unit \(v\perp u\) with \(W=A(v)=H+K\), \(\operatorname{rank}K\le2\), and one contraction \(L\) giving the joint cap and
\[
 2H_{jk}=\sqrt{(1-p_j)(1+p_k)}L_{jk}+\sqrt{(1-p_k)(1+p_j)}L_{kj}.
\]
The transpose gives the other cap sign in the same frame. The completion applies also at saturated \(p_j=1\).

Write \(\Lambda=4-s^2\), \(k=2t-r\), \(D=2-p_1^2-p_2^2\), \(q=3+k-D=\|P\|_{\rm F}^2\), \(w^2=\|W\|_{\rm F}^2\) and \(C=\operatorname{tr}(PH)\). The actual covariance compression \(\Gamma=\left(\begin{smallmatrix}q&C\\ C&w^2\end{smallmatrix}\right)\) satisfies \(\Gamma\preceq\Lambda I\). The complement has dimension three and contributes at most \(3\Lambda\), giving \(q+w^2\ge7+h\). Therefore
\[
 0\le D\le k-h-s^2\le14877659/131072000<\min(t_{\rm lo},r_{\rm lo},1/2).
\]
This uses the inclusive score and the true upper compression directly, independent of R101. The value \(14877659/131072000\) is specific to tag902.

Use \(J=\{1,2\}\), \(i=3\), \(B_0=\{4,5\}\), \(E=\{3,4,5\}\), \(d=1-t\) and \(F=\sqrt{dr}-\sqrt{t(1-r)}-(r-t)\). In the weighted completion identity the coefficient before the directed squared norms of a pair with deficits \(d_j,d_k\) is \((\sqrt{d_jd_k}-p_jp_k)(1-\sqrt{d_jd_k}-p_jp_k)\). The second factor is nonnegative by Cauchy–Schwarz, and the first can be positive only when \(d_j+d_k>1\). The weak physical \(D\) bound gives \(d_j<t\) for \(j\in J\), so the only positive coefficients are the edges \(i,B_0\), each with coefficient \(F\). Their combined directed mass is at most two from the row and column contractions. With \(x_0=q+w^2-7-h\) and \(\ell=2-\|K\|_{\rm F}^2\), both nonnegative, this yields \(x_0+\ell\le F-h\). Here contractivity and \(\operatorname{rank}K\le2\) give the sign of \(\ell\). The closed coordinate guards give \(0<h<F<2\sqrt{dr}\) and \(F-h<2\), so \(K\) has rank exactly two and \(K^TK=(1-\ell/2)UU^T\) for an orthonormal two-frame \(U\).

Set \(a_L=L_{B_0i}\), \(b_L=L_{iB_0}^T\), \(m_0=1-(\|a_L\|^2+\|b_L\|^2)/2\) and \(m_b=F m_0+2\sqrt{dr}\|(a_L-b_L)/2\|^2\). Retaining the negative corrections on the \(J,i\) and \(J,B_0\) blocks in the same identity gives the parent127 completion budget
\[
 x_0+\ell+\mu_i V_i/2+\mu_B V_B/2+S_R+S_C\le F-h-m_b .
\]
The directed block masses \(V_i,V_B\), weighted row and column defects \(S_R,S_C\), and positive penalties \(\mu_i,\mu_B\) are those in the pinned parent127 proof. All terms on the left are nonnegative, as is \(m_b\). Thus \(f=m_b/(F-h)\in[0,1]\). The pinned parent127 geometric argument up to its trace bounds applies with \(D\)'s derived upper bound and a band upper endpoint \(u_D\) replacing the earlier shifted cap. Its consequences are \(|T_E|\ge\mathcal L\) and \(|T_J|^2\le VD\) for \(T_I=\operatorname{tr}(P_I H_{II})\). The argument bounds the rotated tail and mixed row and column terms using the single shared budget. It gets a positive singular lower bound \(g\) on \(H_{EE}\), and obtains the retained trace bound by averaging the two physical signs and projecting the skew two-plane onto \(E\). The exact coefficient signs and all positivity guards of those trace estimates are recomputed by the pinned geometry code on the new box and each new band. No covariance-minor readout is needed.

Take the coefficient unit vector \((8v+3\operatorname{sign}(C)u)/\sqrt{73}\) with \(\operatorname{sign}(0)=1\), and put \(a_0=3/8\), \(\beta_0=1-a_0^2\). Since \(C=T_E+T_J\), its Rayleigh quotient is bounded below by
\[
 \frac{7+h_{\rm lo}-\beta_0(3+k_{\rm hi})+
      2a_0\mathcal L+\beta_0D-2a_0\sqrt{VD}}{1+a_0^2}.
\]
On a closed band \([D_{\rm lo},D_{\rm hi}]\) the minimum of the last two terms is attained at \(D_*=\operatorname{clamp}(a_0^2V/\beta_0^2,D_{\rm lo},D_{\rm hi})\) by the quadratic in \(\sqrt D\). The replay uses eight equal closed pieces in each of \(D\) and \(f\), with exact rational endpoints. For each, it verifies a positive affine gap over \(4007/1000\), verifies the gap exceeds the radical by rational squaring, and independently evaluates the bound with an outward square root at scale \(10^{12}\). In 64 of 64 bands the Rayleigh bound exceeds \(4007/1000\), which exceeds \(\Lambda\le16768567/4194304\). The least directed lower bound is in \([4007439790911,4007439790912]/10^{12}\) at band \((0,7)\), with excess over the largest physical ceiling in \([9501873202,9501873203]/10^{12}\). This contradicts the true compression throughout the closed cell, including the upper face at \(r=6125/32768\).

## Scope

The result applies to every spectral leading-five factor of every qualifying Gram and every actual bottom collision of that factor. The general bottom-collision existence argument is inherited from R117. Exclusion of the closed tag902 cell uses the pointwise same-frame argument above. The landed report at \(\texttt{b6c6eb01b61e1af510e10544b5a3b89aadeb349f}\) contains tag902 as an empty-suffix residual leaf. The native transfer is one leaf of volume \(1/17592186044416\), giving 177812 excluded and 33879 residual on that predecessor. The global inclusive \(19003/1000\) threshold remains open. The new guarded existence proof and closed-cell geometry are classical with an exact arithmetic replay. R154's previously checked Lean bridge consumes the guard, while the R150 theorem continues to have its original local-estimate input.
