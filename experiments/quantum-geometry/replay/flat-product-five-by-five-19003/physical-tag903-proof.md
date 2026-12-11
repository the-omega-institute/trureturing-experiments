# Closed tag 903 from the physical leading-five pencil

Let \(B\) be a real symmetric PSD Gram on \(\mathbb R^5\otimes\mathbb R^5\),
of arbitrary rank, with
\((x\otimes y)^T B(x\otimes y)\le \|x\|^2\|y\|^2\) for all real \(x,y\).
Let \(S\) sum the five largest raw eigenvalues with multiplicity and
zero padding. Suppose \(S\ge19003/1000\). Every spectral leading-five
factor has a unit bottom singular-value collision, and every such
collision avoids the entire closed tag 903 cell:
\[
 [93/2048,1489/32768]\times[319/2048,2553/16384]
 \times[6125/32768,3063/16384].
\]

## Select the physical pair

Choose any spectral leading-five factor \(G\) with rows
\(\sqrt{\lambda_j}\) times orthonormal eigenvectors, allowing any
spectral choice at a tie. Put \(A(z)=\operatorname{reshape}(G^T z)\).
Then \(G^TG\preceq B\), and \(GG^T=M=\operatorname{diag}(\lambda_1,\dots,\lambda_5)\).
For an orthonormal coefficient pair the sum of its two squared product
evaluations is at most the sum from all five directions, by Bessel's
inequality. Thus it obeys the unit joint product cap. The inherited
super-19 estimate gives \(\lambda_1<4\).

The R117 reduction yields a collision in every such pencil. If
\(\sigma_4>\sigma_5\) in all directions, the leading four right and left
singular bundles over \(\mathbb{RP}^4\) satisfy
\(E_L\simeq E_R\otimes L_{\rm taut}\) via \(A\). If a complementary
line has \(w_1=\alpha b\), with \(b=w_1(L_{\rm taut})\) and
\(\alpha\in\{0,1\}\), then its four-plane has total class
\((1+\alpha b)^{-1}\). Twisting rank four by \(L_{\rm taut}\) keeps
\(w_1\) and gives \(w_2=(\alpha+3\alpha+6)b^2=0\) over \(\mathbb F_2\).
This forces both complementary lines to have \(\alpha=0\). Twisting a
four-plane with all positive-degree classes zero gives \(w_4=b^4\ne0\),
contradicting the left singular bundle's classes.

Fix any unit bottom collision \(u\) and any common full SVD alignment.
Write \(s=\sqrt{4-\lambda_1}\), \(t=\sigma_5(A(u))^2\),
\(r=1-\sigma_3(A(u))^2\). In this frame the real order-five skew
selection theorem on the four-dimensional coefficient space
\(u^\perp\) supplies a unit \(v\perp u\) with skew rank at most two.
Apply the common alignment to the entire pencil. In that frame
\(P=A(u)=\operatorname{diag}(p_1,p_2,\sqrt{1-r},\sqrt t,\sqrt t)\) and
\(W=A(v)=H+K\), with \(H\) symmetric and \(K\) skew. Exchanging the
product arguments gives the second cap sign \(H-K\).

Write \(D=2-p_1^2-p_2^2\), \(k=2t-r\),
\(h=3/1000+3s^2\), \(\Lambda=\lambda_1=4-s^2\),
\(q=3+k-D\), \(w_2=\|W\|_F^2\), and \(C=\operatorname{tr}(PH)\).
The Frobenius covariance \(\Gamma=\bigl(\begin{smallmatrix}q&C\\C&w_2\end{smallmatrix}\bigr)\)
is the compression of \(M\) to the same orthonormal pair. The other
three diagonal entries in a completed coefficient basis sum to at
most \(3\Lambda\). Therefore
\[
 x=q+w_2-7-h\ge0,\qquad \Gamma\preceq \Lambda I,\qquad
 0\le D\le k-h-s^2\le14873659/131072000 .
\]
The deficit bound follows by using \(w_2\le\Lambda\) in the trace
inequality. On the closed cell it is strictly below \(\min(t,r,1/2)\).

## Common completion and geometric bounds

The two-slice cap with equal product arguments implies
\(I-P+2\nu H+\nu^2(I+P)\succeq0\) for every real \(\nu\). The inherited
real PSD block completion has diagonal blocks \(I-P,I+P\) and cross
block \(Z\) with \(Z+Z^T=2H\). Rows of \(Z\) on \(\ker(I-P)\) vanish by
block positivity. Scaling by the inverse square roots on the
supports and adjoining the missing identity projection gives one
contraction \(L=(I-P)^{\dagger/2}Z(I+P)^{-1/2}\).
Both \(I-LL^T\) and \(I-L^TL\) are PSD. The same \(L\) supplies the
entrywise completion of \(H\) including \(p_j=1\).

With \(d_j=1-p_j^2\), \(d=1-t\), \(i=3\), \(J=\{1,2\}\) and
\(B_0=\{4,5\}\), the positive terms in the weighted completion come
from the \(i,B_0\) edges. A positive correction needs distinct
deficits of sum greater than one. The two leading deficits are below
\(t\), \(t<r<d\), and the repeated deficits have zero internal
correction. The edge coefficient is
\(F=\sqrt{dr}-\sqrt{t(1-r)}-(r-t)\). Put
\(a=L_{B_0i}\), \(b=L_{iB_0}^T\),
\(m_b=F(1-(\|a\|^2+\|b\|^2)/2)+2\sqrt{dr}\|(a-b)/2\|^2\),
\(\epsilon=F-h\) and \(\ell=2-\|K\|_F^2\).
Since \(K\) is contractive and has rank at most two, \(\ell\ge0\).
Collecting the positive edges in the completion identity gives
\[
 x+\ell+\mu_i V_i/2+\mu_B V_B/2+S_R+S_C
 \le \epsilon-m_b .
\]
Here \(V_i,V_B\) are the respective squared sums of the two directed
blocks from \(J\), and \(S_R,S_C\) are the weighted contraction
defects. The proof of the inequality expands each completion edge
with coefficient
\((\sqrt{d_jd_k}-p_jp_k)(1-\sqrt{d_jd_k}-p_jp_k)\) and the nonpositive
squared skew term. The two positive band constants \(\mu_i,\mu_B\)
bound the negative coefficients on the blocks from \(J\).
The checked guards give \(0<h<F<2\sqrt{dr}\), so \(\ell<2\) and
\(K^TK=(1-\ell/2)UU^T\) for an orthonormal two-frame \(U\).
Contraction gives \(m_b\ge0\), hence \(f=m_b/\epsilon\in[0,1]\).
The parent127 estimates use this same \(L,U\), both cap signs and the
displayed budget to give \(|T_E|\ge\mathrm{floor}\) and
\(|T_J|^2\le DV\), where \(T_I=\operatorname{tr}(P_IH_{II})\),
\(E=\{3,4,5\}\), and \(C=T_E+T_J\).
See the [common geometry proof](upper-frobenius-parent127-proof.md).

## Two covariance premises and their arithmetic

Set \(c_0=43/2000\). The R101 cutoff on the same five-parameter
contractive pencil gives \(\lambda_5\le5128/1721<3\) if
\(\lambda_4\ge7957/2000\). Ordering and the inclusive trace bound give
\(\lambda_5\ge S-4\Lambda>3\), so \(\lambda_4<4-c_0\) and
\(\lambda_5\ge S-3\Lambda-\lambda_4>3+h+c_0\).
Compressing gives \(\Gamma\succ(3+h+c_0)I\), hence
\(0\le D<Q_0=k-h-c_0\) and
\(C^2<(Q_0-D)(1-k-c_0+D+x)\). With \(x\le\epsilon\), the rational
enclosures \(A=875482666696757/1024000000000000\) and
\(B=49303569/524288000\) yield \(C^2\le(B-D)(A+D)\).
Adding the bound on \(T_J\) and applying Cauchy–Schwarz gives
\(|T_E|^2\le B(A+D_{\rm hi}+V)\) on a band.
Four closed bands give minimum squared margin
\([8752146716,8752146717]/10^{12}\).

The same pair satisfies \(\Gamma\preceq(\Lambda+1/125)I\).
The shifted diagonal entries and \(x\ge0\) give
\(C^2\le(A+D)(B-D)\) with
\(A=462089179/524288000\) and \(B=3184447/26214400\).
Combining with the \(T_J\) estimate by weighted Young gives
\[
 |T_E|^2\le \gamma(AB-D^2)+\beta D,\qquad
 \gamma=1+\eta,\quad \beta=(1+1/\eta)V-\gamma(A-B).
\]
The checker chooses \(\eta>0\) by an outward radical at the
deficit-band midpoint and maximizes the concave quadratic at the
clamped vertex. The 256 closed bands give minimum directed trace
margin \([1950433102,1950433103]/10^{12}\).
The two premises hold simultaneously for the same pair and budget.
Each branch separately gives a strict contradiction on its closed
bands.

## Independent check at the actual covariance ceiling

R154 also uses \(D\le k-h-s^2\) and tests the unit direction
\((8v+3\operatorname{sign}(C)u)/\sqrt{73}\), taking
\(\operatorname{sign}(0)=1\). Put \(a=3/8\), \(\beta=1-a^2\).
Its Rayleigh value is bounded below by
\[
 \frac{7+h_{\rm lo}-\beta(3+k_{\rm hi})+2a\,\mathrm{floor}
       +\beta D-2a\sqrt{VD}}{1+a^2}.
\]
In each of 64 closed bands the minimum occurs at the clamp of
\(a^2V/\beta^2\), by the quadratic in \(\sqrt D\).
The checker rounds the radical upward and checks the squared gap
exactly. The least directed bound exceeds \(4007/1000\) by
\([308898671,308898672]/10^{12}\), and exceeds the maximum actual
\(\Lambda=16768567/4194304\) on this cell by
\([9370980962,9370980963]/10^{12}\). This contradicts
\(\Gamma\preceq\Lambda I\) using the common geometric budget directly.

All three arithmetic domains are closed, with \(D=0\) and both
endpoints of \(f\) included. The entire shared tag 902 face
\(r=6125/32768\) lies in the tag 903 box and satisfies the same
strict exclusions. Tag 903 is the R115 parent 241, R116 address
000100 open leaf. The transfer is the single row \((903,"")\) of
coordinate volume \(1/17592186044416\). Tag 902 remains a separate
closed residual row. The classification applies in R117's actual
collision coordinates, and the global inclusive threshold remains open.
