# Closed same-frame covariance exclusions for four R115 parents

Let \(B\) be an arbitrary-rank real symmetric positive semidefinite Gram on \(\mathbb R^5\otimes\mathbb R^5\). Assume \((a\otimes b)^TB(a\otimes b)\le\|a\|^2\|b\|^2\) for all real \(a,b\). Let \(S\) be the sum of the five largest raw eigenvalues, with multiplicities and zero padding, and assume \(S\ge19003/1000\).

For every spectral leading-five factor \(G\), allowing all choices at ties, and every unit \(u\) with \(\sigma_4(A(u))=\sigma_5(A(u))\) for \(A(z)=\operatorname{reshape}(G^T z)\), define
\[
 (s,t,r)=(\sqrt{4-\lambda_1},\,\sigma_5(A(u))^2,\,1-\sigma_3(A(u))^2).
\]
This triple lies outside the union of the four closed boxes below. The boxes include all faces, edges and vertices. Indices refer to the zero-based R115 parent array.

| Parent | \(s\) | \(t\) | \(r\) | R116 open leaves |
|---|---|---|---|---:|
| 5957 | \([51/1024,409/8192]\) | \([277/2048,555/4096]\) | \([675/4096,1351/8192]\) | 45 |
| 5961 | \([51/1024,409/8192]\) | \([555/4096,139/1024]\) | \([1351/8192,169/1024]\) | 7 |
| 6335 | \([409/8192,205/4096]\) | \([277/2048,555/4096]\) | \([675/4096,1351/8192]\) | 19 |
| 6336 | \([409/8192,205/4096]\) | \([277/2048,555/4096]\) | \([1351/8192,169/1024]\) | 45 |

The union of 5957 and 6335 is a single closed rectangular hull with \(s\in[51/1024,205/4096]\) and their common \(t,r\) intervals. One shared 2,304-band certificate covers that whole hull, including the internal face \(s=409/8192\).

## Physical reduction and inherited estimates

The R117 bottom-collision existence argument applies in the capped spectral pencil. Fix any such \(u\) and any full common left/right SVD alignment, which rotates the entire pencil. The R154 order-five skew selection gives a unit \(v\perp u\) with
\[
 P=A(u)=\operatorname{diag}(p_1,p_2,\sqrt{1-r},\sqrt t,\sqrt t),\qquad
 W=A(v)=H+K,\quad H^T=H,\quad K^T=-K,\quad\operatorname{rank}K\le2.
\]
The product cap for \((P,W)\) follows by Bessel since \(G^TG\preceq B\). Transposing gives the cap for \((P,H-K)\) in the same frame. The real PSD block completion gives one contraction \(L\) with
\[
 2H_{jk}=\sqrt{(1-p_j)(1+p_k)}L_{jk}+\sqrt{(1-p_k)(1+p_j)}L_{kj}.
\]
The supported block scaling from the R154 common-frame proof covers \(p_j=1\).

Write \(D=2-p_1^2-p_2^2\), \(k=2t-r\), \(h=3/1000+3s^2\), \(\Lambda=4-s^2\), \(q=3+k-D\), \(w_2=\|W\|_F^2\), \(C=\operatorname{tr}(PH)\), and \(x=q+w_2-7-h\). The matrix \(\Gamma=\left(\begin{smallmatrix}q&C\\C&w_2\end{smallmatrix}\right)\) compresses \(GG^T\) to the orthonormal pair \((u,v)\). The complementary three directions contribute at most \(3\Lambda\), so \(x\ge0\). The R101 implication, supplied on this same spectrum by R155, is
\[
 \lambda_4\ge7957/2000\ \Longrightarrow\ \lambda_5\le5128/1721<3.
\]
Since \(\lambda_5\ge S-4\Lambda>3\), it follows that \(\lambda_4<7957/2000\), hence \(\lambda_5\ge S-3\Lambda-\lambda_4>3+h+43/2000\). Therefore
\[
 (3+h+43/2000)I\prec\Gamma\preceq\Lambda I .
\]
The R101 supplier can use auxiliary directions. Its consequence is on eigenvalues of the unchanged coefficient covariance and each local calculation below uses the actual pair in the common frame.

For \(E=\{3,4,5\}\), \(J=\{1,2\}\), \(T_I=\operatorname{tr}(P_IH_{II})\), set
\[
 d=1-t,\quad F=\sqrt{dr}-\sqrt{t(1-r)}-(r-t),\quad
 \epsilon=F-h.
\]
With \(a_L=L_{\{4,5\},3}\), \(b_L=L_{3,\{4,5\}}^T\), let
\[
 m_b=F(1-(\|a_L\|^2+\|b_L\|^2)/2)+2\sqrt{dr}\|(a_L-b_L)/2\|^2,\quad R=\epsilon-m_b .
\]
The inherited parent127 completion identity gives
\(x+\ell+\mu_i V_i/2+\mu_B V_B/2+S_R+S_C\le R\),
where \(\ell=2-\|K\|_F^2\), \(V_i,V_B\) are the squared masses in the directed \(J\) couplings, and \(S_R,S_C\) are the weighted contraction defects. The positive weights and the deficit checks below give nonnegative budget terms. The guards \(0<h<F<2\sqrt{dr}\) and \(\epsilon<2\) imply \(f=m_b/\epsilon\in[0,1]\) and \(\ell<2\). The latter forces rank two for \(K\).

The parent127 trace estimates, with the directed bounds of the parent129 kernel, give
\[
 |T_E|\ge L_{\rm band},\qquad
 |T_J|^2\le D(R-x)(1+(1+G_{\rm band})/g_{\rm band}^2).
\]
Here \(g_{\rm band}>0\) is a singular floor for \(H_{EE}\), and \(G_{\rm band}\) bounds the coefficient in the \(H_{EJ}\) budget. These estimates concern the same \(L,P,W\). In every new box the replay checks the coordinate order, the two derivative guards for \(F\), the strict bounds on \(F,h,\epsilon\), and the coefficient signs and positive floors on all deficit and cost bands. The derivative guards allow \(F\)'s lower and upper corners to be taken respectively at \((t_{\rm hi},r_{\rm lo})\) and \((t_{\rm lo},r_{\rm hi})\). The condition \(t<r<1/2\) also gives \(\sqrt{r(1-r)}-\sqrt{t(1-t)}\ge0\) in the trace floor.

## Transferable bound on the common covariance

Use \(\delta=1/400\), \(\theta=1/2000\) and
\[
 \gamma_+=\Lambda+\delta,\qquad
 \gamma_-=3+h+s^2-\delta+\theta,\qquad
 A_0=1-k-s^2+\delta,\quad B_0=k-h-s^2+\delta.
\]
The checked \(s^2+\theta<43/2000\) shows that even the physical interval expanded outward by \(\delta\) on each side is contained in \([\gamma_-,\gamma_+]\). Assume both tested diagonal bounds for \(q,w_2\). Since \(q\ge\gamma_-\), the deficit satisfies \(0\le D\le B_0-\theta\le\widehat B-\theta<\min(t,r,1/2)\). Here \(\widehat B\) and \(\widehat A\) are the coordinatewise rational upper bounds on \(B_0,A_0\) from the kernel. The two diagonal products in the PSD determinants are
\[
 d_-=(B_0-\theta-D)(A_0-\theta+D+x),\qquad
 d_+=(A_0+D)(B_0-D-x).
\]
Then \(d_--d_+=(\gamma_+-\gamma_-)(x-\theta)\), as \(q+w_2=7+h+x\). If both PSD bounds hold, \(C^2\le\min(d_-,d_+)\).

Use 12 equal closed bands for \(D\) on \([0,\widehat B-\theta]\) and 12 for \(f\) on \([0,1]\). For each pair of bands, let \(\widehat R=(1-f_{\rm lo})\epsilon_{\rm hi}\). The inherited budget gives \(0\le x\le R\le\widehat R\), covered by 16 equal closed bands. On one such band set
\[
 \begin{aligned}
 U_-&=(\widehat B-\theta-D_{\rm lo})(\widehat A-\theta+D_{\rm hi}+x_{\rm hi}),\\
 U_+&=(\widehat A+D_{\rm hi})(\widehat B-D_{\rm lo}-x_{\rm lo}),\\
 V_J&=D_{\rm hi}(\widehat R-x_{\rm lo})(1+(1+G_{\rm band})/g_{\rm band}^2).
 \end{aligned}
\]
Nonnegative diagonal deficits justify bounding each factor above. Thus \(U_\pm\ge d_\pm\) and \(V_J\ge|T_J|^2\). In these inequalities \(x\) is charged to the very same budget in which it fixes the two determinant factors. The checker establishes
\[
 L_{\rm band}-\sqrt{\min(U_-,U_+)}-\sqrt{V_J}>3/500
\]
on every band, using both directed rational square-root bounds and an independent rational squaring comparison. For the latter, with \(Y=L_{\rm band}-3/500\), \(U=\min(U_-,U_+)\), it checks \(Y>0\), \(Y^2-U-V_J>0\) and \((Y^2-U-V_J)^2>4UV_J\).

As \(C=T_E+T_J\), the triangle inequality gives \(|C|>\sqrt{\min(U_-,U_+)}+3/500\). Consequently, with both tested diagonals in range, at least one actual determinant \(d_\pm-C^2\) is strictly below \(-9/250000\). This contradicts the physical compression. More generally the simultaneous tested interval fails, with a strict extremal eigenvalue outside it. This proves the exclusion and the stated outward spectral tolerance in every common frame.

| Hull | Least directed trace gap in ticks of \(10^{-12}\) | Lower / upper controlling bands |
|---|---|---|
| 5957 | \([6274735925,6274735926]\) | 1620 / 684 |
| 5961 | \([7679099194,7679099195]\) | 1644 / 660 |
| 6335 | \([7294078848,7294078849]\) | 1644 / 660 |
| 6336 | \([6454959373,6454959374]\) | 1620 / 684 |
| 5957 union 6335 | \([6274735925,6274735926]\) | 1620 / 684 |

The wide hull has the same band stream as 5957 because its wider \(s\) interval changes only the upper endpoint. The relevant coordinate, trace and determinant enclosures use the common lower \(s\) endpoint and the common \(t,r\) intervals. The wider upper endpoint was checked separately in the spectral and strict coordinate guards. The \(13/2000\) margin control first fails the directed bound on parent 5957 at band \((0,11,0)\) with the tick interval in the table. This is a witness about the directed enclosure at the stronger target.

## Canonical residual membership

The replay examines all face and edge neighbors of 5958 having its side lengths. Exactly six R115 parents meet this criterion. Parents 5960 and 6337 have four closed R116 projector-support tiles each and zero open leaves. Each selected parent's complete prefix tree is decoded using canonical R116 splits. The checker verifies closed coverage, disjoint interiors, and equality of the open endpoints to the corresponding ordered canonical residual rows, with each row matched byte for byte to the original projection. The four new hulls have positive coordinate separation from the previously removed tag 902 and 903 cells, parent143's six leaves, the closed357 group, and each of the four later single-tag exclusions. The 116 selected tags are distinct with disjoint interiors. Shared faces with neighboring parents are included in the proof.

Keeping parent 5958 outside the subtraction, the matched post-902/903 and parent143 predecessor has 33,872 residual rows. Ordered subtraction of these 116 gives 33,756 residual and 177,935 excluded. The removed coordinate volume is \(29/4398046511104\), and the remaining volume is \(8439/4398046511104\). The current result proposes that subtraction. The global inclusive threshold remains open.

The exact report contains the box coordinates, canonical R116 addresses, row and stream digests, worst bands and source pins. The proof uses the classical R117/R154 common-frame reduction, the R155 guarded floor, and the pinned parent127/129 geometry. All new verification is rational arithmetic and read-only evidence matching. Book and Lean verification are reserved for GitHub CI.
