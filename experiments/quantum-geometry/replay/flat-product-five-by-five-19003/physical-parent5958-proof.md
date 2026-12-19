# Closed R115 parent 5958

Let \(B\) be a real symmetric PSD Gram matrix of arbitrary rank on
\(\mathbb R^5\otimes\mathbb R^5\), with
\(\langle a\otimes b,B(a\otimes b)\rangle\le \|a\|^2\|b\|^2\) on all real
products. Assume the inclusive sum \(S\) of its five largest raw eigenvalues,
with multiplicities and zero padding, is at least \(19003/1000\).
Take any spectral leading-five factor, allowing every choice at ties, and
any actual unit bottom collision in its matrix pencil. Its triple
\((s,t,r)=(\sqrt{4-\lambda_1},\sigma_5^2,1-\sigma_3^2)\) avoids the whole box
\[
[51/1024,409/8192]\times[277/2048,555/4096]\times[1351/8192,169/1024].
\]
All faces of the box are included. R117 supplies collision existence.
The global inclusive threshold remains open.

## Common frame and physical compression

The spectral factor \(G\) has \(G^TG\preceq B\) and
\(GG^T=\operatorname{diag}(\lambda_1,\ldots,\lambda_5)\). Use the full
left and right SVD alignment and order-five skew selection from
[the tag903 proof](physical-tag903-proof.md). With \(u\) the collision
direction, there is an actual perpendicular unit \(v\) such that
\[
P=A(u)=\operatorname{diag}(p_1,p_2,\sqrt{1-r},\sqrt t,\sqrt t),
\quad W=A(v)=H+K,\quad H=H^T,\quad K=-K^T,\quad \operatorname{rank}K\le2 .
\]
Here \(1\ge p_1\ge p_2\ge\sqrt{1-r}\). Bessel's inequality and transposition
give the joint product cap for \(P,H+K\) and for \(P,H-K\). The same
PSD block completion of \(I\pm P\) supplies one contraction \(L\) for the
[weighted budget and trace estimates](upper-frobenius-parent127-proof.md),
including the case of a saturated diagonal entry.

Put \(\Lambda=4-s^2,\ h=3/1000+3s^2,\ k=2t-r,\ D=2-p_1^2-p_2^2\).
Write \(q=\|P\|_F^2=3+k-D,\ w=\|W\|_F^2,\ C=\langle P,W\rangle_F\).
Then \(\Gamma=\left(\begin{smallmatrix}q&C\\C&w\end{smallmatrix}\right)\)
is the compression of \(GG^T\) to \(u,v\). The three perpendicular directions
each contribute at most \(\Lambda\), so \(x=q+w-7-h\ge0\).
The [R101 floor used by tag902](physical-tag902-proof.md) gives
\(\lambda_4\ge7957/2000\Rightarrow\lambda_5\le5128/1721<3\) on this same
ordered spectrum. The score gives \(\lambda_5\ge S-4\Lambda>3\).
Thus \(\lambda_4<4-43/2000\) and
\(\lambda_5\ge S-3\Lambda-\lambda_4>3+h+43/2000\).
In particular \(\mu I\prec\Gamma\preceq\Lambda I\) with
\(\mu=3+h+43/2000\).

## Uniform joint determinant contradiction

Set \(\delta=1/400,\ \theta=1/2000\), and put
\(\gamma_+=\Lambda+\delta,\ \gamma_-=3+h+s^2-\delta+\theta\).
The checked inequality \(43/2000>s^2+\theta\) makes the tested covariance
interval include \([\mu-\delta,\Lambda+\delta]\). Assume
\(\gamma_- I\preceq\Gamma\preceq\gamma_+ I\). With
\(A=1-k-s^2+\delta,\ B_0=k-h-s^2+\delta\), the lower diagonal gives
\(0\le D\le B_0-\theta\). The computed upper bound on this deficit is
strictly below \(\min(t,r,1/2)\) throughout the hull. The two determinants
give
\[
C^2\le\min(d_-,d_+),\qquad
d_-=(B_0-\theta-D)(A-\theta+D+x),\qquad
d_+=(A+D)(B_0-D-x).
\]
Their difference is \((\gamma_+-\gamma_-)(x-\theta)\), with the same
\(x\) at both ends of the interval.

In the inherited completion budget, \(F=\sqrt{(1-t)r}-\sqrt{t(1-r)}-(r-t)\)
and \(f=m_b/(F-h)\) for the bottom mismatch \(m_b\) defined in the
parent127 proof. The checked coordinate guards yield \(0\le f\le1\)
and \(0\le x\le R=(1-f)(F-h)\). The nonnegative budget terms give the
rank-two skew case and the inherited trace estimates
\[
|T_E|\ge L,\qquad |T_J|^2\le D(R-x)\bigl(1+(1+G_0)/g^2\bigr),
\qquad C=T_E+T_J .
\]
Here \(E=\{3,4,5\}\), \(J=\{1,2\}\),
\(T_I=\operatorname{tr}(P_I H_{II})\), and \(L,G_0,g\) are the valid
directed band bounds from the pinned parent129 kernel, with \(L,g>0\).
The same \(x\) debits the leading trace estimate.

The exact replay encloses \(D\) and \(f\) with 12 closed intervals each.
On each pair it bounds \(R\) above by
\(\widehat R=(1-f_l)(F-h)_{\mathrm{hi}}\) and covers
\([0,\widehat R]\) with 16 closed \(x\) intervals. If
\(\widehat A,\widehat B\) are the outward coordinate bounds on \(A,B_0\),
the two upper bounds on determinant caps are
\[
(\widehat B-\theta-D_l)(\widehat A-\theta+D_h+x_h),
\qquad
(\widehat A+D_h)(\widehat B-D_l-x_l).
\]
Use their minimum \(U\) and the trace cap squared
\(V=D_h(\widehat R-x_l)(1+(1+G_0)/g^2)\) on the same interval.
The 2,304 exact checks prove
\(L-\sqrt U-\sqrt V>1/200\), both by outward square-root rounding and
by the rational test \(Z=(L-1/200)^2-U-V>0,\ Z^2>4UV\), with
\(L-1/200>0\). The minimum outward margin lies in
\([5437838377,5437838378]/10^{12}\). The resulting bound on \(|T_E|\)
contradicts its inherited lower bound. If both diagonal caps hold, then
\(|C|>\sqrt{\min(d_-,d_+)}+1/200\), so at least one determinant of the
shifted matrices is below \(-1/40000\). This proves the exclusion even
with the outward spectral tolerance above.

## Native partition transfer

R156 slot 0 supplies the native tag903 → parent143 route. R156 slot 1
supplies the general tag902 stage after the authenticated tag34466 chain.
The composed route appends tag902 to the slot-0 output. All 63 live
parent5958 rows match the original projection by tag, endpoints, ordinal,
bytes and R116 address. The remaining depth-six leaf at address 011011
already belongs to an exclusion group. The 64 leaves have disjoint
interiors, sum to the parent volume and tile the closed parent.

The adapter removes the 63 chosen entries from the live ordered stream
by stable filtering and appends one exclusion pass. It checks the strict
closed coordinate separation from the earlier named transfers, disjoint
interiors against the other leaves, and equality of the complete endpoint
set before and after transfer. The immutable counts are therefore
\(177819+63=177882\) excluded and \(33872-63=33809\) remaining. The first
survivor is tag 562 with empty suffix. The coordinate volume moved is
\(63/17592186044416\), and the remaining coordinate volume is
\(33809/17592186044416\). The exact expectations also pin the selected,
remaining, excluded and labelled-partition digests.
