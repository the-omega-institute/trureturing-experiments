# Sharp anisotropic fluid-rest Gram compatibility

The local radiation-rest Hessian calculation in [experiment #2419](https://github.com/the-omega-institute/trureturing-experiments/pull/2419) reduces the second-order compatibility problem to

\[
 A^{\mathsf T}A=G,\qquad A-A^{\mathsf T}=S,
\]

where \(G\) is real symmetric and \(S\) is skew-symmetric. Here we solve this algebraic problem when the skew matrix is supported on a Gram spectral plane and, with an additional rotation argument, for arbitrary skew matrices in dimension three. These are local Hessian compatibility results for the classical constraint. Global differentiability, time evolution and quantization require further arguments.

## Spectral-plane criterion in any dimension

Necessarily \(G\succeq0\). Diagonalize it orthogonally as \(G=\operatorname{diag}(s_1^2,\ldots,s_n^2)\), with \(s_i\ge0\). Suppose \(S_{21}=k, S_{12}=-k\), and all other entries vanish. Then a solution exists exactly when

\[
 |k|\le s_1+s_2 .
\]

Indeed \(|A_{21}-A_{12}|\le\|Ae_1\|+\|Ae_2\|=s_1+s_2\). If the sum is positive, choose \(u=k/(s_1+s_2)\) and \(v=\sqrt{1-u^2}\). Use the block

\[
 A_{\{1,2\}}=\begin{pmatrix}s_1v&-s_2u\\ s_1u&s_2v\end{pmatrix},
\]

and the diagonal block \(\operatorname{diag}(s_3,\ldots,s_n)\) on the complement. The columns have the prescribed Gram matrix, and the skew entry is \(k\). If \(s_1+s_2=0\), the required \(k=0\) is realized by the zero block. This proves the full criterion for two dimensions, including the singular Gram matrix, because every skew matrix has this form in an orthonormal eigenbasis.

For \(s_1=3,s_2=1,k=5\) the coarse norm bound \(|k|\le2\sqrt{\lambda_{\max}(G)}=6\) passes while the sharp bound fails at 4. This is an algebraic witness and need not arise from separate prescribed ADM jets. The two-column equivalence is being formalized in [trureturing #42395](https://github.com/the-omega-institute/trureturing/issues/42395).

## Every directional constraint in three dimensions

For any dimension, put \(D=\sqrt{G}\). Gram equality is equivalent to \(A=OD\) for some orthogonal matrix \(O\), by extending the isometry between the column spaces of \(D\) and \(A\). Given orthonormal vectors \(u,v\), the matrix of rank at most two \(M=(uv^{\mathsf T}-vu^{\mathsf T})D\) satisfies

\[
 u^{\mathsf T}Sv=\langle M,O\rangle_F.
\]

The maximum absolute inner product over orthogonal \(O\) is the sum of the two singular values of \(M\), by a singular value decomposition. The squares of these two singular values (including zeros) are the eigenvalues of the compression \(G_P=(u,v)^{\mathsf T}G(u,v)\). Consequently

\[
 |u^{\mathsf T}Sv|\le\operatorname{tr}\sqrt{G_P}
 =\sqrt{\operatorname{tr}G_P+2\sqrt{\det G_P}}.
\]

This is sharp for each plane individually. In dimension three, write \(S=[w]_\times\), where \([w]_\times x=w\times x\). Gram compatibility is equivalent to the following family of inequalities for every unit \(n\in\mathbb S^2\):

\[
 |n\cdot w|\le h_G(n),\qquad
 h_G(n)=\sqrt{\operatorname{tr}G-n^{\mathsf T}Gn+2\sqrt{n^{\mathsf T}\operatorname{cof}(G)n}}.
\]

For necessity, choose an oriented orthonormal basis of \(n^\perp\) and use the preceding bound. The cofactor identity follows by a change to an orthonormal basis ending in \(n\). The last principal minor equals the determinant of the compression. Both terms make sense for singular positive semidefinite \(G\).

### Sufficiency proof

First take \(D>0\). Let \(F_D:\mathrm{SO}(3)\to\mathbb R^3\) be the axial vector of \(OD-DO^{\mathsf T}\), and set \(K=\operatorname{conv}F_D(\mathrm{SO}(3))\). This convex hull is compact and full dimensional. For every unit \(n\),

\[
 n\cdot F_D(O)=\langle [n]_\times D,O\rangle_F.
\]

The rank-two matrix \([n]_\times D=U\operatorname{diag}(\sigma_1,\sigma_2,0)V^{\mathsf T}\) has \(\sigma_1,\sigma_2>0\). To maximize \(\sigma_1W_{11}+\sigma_2W_{22}\), where \(W=U^{\mathsf T}OV\), one needs \(W_{11}=W_{22}=1\). Orthogonality forces \(W=\operatorname{diag}(1,1,\det(UV^{\mathsf T}))\), which has the prescribed orientation. This gives a unique maximizing rotation \(O_D(n)\), with value \(h_G(n)\). Uniqueness and compactness give continuity in both \(D>0\) and \(n\). The support function is even and strictly positive, so separation of compact convex sets implies that \(K\) is precisely the intersection of the stated slabs and contains a ball about the origin.

Every boundary point is attained by a rotation because it has a supporting normal and the corresponding support face is a singleton. Suppose an interior point \(w_*\) is omitted from the rotation image. The map

\[
 n\longmapsto\frac{F_D(O_D(n))-w_*}{\|F_D(O_D(n))-w_*\|}
\]

has strictly positive inner product with \(n\), so straight-line normalization gives a homotopy to the identity of \(\mathbb S^2\). It would have degree one.

However, continuously deform the positive definite square root \(D\) to \(I\) inside \(O_D(n)\), keeping the outer map \(F_D\) fixed. At \(I\), the maximizing rotation is the positive quarter-turn about \(n\): it acts as \([n]_\times\) on \(n^\perp\) and fixes \(n\). Shrink this angle continuously to zero. The resulting family contracts \(O_D(n)\) to the identity rotation. As the omitted point never occurs in \(F_D\), the same normalization makes a homotopy of the displayed spherical map to a constant. Its degree would be zero, a contradiction. Thus all of \(K\) is attained.

For singular \(D\succeq0\), the support calculation for rotation matrices still holds, as the determinant can be adjusted in a zero singular direction. If \(w_*\) satisfies the slabs, it belongs to the convex hull of the singular rotation image by separation. Write it as a finite convex combination of rotation images. Reuse the rotations and weights for \(D_\epsilon=D+\epsilon I\), giving vectors \(w_\epsilon\to w_*\). The positive definite result realizes each \(w_\epsilon\) by a rotation. Compactness gives a convergent subsequence, which realizes \(w_*\) at \(D\). This completes the proof.

The degree argument is specific to the three-dimensional skew-coordinate space. For general dimension, all skew test matrices yield the sharp support inequalities \(\frac12|\langle T,S\rangle_F|\le\|TD\|_*\) for \(T^{\mathsf T}=-T\), with \(\|\cdot\|_*\) the nuclear norm. They characterize the convex hull of the orthogonal image. The full feasibility problem in higher dimension is not established here.

## Exact counterexample and replay

Take \(G=\operatorname{diag}(1,4,9)\) and \(w=(1,3,5/2)\). All three coordinate-plane tests hold strictly, respectively \(1<5\), \(3<4\), and \(5/2<3\). The coarse operator bound \(\|S\|_{\mathrm{op}}=\|w\|<6\) also holds. Nevertheless, the homogeneous version of the directional inequality for the nonunit normal \(m=(0,1,1)\) gives

\[
 (m\cdot w)^2=121/4>15+2\sqrt{26}=\|m\|^2 h_G(m/\|m\|)^2 .
\]

The strict inequality follows from \((121/4-15)^2>104\) and \(121/4-15>0\). This proves infeasibility despite all coordinate checks.

Run:

```sh
python3 ch39-radiation-anisotropic-gram.py
```

The standard-library exact checks cover the rational block construction and degeneracies, strict witnesses, and a rational rotation/conjugation. Optional NumPy checks exercise arbitrary rotations and the directional maximum on positive definite and singular Gram matrices. Numerical fixtures check identities and support bounds. The sufficiency argument above is a written proof.
