# A finite quaternion semidefinite formulation of the rest Hessian condition

The local radiation-rest condition is \(A^{\mathsf T}A=G\), \(A-A^{\mathsf T}=S\), in dimension three. The [anisotropic Gram result](https://github.com/the-omega-institute/trureturing-experiments/pull/2423) proves that the attainable set of axial vectors of \(OD-DO^{\mathsf T}\), \(O\in\mathrm{SO}(3)\), is compact and convex for every \(D=\sqrt G\succeq0\). The support function of this rotation image is even, so the image is centrally symmetric. An orthogonal factor of determinant minus one has an axial vector opposite to that of its negation, a rotation, and is therefore already covered by the rotation image. This experiment gives an equivalent finite semidefinite feasibility problem and an exact rational certificate of infeasibility for the [actual periodic ADM fixture](https://github.com/the-omega-institute/trureturing-experiments/pull/2425).

## Quaternion coefficients

Choose a positively oriented spectral basis, so \(D=\operatorname{diag}(d_1,d_2,d_3)\), \(d_i\ge0\), and write \(S=[w]_\times\) where \(w\times x=[w]_\times x\). For a unit quaternion \(q=(q_0,q_1,q_2,q_3)\) let \(v=(q_1,q_2,q_3)\). The associated rotation is

\[
 O(q)=(q_0^2-|v|^2)I+2vv^{\mathsf T}+2q_0[v]_\times .
\]

For cyclic \((i,j,k)=(1,2,3),(2,3,1),(3,1,2)\), the axial vector of \(O(q)D-DO(q)^{\mathsf T}\) has component

\[
 F_i(q)=2(d_j+d_k)q_0q_i+2(d_j-d_k)q_jq_k .
\]

Set the symmetric real \(4\times4\) matrix \(M_i\) to have entries

\[
 (M_i)_{0i}=(M_i)_{i0}=d_j+d_k,\qquad
 (M_i)_{jk}=(M_i)_{kj}=d_j-d_k,
\]

and all other entries zero. Then \(F_i(q)=q^{\mathsf T}M_iq\). Existence of the real Gram matrix factor with required skew is equivalent to existence of a real symmetric \(4\times4\) matrix satisfying

\[
 X\succeq0,\qquad\operatorname{tr}X=1,\qquad
 \operatorname{tr}(M_iX)=w_i\quad(i=1,2,3).
\]

Indeed a quaternion gives \(X=qq^{\mathsf T}\). Conversely, by the spectral decomposition any feasible \(X\) is a convex combination of unit-quaternion projectors, so its image is a convex combination of attainable rotation images. The three-dimensional convexity result makes this image attainable by a single rotation. This argument includes all singular Gram matrices. A different orthogonal basis can always be made positively oriented by changing one eigenvector sign.

## Exact rational dual separator

In the periodic ADM example the matrices are represented by

\[
 d=(1/4,1/12,1/6),\qquad w=(0,-5/16,-5/16).
\]

Take \(n=(0,-4/5,-3/5)\), \(t=5/12\), and \(H=\sum_i n_iM_i\). Partition the four coordinates as \((q_0,q_1)\mid(q_2,q_3)\). Direct substitution gives

\[
 H=\begin{pmatrix}0&C\\ C^{\mathsf T}&0\end{pmatrix},
 \qquad C=\begin{pmatrix}-1/3&-1/5\\-1/10&1/15\end{pmatrix}.
\]

To verify \(tI-H\) is positive definite, one may use its Schur complement, since \(t>0\). The equivalent two-dimensional matrix test is

\[
 t^2 I-CC^{\mathsf T}
 =\begin{pmatrix}9/400&-1/50\\-1/50&191/1200\end{pmatrix}\succ0,
\]

with determinant \(509/160000>0\). Yet \(n\cdot w=7/16\), so a feasible \(X\) would satisfy \(\operatorname{tr}((tI-H)X)=t-n\cdot w=-1/48\). This contradicts nonnegativity of the trace pairing for positive semidefinite matrices. The rational witness certifies infeasibility without invoking a semidefinite optimizer.

## Rank recovery can require leaving the initial range

The linear feasibility problem is exact at the image level. A feasible \(X\) may nonetheless be an extreme point of its affine fiber of rank two. Take \(d=(1,2,3)\), \(u=e_0\), \(v=(0,1,2,2)/3\) and \(X=(uu^{\mathsf T}+vv^{\mathsf T})/2\). The images of \(u\) and \(v\) are respectively \(0\) and

\[
 F(v)=(-8,8,-4)/9.
\]

For \(q=\alpha u+\beta v\) with \(\alpha^2+\beta^2=1\), the image is

\[
 F(q)=\beta^2 F(v)+2\alpha\beta L,
 \qquad L=(5,8,6)/3.
\]

The vectors \(F(v)\) and \(L\) are linearly independent. To attain \(\tfrac12 F(v)\) in this span one would therefore need \(\beta^2=1/2\) and \(\alpha\beta=0\), impossible for a unit quaternion. Thus one cannot generally recover a rank-one realization inside the range of the given feasible \(X\). The affine constraints also fix the two diagonal and off-diagonal entries of every symmetric matrix supported on this span, so \(X\) is an extreme point of the PSD fiber. Convexity still guarantees a unit quaternion elsewhere. For rational or algebraic coefficients an exact reconstruction can be formulated by solving the polynomial equations \(\sum q_i^2=1\) and \(q^{\mathsf T}M_iq=w_i\) using real-algebraic feasibility. This experiment does not implement that root-isolation search.

## Replay

Run:

```sh
python3 ch39-radiation-gram-sdp.py
```

The standard-library script checks the coefficient matrices against actual rational quaternion rotations, the Gram equality and axial signs, the rational Schur-complement certificate, and the rank-two range obstruction. The finite feasibility equivalence uses the written three-dimensional convexity proof.
