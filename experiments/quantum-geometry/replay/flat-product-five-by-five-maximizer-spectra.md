# Full spectra of raw five-by-five prefix maximizers

Let $G$ be a real symmetric positive semidefinite operator on $\mathbb R^5\otimes\mathbb R^5$ with
$(x\otimes y)^\mathsf T G (x\otimes y)\le\|x\|^2\|y\|^2$ for all real $x,y$.
Write the eigenvalues in decreasing order. The operators whose first five eigenvalues sum to the maximum $19$ have exactly the following possible spectra:
$$
(5,4,4,4,2,\tau_6,\tau_7,\tau_8,\underbrace{0,\ldots,0}_{17}),
\qquad
2\ge\tau_6\ge\tau_7\ge\tau_8\ge0 .
$$
In particular the possible ranks are $5,6,7,8$.

## The first five slots

The exact upper-bound proof excludes equality when $19/5<\lambda_1<4$. If $\lambda_1<19/5$ the ordering excludes equality. At $\lambda_1=19/5$ the existing closed slice-completion bound implies $\lambda_5\le3+\sqrt{1/5}$ and hence $p_5<19$. To apply it, use the same diagonalization and Rayleigh reduction as in the upstream middle fifth-eigenvalue proof, at its defect endpoint $5-\lambda_1=6/5$. For $\lambda_1\ge4$, the frozen guarded equality theorem gives the leading profile $(5,4,4,4,2)$. [Exact upper bound](https://github.com/the-omega-institute/trureturing-experiments/pull/3322) · [Closed slice-completion bound](https://github.com/the-omega-institute/trureturing/blob/f4e28e60b715cd7902785c84a028b0db0f29a492/D5/S3/Quantum/Information/GramGeometry/RealFiveByFivePrefixBound.lean#L414) · [Frozen guarded equality](https://github.com/the-omega-institute/trureturing/blob/490f66971458e239d64b35e6a5d470e7bd0d41b0/Golden/Frozen/state/D5/S3/Quantum/Information/GramGeometry/RealFiveByFiveGuardedEquality.lean.json)

## Saturation forces at most eight nonzero eigenvalues

For each positive eigenvalue write $A_i$ for its unit eigenvector reshaped as a real matrix and multiplied by $\sqrt{\lambda_i}$. These matrices are pairwise Frobenius orthogonal and satisfy
$$
\|A_i\|_F^2=\lambda_i,\qquad
\sum_i (x^\mathsf T A_i y)^2\le\|x\|^2\|y\|^2 .
$$
In particular $\|A_i\|_{\rm op}\le1$. Since $\lambda_1=5$, all five singular values of $A_1$ equal one. An independent orthogonal change of the two local coordinates therefore puts $A_1=I$. The product cap with $x=y$ saturates on the first matrix, so $x^\mathsf T A_i x=0$ for all $x$ and $i>1$. By polarization every $A_i$ with $i>1$ is skew.

Let $K=A_2$. Its norm is at most one and $\|K\|_F^2=4$. A real skew matrix in dimension five has two singular-value pairs and a zero slot. Both pairs of $K$ must therefore have singular value one. With $U=(\ker K)^\perp$, the restriction $J=K|_U$ is an orthogonal skew matrix on a four-dimensional space, and $J^2=-I$.

For $y\in U$ of norm one, set $x=Jy$. Then $x\perp y$, and the squared term $(x^\mathsf T K y)^2$ is one. The sum bound forces $(Jy)^\mathsf T A_i y=0$ for every $i\ge 3$. Let $B_i$ be the compression of $A_i$ to $U$. It is skew, and $y^\mathsf T J^\mathsf T B_i y=0$ for all $y\in U$, so $J^\mathsf T B_i$ is skew as well. Taking its transpose shows $B_iJ=-JB_i$.

The real skew $4\times4$ matrices anticommuting with $J$ form a two-dimensional vector space. In an orthonormal frame $J=\begin{psmallmatrix}0&-I_2\\I_2&0\end{psmallmatrix}$, the two diagonal blocks of an anticommuting skew matrix are opposite skew $2\times2$ blocks and its upper-right block is skew. Each of the two skew blocks has one parameter. To extend $B_i$ to $A_i$ on $U\oplus\ker K$, its remaining border is an arbitrary vector in $U$ (four parameters), its transposed border is fixed by skew symmetry, and its final diagonal is zero. Thus all the $A_i$ for $i\ge3$ lie in a six-dimensional linear space. They are nonzero and mutually orthogonal, so their number is at most six. Including $A_1,A_2$ gives rank at most eight.

## Every permitted tail occurs

The octonion compression supplies a positive semidefinite $G_*$ saturating the product cap with spectrum $(5,4,4,4,2,2,2,2,0^{17})$. In its spectral basis, retain the first five modes and reduce the last three positive eigenvalues to any ordered $(\tau_6,\tau_7,\tau_8)$ as above. The resulting $G$ satisfies $0\preceq G\preceq G_*$, hence the same product cap. The first five eigenvalues and their sum are unchanged. This realizes each listed spectrum. [Octonion replay](https://github.com/the-omega-institute/trureturing-experiments/pull/2354)

For this family $\operatorname{tr} G=19+\tau_6+\tau_7+\tau_8$. For any maximizer the same trace identity follows from its spectrum. A maximizer is product-flat at value one precisely when this trace equals $25$. In one direction average the flat readings over independent uniform unit vectors. In the other, the continuous unit-product quadratic form is everywhere at most one and its average is $\operatorname{tr}G/25=1$ on a measure with full support. Thus the flat case has $\tau_6=\tau_7=\tau_8=2$. For the normalized flat state $G/25$ the largest attainable mass on a five-dimensional subspace is $19/25$.
