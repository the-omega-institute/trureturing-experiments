# An analytic gap below 19 near the leading eigenvalue 4

Let $G$ be a real symmetric positive semidefinite operator on $\mathbb R^5\otimes\mathbb R^5$ such that
$(x\otimes y)^\mathsf T G(x\otimes y)\le\|x\|^2\|y\|^2$ for every real $x,y$.
Let $\lambda_1\ge\cdots\ge\lambda_{25}$ be its eigenvalues and $p_5=\sum_{i=1}^5\lambda_i$.
There is no rank restriction.

| Range of $\lambda_1$ | Upper bound on $p_5$ |
| --- | --- |
| $[3.999975,4]$ | $18.995$ |
| $[4,4.01]$ | $18.99$ |
| $[4,4.2936]$ | $18.9936$ |
| $[3.99987679,5]$ | Strictly below $19.001$ |

The two inputs from the upstream Lean development are $\lambda_2\le 4$ for $\lambda_1\ge 4$, together with $\lambda_5\le7-\lambda_1$ there, and $\lambda_5\le3+\sqrt{4-\lambda_1}$ for $19/5<\lambda_1<4$. The local proof below uses these inputs together with two explicit estimates on the fifth eigenvalue. The global threshold $19.001$ remains open. [Upstream Lean eigenvalue bounds](https://github.com/the-omega-institute/trureturing/blob/f4e28e60b715cd7902785c84a028b0db0f29a492/D5/S3/Quantum/Information/GramGeometry/RealFiveByFivePrefixBound.lean#L605) · [Global strict threshold 19.003](https://github.com/the-omega-institute/trureturing-experiments/pull/3266)

## A common reference frame

Write $A(z)$ for the matrix pencil whose five coefficients are the reshaped leading unit eigenvectors, scaled by $\sqrt{\lambda_i}$. For unit $x,y$ the vector of their five pencil pairings has squared norm at most $(x\otimes y)^\mathsf T G(x\otimes y)$. Hence
$$
\|A(z)\|_{\rm op}\le\|z\|,\qquad
\|A(z)\|_F^2=\sum_{i=1}^5\lambda_i z_i^2 .
$$
Suppose $\lambda_4\ge4-e$, where $0<e<1$. The determinant of $A$ is odd, so it has a zero $a$ on a unit circle in the four leading coefficient modes. In common left and right orthogonal coordinates, $A(a)=\operatorname{diag}(D,0)$ with $D$ diagonal and nonnegative. Its operator norm is at most one and its squared Frobenius norm is at least $4-e$. It therefore has rank four. Set $H=I-D^2$. Then $H\succeq0$, $\operatorname{tr}H\le e$ and $D\succeq\sqrt{1-e}I$.

For any unit $z\perp a$, write $A(z)=\begin{psmallmatrix}X&b\\ c^\mathsf T&d\end{psmallmatrix}$ and $X=S+K$, with $S$ symmetric and $K$ skew. For a retained unit vector $x$, the maps $z\mapsto A(z)(x,0)$ and $z\mapsto A(z)^\mathsf T(x,0)$ are contractions. For either map $E$, the positive semidefinite form $I-E^\mathsf T E$ and $a\perp z$ give
$$
|\langle Ea,Ez\rangle|^2\le (1-\|Ea\|^2)(1-\|Ez\|^2).
$$
Thus $|\langle Dx,Sx\rangle|\le\sqrt{x^\mathsf T Hx}$ by averaging the two scalar pairings. Sum the squares of this estimate over an orthonormal eigenbasis of $S$. For an eigenvalue $\sigma$ of $S$ the squared left side is at least $(1-e)\sigma^2$. It follows that
$$
\|S\|_F^2\le F:=\frac{e}{1-e},\qquad \|K\|_{\rm op}\le1 .
$$
The latter follows by taking the skew part of the contraction $X$. The estimates here hold on the entire unit coefficient sphere perpendicular to $a$.

## Averaging two contraction tests

Choose a two-plane in the four leading coefficient modes, perpendicular to $a$ and in the kernel of the last scalar entry $d$. For any unit $z$ in that plane and any retained unit $x$, put $\alpha=x^\mathsf T Hx$ and $r=\langle Dx,b\rangle$. Average the squared norm inequalities for $A(a\pm tz)(x,\pm tr)$, for $t>0$. The squared upper bound is $(1+t^2)(1+t^2r^2)$. The averaged squared output is
$$
\|Dx+t^2rb\|^2+t^2\|Xx\|^2+t^2(c^\mathsf T x)^2.
$$
Expanding and minimizing in $t$ gives
$$
\|Xx\|^2+(c^\mathsf T x)^2+r^2-1
\le 2\sqrt{\alpha}\,|r|\sqrt{1-\|b\|^2}.
$$
The minimum is the infimum of $\alpha/t^2+t^2r^2(1-\|b\|^2)$, including when either term vanishes. Average this inequality with its transpose version, which replaces $X$ by $X^\mathsf T$ and interchanges $b,c$.

Define $C=K^\mathsf T K+S^2+bb^\mathsf T+cc^\mathsf T$ and choose $\ell\ge\|I-D\|_{\rm op}$. For an orthogonal projection $P$, sum the averaged inequalities on an orthonormal basis of its range. On the left, the averaged two norms of $Xx$ give $x^\mathsf T(K^\mathsf T K+S^2)x$. The border terms for $b$ are half of each of $\|Pb\|^2$ and $\|PDb\|^2$, with the same expression for $c$. Replacing the second squared norms by the first costs at most $2\ell$ in total, since
$|\|Pb\|^2-\|PDb\|^2|\le2\ell\|b\|^2$ and both border norms are at most one.
The $b$ error on the right is at most
$$
\sqrt{\operatorname{tr}(PH)}\,\|PDb\|\sqrt{1-\|b\|^2}
\le \frac{\sqrt{\operatorname{tr}(PH)}}2 .
$$
The bound for $c$ is the same. Consequently $\operatorname{tr}(PC)\le\operatorname{rank}P+\sqrt{\operatorname{tr}(PH)}+2\ell$.
Since $\operatorname{tr}C=\|A(z)\|_F^2\ge4-e$, take $P$ to project onto $x^\perp$ to obtain
$$
C\succeq(1-\rho) I\qquad\text{if}\qquad \rho> e+\sqrt e+2\ell.
$$

## The odd cubic and a bound on each border

On the transverse unit circle the real cubic $\langle *\omega_K,b\wedge c\rangle$ is odd, where $\omega_K$ is the two-form of $K$ and $*$ is the four-dimensional Hodge star. Take a zero $z_0$. Decompose the retained space into the two orthogonal skew block planes of $K(z_0)$ with paired singular values $m\le M$. Write $B_L,B_H$ for the projections of the matrix with columns $b,c$ onto the two planes in that order.

Set $U=\rho+F$ and $L=1-U-k_0^2$. If $m\le k_0$ then the bound on $C$, after removing $S^2$, gives $B_L B_L^\mathsf T\succeq LI$. In particular $|\det B_L|\ge L$ and $\|B_L\|_F^2\ge2L$ for $L>0$. The squared norms of the two full columns sum to at most two, so $|\det B_H|\le\|B_H\|_F^2/2\le1-L$. The trace inequality on the higher plane also gives $2M^2+\|B_H\|_F^2\ge2(1-U)$ and hence $M^2\ge L-U$. In the oriented skew block frame the cubic compares terms of magnitudes $M|\det B_L|$ and $m|\det B_H|$. The conditions
$$
0<U<L<1,\qquad (L-U)L^2>k_0^2(1-L)^2
$$
force different magnitudes. Thus $m>k_0$.

Let $s>\sqrt F$ and $h\ge\rho+2s$. On $x\perp b$ the retained quadratic form of $I-A(z_0)^\mathsf T A(z_0)$ is at most $h$ for unit $x$. Indeed $C$ yields $X^\mathsf T X+cc^\mathsf T\succeq(1-\rho-2s)I$ on that hyperplane because the symmetric and skew cross term has norm at most $2s$. The off-diagonal block of the defect is $-X^\mathsf T b$ and the last diagonal entry is $1-\|b\|^2$. Test the positive semidefinite defect on the retained unit vector along $Kb$, when $Kb\ne 0$. This vector is perpendicular to $b$. It follows that
$$
\|Kb\|\le s\|b\|+\sqrt{h(1-\|b\|^2)} .
$$
The bound including $Kb=0$ holds directly. The transpose argument gives the same bound for $Kc$. If $m>k>s$, both squared border norms are bounded by
$$
q(k)=\frac{h}{(k-s)^2+h}.
$$
Since $2(m^2+M^2)+\|S\|_F^2+\|b\|^2+\|c\|^2\ge4-e$ and $M\le1$, any $k'$ with
$$
(k')^2<1-\frac{e+F}{2}-q(k)
$$
satisfies $m>k'$ and $m^2+M^2>1+(k')^2$.

## The fifth eigenvalue

The skew polar factor $J$ of the invertible $K(z_0)$ is orthogonal and $J^2=-I$. The skew four-by-four matrices anticommuting with $J$ form a two-dimensional space. In a frame with $J=\begin{psmallmatrix}0&-I\\ I&0\end{psmallmatrix}$ their two-by-two diagonal blocks are opposite skew matrices and the upper-right block is skew. The map $w\mapsto(K(w)+JK(w)J)/2$ from the three-dimensional coefficient complement of $a,z_0$ takes values in that space. Choose a unit kernel vector $w$. Then $K(w)$ commutes with $J$ and $J^\mathsf T K(w)$ is symmetric.

For a unit eigenbasis $(x_i)$ of $J^\mathsf T K(w)$ the scalar linear functional $z\mapsto\langle Jx_i,K(z)x_i\rangle$ has norm at most one. Apply its two-coordinate Bessel inequality at $z_0,w$. Sum over $i$ and use the square of the sum of the four values at $z_0$ to bound their sum of squares. This yields
$$
\|K(w)\|_F^2\le 4-\frac{\operatorname{tr}(J^\mathsf T K(z_0))^2}{4}
=4-(m+M)^2 .
$$
For the last iterated $k_*$, the inequality $(1-m^2)(1-M^2)\ge0$ and $m^2+M^2>1+k_*^2$ imply $mM>k_*$ and $m+M>1+k_*$. The symmetric block costs at most $F$ in squared Frobenius norm. The remaining row and column contribute at most two in total by contraction. Hence
$$
\lambda_5\le\|A(w)\|_F^2<6-(1+k_*)^2+F .
$$
The rational calculations in the replay give $\lambda_5<2.98$ when $\lambda_4\ge3.99$, and $\lambda_5<2.70$ when $\lambda_4\ge3.9936$.

## Converting to the prefix bound

For $\lambda_1\ge4$ and $\lambda_4\le4-e$, the upstream bounds give $p_5\le19-e$. If $\lambda_4>4-e$, a certified strict fifth bound $C_5$ gives $p_5<\lambda_1+12+C_5$. The two parameter choices above prove the two stated upper collars. The same upstream inequalities give $p_5\le19$ throughout $\lambda_1\ge4$.

Below four, write $\delta=4-\lambda_1$. In the stated lower intervals, the upstream middle bound gives $p_5\le19-e+\sqrt\delta-\delta$ if $\lambda_4\le4-e$, and the other case gives $p_5<16+C_5$. With $e=0.01$ and $C_5=2.98$, the condition $\delta\le0.005^2$ gives $p_5\le18.995$. The function $t-t^2$ is increasing for $0\le t\le0.0111$, and $0.0111-0.0111^2<0.011$. Thus $\delta\le0.0111^2$ gives the strict threshold $19.001$, including the lower endpoint.

Run `python3 -IBS check-constants.py` in this directory to check the exact rational estimates and endpoints. The matrix argument is supplied above as a written proof.
