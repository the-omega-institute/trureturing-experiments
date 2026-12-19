# The exact maximum of the five-by-five product-capped real Gram prefix

Let $G$ be a real symmetric positive semidefinite operator on $\mathbb R^5\otimes\mathbb R^5$ with
$(x\otimes y)^\mathsf T G(x\otimes y)\le \|x\|^2\|y\|^2$ for all real $x,y$.
Write $\lambda_1\ge\cdots\ge\lambda_{25}\ge0$ for its eigenvalues and $p_5=\sum_{i=1}^5\lambda_i$.
Then $p_5\le19$. In the middle range $19/5<\lambda_1<4$ the inequality is strict.

## The only range that needs a new argument

The ordering proves the claim if $\lambda_1\le19/5$. The upstream eigenvalue bounds $\lambda_2\le4$ and $\lambda_5\le7-\lambda_1$ prove it if $\lambda_1\ge4$. In the middle range the upstream bound is $\lambda_5\le3+\sqrt{4-\lambda_1}$. Suppose $p_5\ge19$ there. With $\delta=4-\lambda_1$ and $s=\sqrt\delta$, the bound $p_5\le4\lambda_1+\lambda_5\le19+s-4s^2$ gives $0<s\le1/4$. Define $d_i=4-\lambda_i$ for $1\le i\le4$ and $E=\sum_{i=1}^4d_i$. The same fifth bound gives $E\le s$, while $E\ge4\delta>0$ by ordering. In particular
$$E-\delta\le s-s^2\le 3/16 .$$
Also $p_5 = 16-E+\lambda_5$, so $\lambda_5\ge3+E>3$. We prove $\lambda_5<3$ for every such putative challenger.

## A singular frame with a bounded total defect

Let $A(z)$ be the pencil of the first five unit eigenvectors, reshaped as matrices and scaled by $\sqrt{\lambda_i}$. By the product cap and Cauchy–Schwarz, $\|A(z)\|_{\rm op}\le\|z\|$ for every coefficient vector, while $\|A(z)\|_F^2=\sum_{i=1}^5\lambda_i z_i^2$ by orthonormality. The determinant is odd on the circle of the first two coefficient directions, so it has a zero $a$ there. Since $d_2\le(E-\delta)/3\le1/16$, the pencil at $a$ has squared Frobenius norm at least $4-1/16$ and operator norm at most one. Its rank is exactly four. In common orthogonal left and right frames write $A(a)=\operatorname{diag}(D,0)$ with $D$ diagonal nonnegative, $H=I-D^2\succeq0$ and $u=\operatorname{tr}H$.
Then $0\le u\le d_2\le1/16$ and $D\succeq\sqrt{1-u}I$.

Choose a two-plane in the first four coefficient directions perpendicular to $a$, on which the last scalar matrix entry vanishes. For any unit $z$ on this plane use the blocks
$$A(z)=\begin{pmatrix}X&b\\c^\mathsf T&0\end{pmatrix},\quad X=S+K,\quad S^\mathsf T=S,\quad K^\mathsf T=-K.$$
Set $v=4-\|A(z)\|_F^2$. Since all leading four eigenvalues are below 4, $v\ge0$, and since $d_3\ge d_2\ge u$,
$$v\le d_4=E-\delta-d_2-d_3\le 3/16-2u.$$

For any unit $z\perp a$ the analogous retained blocks still satisfy
$$\|S\|_F^2\le f(1-m^2),\qquad f=\frac{u}{1-u},\qquad m=\sigma_{\min}(K).$$
Indeed, let $x$ be a retained unit vector and $h=x^\mathsf T Hx$. For the coefficient contraction $z\mapsto A(z)(x,0)$ the positive semidefinite defect and $a\perp z$ give
$$|\langle Dx,Xx\rangle|^2\le h(1-\|Xx\|^2-(c^\mathsf T x)^2).$$
The transpose gives the same bound with $X^\mathsf T,b$. At a unit eigenvector $x$ of $S$ with eigenvalue $\sigma$, average both estimates and use convexity of the square. Dropping the nonnegative border squares gives
$$\sigma^2\langle Dx,x\rangle^2\le h(1-\|Kx\|^2-\sigma^2)\le h(1-m^2).$$
Sum over an orthonormal eigenbasis of $S$ and use $\langle Dx,x\rangle^2\ge1-u$.

## A projected covariance estimate

For unit $z$ in the two-plane above set $C=K^\mathsf T K+S^2+bb^\mathsf T+cc^\mathsf T$. For a retained unit $x$ write $r=\langle Dx,b\rangle$. Average the contraction square bounds for $A(a\pm tz)(x,\pm tr)$. Explicitly the average square output is
$$\|Dx+t^2rb\|^2+t^2\|Xx\|^2+t^2(c^\mathsf T x)^2,$$
while the square upper bound is $(1+t^2)(1+t^2r^2)$. After expansion and minimization over $t>0$, including the limiting cases, this gives
$$\|Xx\|^2+(c^\mathsf T x)^2+r^2-1\le 2\sqrt h\,|r|\sqrt{1-\|b\|^2}.$$
Average this with the transpose estimate. If a retained two-plane $W$ contains $b,c$, sum over an orthonormal basis of $W$. The error from the $b$ term of the average is
$$
\sqrt{\operatorname{tr}(P_W H)}\,\|P_W Db\|\sqrt{1-\|b\|^2}\le \sqrt u/2 .
$$
Cauchy–Schwarz bounds the sum over the two basis vectors, and $\|P_W Db\|\le\|b\|$. The averaged squared border terms for $b$ contain half of $\|P_W Db\|^2$ and half of $\|b\|^2$. Since $b\in W$ and $D\succeq \sqrt{1-u}I$, we have $\|P_W Db\|^2\ge(1-u)\|b\|^2$. Replacing the projected square by the unprojected square therefore costs at most $u/2$. The $c$ term has the same bounds. The averaged $X$ terms give $K^\mathsf T K+S^2$. Thus
$$
\operatorname{tr}(P_W C)\le 2+\sqrt u+u .
$$

## The odd zero and a bound on the polar trace

The real cubic $\langle *\omega_K,b\wedge c\rangle$ is odd on the transverse unit circle. At a zero $z_0$, if $b,c$ are independent then their orthogonal complement $V$ is a two-plane isotropic for $K$ by the Hodge star identity. If they are dependent, their orthogonal complement has dimension at least three. Choose its unit $x$, and a unit $y$ there perpendicular to both $x$ and $Kx$. Then $V=\operatorname{span}(x,y)$ is isotropic. In both cases $W=V^\perp$ contains both borders. Write $K$ in $V\oplus W$ as $\begin{psmallmatrix}0&-L^\mathsf T\\L&R\end{psmallmatrix}$ and set $\tau_1,\tau_2$ to be the singular values of $L$. Define $t=2-\tau_1^2-\tau_2^2$ so $t\ge0$ by compression and contraction.
Since $\operatorname{tr} C=4-v$ and $\operatorname{tr}(P_V C)=2-t+\|SP_V\|_F^2$, the covariance estimate gives $t\le v+\sqrt u+u+\|SP_V\|_F^2$. The determinant of $K$ is $(\det L)^2=\tau_1^2\tau_2^2\ge1-t$, by $(1-\tau_1^2)(1-\tau_2^2)\ge0$. In terms of its paired singular values $m\le M\le1$, $\det K=m^2M^2\le m^2$. Therefore $1-m^2\le t$, and the bound on $S$ gives
$$t\le \frac{v+\sqrt u+u}{1-f}.$$
The numerator is at most $3/16-u+\sqrt u\le3/8$. For the last comparison write $q=\sqrt u\le1/4$ and use $(1/4-q)(1-1/4-q)\ge0$. Along with $f\le1/15$ this gives
$$t\le 45/112.$$
Now $K$ is invertible. Since $\tau_1^2+\tau_2^2=2-t$ and $\tau_1\tau_2\ge\sqrt{1-t}$, the block Frobenius identity and the determinant identity give
$$(m+M)^2 \ge (\tau_1+\tau_2)^2\ge (1+\sqrt{1-t})^2.$$

## The fifth-eigenvalue contradiction

The skew polar factor $J$ of $K(z_0)$ is orthogonal and squares to $-I$. The space of skew four-by-four matrices that anticommute with $J$ has dimension two, as is seen in a frame with $J=\begin{psmallmatrix}0&-I\\I&0\end{psmallmatrix}$. In this frame the two diagonal blocks are opposite skew two-by-two matrices, and the off-diagonal block is skew. The linear map $w\mapsto(K(w)+JK(w)J)/2$ therefore has a unit kernel vector in the three-dimensional coefficient complement of $a,z_0$. For this $w$, the real matrix $J^\mathsf T K(w)$ is symmetric.

On each unit eigenvector $x_i$ of $J^\mathsf T K(w)$, the functional $z\mapsto\langle Jx_i,K(z)x_i\rangle$ has norm at most one by skew compression of $A(z)$. By Bessel on $z_0,w$, then summation and Cauchy–Schwarz,
$$\|K(w)\|_F^2\le4-\frac{\operatorname{tr}(J^\mathsf T K(z_0))^2}{4}=4-(m+M)^2.$$
The symmetric part has squared Frobenius norm at most $f\le1/15$. The last row and column contribute at most two by contraction. Since $\sqrt{1-t}\ge\sqrt{67/112}>77/100$,
$$\lambda_5\le\|A(w)\|_F^2\le 6-(m+M)^2+f<6-(177/100)^2+1/15<3.$$
This contradicts $\lambda_5>3$ and establishes the global upper bound. The previously established octonion construction is positive semidefinite, saturates the product cap and has leading spectrum $(5,4,4,4,2)$, giving maximum 19.

[Upstream Lean eigenvalue bounds](https://github.com/the-omega-institute/trureturing/blob/f4e28e60b715cd7902785c84a028b0db0f29a492/D5/S3/Quantum/Information/GramGeometry/RealFiveByFivePrefixBound.lean#L605) · [Octonion compression](https://github.com/the-omega-institute/trureturing/blob/ce413d584ae65a0d79f514dd0e0ad792b53f7bc9/D5/S3/Quantum/Information/GramGeometry/FiveByFiveFlatProductPurity.lean#L411) · [Exact witness replay](https://github.com/the-omega-institute/trureturing-experiments/pull/2354)

Run `python3 -IBS check-constants.py` to verify the rational comparisons and the witness prefix sum. The matrix argument is given above.
