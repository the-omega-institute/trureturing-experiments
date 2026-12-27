# Two loops of equal time, their gate reports, and tables on six readings of one zero

Section 38.18.4 compares two routes with one and with two right-angle turns that need equal time but transport the tangent frame differently. This note constructs the example on a surface of revolution, computes the trace difference $G=0.0012785991\ldots$, proves the bound $\frac13|\sin A-\sin B|$ for the reports behind the eight right gates, and derives the amplitude $\frac5{231}$ of the sixth harmonic from six binary readings. The program `equal-time-loops-and-word-tables.py` checks all of it with exact fractions and interval arithmetic.

## 1. The surface and two routes of equal length

Rotate a quarter arc of a circle of radius $\frac1{\sqrt2}$ about its chord, which has the length $1$. In $\mathbb R^4$ this gives a three-dimensional surface $\Sigma$. Let $c$ be the unit vector along the axis of revolution. A point is determined by its unit normal $N=\sin\varphi\,c+\cos\varphi\,\omega$ with $|\varphi|<\frac\pi4$ and a unit vector $\omega\perp c$:
$$X(N)=\frac{\sin\varphi}{\sqrt2}\,c+\Bigl(\frac{\cos\varphi}{\sqrt2}-\frac12\Bigr)\omega .$$
Let $N$ move with unit speed on $S^3$, let $h=N\cdot c=\sin\varphi$ be its height and $r=1-h^2$. The derivative of $X$ multiplies the part of $N'$ in the direction of the meridian by $\frac1{\sqrt2}$ and the rest by $\frac1{\sqrt2}\bigl(1-\frac1{\sqrt{2r}}\bigr)$. So the squared speed on $\Sigma$ is
$$\frac12\Bigl[\frac{h'^2}r+\Bigl(1-\frac{h'^2}r\Bigr)\Bigl(1-\frac1{\sqrt{2r}}\Bigr)^2\Bigr].$$

**Right angles.** Let $\alpha,\beta\in T_NS^3$ be orthogonal. Their images on $\Sigma$ are orthogonal if and only if $\alpha$ or $\beta$ has no meridian part, that is, if the height is stationary along one of them. This follows from the two different factors.

**The routes.** Each leg of a route is the image of a great circle arc of normals. In an orthonormal basis $e_0,e_1,\dots$ of $\mathbb R^4$ the normals start at $e_0$, and leg $j$ goes from $N_{j-1}$ to $N_j=\cos x_j\,N_{j-1}+\sin x_j\,e_j$. So all turns of the normals are right angles, and $N_0\cdot N_n=\prod\cos x_j$.

- Route 3 has three legs with $\tan\frac{x_j}2=\frac1{20},\frac1{15},\frac13$. The axis is $c=\sin u\,e_0-\cos u\,e_1$. The height is stationary at the beginning of the second and the third leg.
- Route 2 has two legs $p$ and $q$ with $p+q=S:=x_1+x_2+x_3$ and $\cos p\cos q=H:=\cos x_1\cos x_2\cos x_3=\frac{178752}{226565}$, so $p,q=\frac12\bigl(S\pm\arccos(2H-\cos S)\bigr)$. The first three coordinates of its axis are $a=\sin u$, $k_1=a\tan p$, $k_2=\frac{b-a\cos q/\cos p}{\sin q}$ with $b=\sin(u-x_1)\cos x_2\cos x_3$. The last coordinate makes $c$ a unit vector. The height is stationary at the end of the first leg.

So all corners on $\Sigma$ are right angles. Both routes start at the height $a$ and end at the height $b$, and the inner product of the end normals is $H$ for both. Hence a rotation about the axis makes their end points equal.

**Proposition 1.** There is a $u\in(0.1266,0.1269)$ for which the two routes have equal length on $\Sigma$.

*Proof.* For these $u$ all heights are less than $\frac1{\sqrt2}$ in absolute value, and $k_1,k_2$ satisfy $a^2+k_1^2+k_2^2<1$. The lengths depend continuously on $u$. By interval integration the length of route 3 minus the length of route 2 is positive at $u=0.1266$ and negative at $u=0.1269$. $\square$

At equal constant speed less than $1$ in the static product of a time axis with $\Sigma$, both routes connect the same two events and take the same proper time. Close both loops by the image of the shortest arc from the last normal to the first. Its heights are at most $\frac{\sin u}{\cos(\frac12\arccos H)}<\frac1{\sqrt2}$, so it stays on $\Sigma$.

## 2. The trace difference

Parallel transport of a tangent vector $V$ of $\Sigma$ along a curve with the normal $N$ satisfies $V'=-(N'\cdot V)N$. So it depends only on the curve of the normals. Along a great circle arc from $N$ to $N'$ it is the rotation in the plane of $N,N'$ that takes $N$ to $N'$. Let $U$ be the transport around the closed loop and $A$ its angle.

**Proposition 2.** For a route with the legs $x_1,\dots,x_n$ as above,
$$\cos^2\frac A2=\frac2{1+H}\prod_{j=1}^n\cos^2\frac{x_j}2 .$$

*Proof.* Work in the Clifford algebra of $\mathbb R^4$ with $e^2=1$ for unit vectors. The rotation taking $N$ to $N'$ is $V\mapsto RVR^{-1}$ with $R=\frac{1+N'N}{\sqrt{2(1+N\cdot N')}}$. For leg $j$ this is $R_j=\cos\frac{x_j}2+\sin\frac{x_j}2\,e_jN_{j-1}$. Let $R=R_n\cdots R_1$, so $RN_0=N_nR$. The scalar part of $R$ is $\prod\cos\frac{x_j}2$, because $N_{j-1}R_{j-1}\cdots R_1$ contains no $e_j$. The closing arc contributes $\frac{1+N_0N_n}{\sqrt{2(1+H)}}$. Since $N_0N_nR=N_0RN_0$ has the same scalar part as $R$, the scalar part of the product is $\frac2{\sqrt{2(1+H)}}\prod\cos\frac{x_j}2$. For a rotation that fixes $N_0$ it is $\pm\cos\frac A2$. $\square$

The mean inner product of three orthonormal tangent vectors with their images is $\frac13\operatorname{tr}U=\frac{4\cos^2(A/2)-1}3$. So route 3 minus route 2 is
$$G=\frac43\cdot\frac2{1+H}\Bigl(\prod_{j=1}^3\cos^2\frac{x_j}2-\cos^2\frac p2\cos^2\frac q2\Bigr)=0.0012785991\ldots$$
The number does not depend on the frames in which the two loops are measured.

## 3. Reports behind the eight right gates

At the base point identify a tangent vector $V$ with $g^{-1}V$, where the unit quaternion $g$ stands for the normal. The gate $g\mapsto\lambda g\mu^{-1}$ then acts on tangent vectors by $R_\mu:V\mapsto\mu V\mu^{-1}$. For $s\in\{\pm1\}^3$ let $\mu_s=\frac{1+s_1i+s_2j+s_3k}2$ and
$$\varrho_s(U)=\tfrac13\operatorname{tr}(R_sU),\qquad R_s=\tfrac12\bigl(ss^{\mathsf T}-I+[s]_\times\bigr).$$
Let $U$ be the rotation about the unit vector $n$ by $A$.

**Proposition 3.** The mean of $\varrho_s(U)$ over the eight signs is $0$, and $\varrho_s(U)-\varrho_{-s}(U)=-\frac23\sin A\;s\cdot n$. Let two loops have the angles $A,B$, and let each loop have its own fixed but arbitrary mounting, the same for all eight addresses. Then the largest difference of the two reports over the eight addresses is at least $\frac13|\sin A-\sin B|$, and this value is attained. So an absolute error of each report below $\frac16|\sin A-\sin B|$ always leaves the two loops distinguishable, and at this value two suitable mountings can give equal reports.

*Proof.* $\sum_sR_s=0$, because $\sum_sss^{\mathsf T}=8I$ and $\sum_s[s]_\times=0$. Only the antisymmetric part of $R_s$ changes sign with $s$, so $\varrho_s-\varrho_{-s}=\frac13\operatorname{tr}([s]_\times U)$. By Rodrigues' formula the antisymmetric part of $U$ is $\sin A[n]_\times$, and $\operatorname{tr}([s]_\times[n]_\times)=-2s\cdot n$.

Let $\Delta_s$ be the difference of the two reports and $w=\sin A\,n_A-\sin B\,n_B$. Then $\max(|\Delta_s|,|\Delta_{-s}|)\ge\frac12|\Delta_s-\Delta_{-s}|=\frac13|s\cdot w|$, and the largest $|s\cdot w|$ is $\|w\|_1\ge\|w\|_2\ge|\sin A-\sin B|$. For $n_A=n_B=e_1$ the diagonal of $R_s$ vanishes, so $\varrho_s=-\frac13s_1\sin A$ for the first loop and in the same way for the second. All eight differences have the absolute value $\frac13|\sin A-\sin B|$. $\square$

A rotation of a mounting changes $n$ but not $A$. For the two loops of section 1 both angles are less than $\frac\pi2$, and $\frac16|\sin A-\sin B|=0.0045781363\ldots$

## 4. Tables on six readings of one zero

Let $t=\gamma\log m$ for a zero ordinate $\gamma$ and a fixed integer $m>1$. Given $\gamma$, six independent readings are $1$ with the probability $p=\frac{1+\cos t}2$. A table $s_w\in[-1,1]$ on the 64 words selects route 3 with the probability $\frac{1+s_w}2$, and the complementary preparation uses $\frac{1-s_w}2$. The expected traces of the two preparations differ by $G\,\mathbb E(s_w\mid t)$.

**Proposition 4.** The largest $a$ with $\mathbb E(s_w\mid t)=a\cos6t$ for all phases $t$ and a suitable table is $\frac5{231}$.

*Proof.* The words with $j$ ones have equal probabilities. Let $b_j$ be the mean of the table over them. Then $\mathbb E(s_w\mid t)=\sum_j\binom6jb_jp^j(1-p)^{6-j}$. The Bernstein polynomials are linearly independent, so $b_j=a\beta_j$, where $\beta_j$ are the coefficients of $T_6(2p-1)=\cos6t$. With $p=\cos^2\frac t2$ the real part of $(\cos\frac t2+i\sin\frac t2)^{12}$ gives $\beta_j=(-1)^{6-j}\binom{12}{2j}/\binom6j$, that is
$$(\beta_0,\dots,\beta_6)=\bigl(1,-11,33,-\tfrac{231}5,33,-11,1\bigr).$$
From $|b_3|\le1$ follows $a\le\frac5{231}$. The table $s_w=a\beta_j$ for the words with $j$ ones attains it. $\square$

**The limit over the zeros.** Let $C_m(T)$ be the mean of $Ga\cos6t$ over the zeros with $0<\gamma\le T$, counted with multiplicity, and $N(T)$ their number. All zeros $\rho$ have the real part $\frac12$ (theorem `riemannHypothesis` in the module `D5/S3/Zeros/GRH` of trureturing). So $\cos6t=\operatorname{Re}\,m^{-3}(m^6)^\rho$. Landau's formula for the fixed number $m^6$ ((Z2) in [zeta-zero-catalogues.md](zeta-zero-catalogues.md)) gives $\sum_{0<\gamma\le T}(m^6)^\rho=-\frac T{2\pi}\Lambda(m^6)+O_m(\log T)$, hence
$$-\frac{2\pi N(T)C_m(T)}{TGa}\to\frac{\Lambda(m^6)}{m^3}\qquad(T\to\infty).$$
An error of the trace difference is multiplied by $\frac{2\pi N(T)}{TGa}$ in this estimate. A direct reading of $\cos6t$ has $a=1$, so the six binary readings cost the factor $\frac{231}5=46.2$.

For the first 512 zeros the left side is $0.0616\ldots$ for $m=2$ and $0.1233\ldots$ for $m=6$. The limits are $\frac{\log2}8=0.0866\ldots$ and $0$. So such a short window does not yet show the limits.

First posted as discussion comments on the book repository.
