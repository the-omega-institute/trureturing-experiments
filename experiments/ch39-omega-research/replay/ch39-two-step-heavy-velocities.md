# Heavy-center velocities constrain the light scalar curvatures

Let the real kinetic vector $Y$ of a range-two symbol vanish at the five uniform centers of the product-one torus. A full fourth-order match at the three lights gives positive masses $m_s=b_s(0)$ and a common invertible velocity $V=d(Y_s/b_s)(0)$, where $b=-B$. Measure the two heavy velocities in light coordinates by $A_\pm=V^{-1}dY_{\pm2}(0)$. No heaviness or gap assumption beyond the center data is needed for the following necessary conditions. [Circle Hermite matrix](ch39-two-step-directional-curves.md)

## Directions preserved by the heavy velocities

Take $w=2\mathbf1-5(e_i+e_j)$ for each pair $i<j$. Let $h=4\pi/5$ and index the two outer lights on this circle by the locations $+h,-h$ (these visit physical centers $-1,+1$ respectively). In the variable $t$, each component of $Y(tw)$ has integer frequencies in $[-6,6]$ and vanishes at the five fifth roots. It therefore has the form $\sin(5t/2)q(t)$, where $q$ belongs to the eight-dimensional real span of the sines and cosines with frequencies $1/2,3/2,5/2,7/2$. Dividing out the common simple zero gives the circle matching equations
$$
 q(t+sh)=R_s(t)q(t)+O(t^4),\qquad R_s(t)=\frac{b((t+sh)w)}{b(tw)},\quad s=\pm1 .
$$
These are the same eight Hermite equations in a real basis. The factor $\sin(5t/2)$ is unchanged by the shifts $\pm h$. Since $dY_0(w)=m_0Vw\ne0$, the kernel supplies a function nonzero at $0$ and the matrix rank is at most seven. At rank seven all four components use the same real function. Their vector lies on the line of $Vw$ everywhere on this circle. Differentiating at each heavy center shows that both $A_\pm$ preserve the line of $w$.

In the first four coordinates the relations $w_1(Aw)_j-w_j(Aw)_1=0$, $j=2,3,4$, have integer coefficients in the sixteen entries of $A$. Exact elimination for all 210 six-line subsets leaves just the scalar matrices. Among the 252 five-line subsets, 102 have only scalar matrices and 150 have a two-dimensional space of line-preserving maps. Consequently if either heavy map is nonscalar, at least five Hermite matrices have rank at most six. If the classes of the two maps modulo scalar matrices are linearly independent, at least six Hermite matrices have rank at most six. [Integer rank and Hessian evaluation replay](ch39-two-step-heavy-velocities.py)

## What each rank drop fixes

Write $\lambda_s=R_s(0)>0$ and suppose $\lambda_++\lambda_-\ne\sqrt5-2$. At rank at most six a nonzero kernel function vanishes at $0$, since evaluation at $0$ is one linear functional on a kernel of dimension at least two. Its first derivative at $0$ is nonzero. To see this, a function vanishing to order two at all three lights is
$$
 g(t)^2(a\cos(t/2)+d\sin(t/2)),\qquad
 g(t)=\sin(t/2)\sin((t-h)/2)\sin((t+h)/2).
$$
Indeed, after multiplication by $e^{7it/2}$ the function is a polynomial of degree at most seven in $e^{it}$ with three double roots. If $q'(0)=0$, the matching conditions give those double roots and $q''(sh)=\lambda_s q''(0)$. With $c=\cos(h/2)$, the squared ratio $g'(sh)^2/g'(0)^2$ equals $4c^2$. Adding the two conditions gives $(8c^3-\lambda_+-\lambda_-)a=0$. Here $8c^3=\sqrt5-2$. Thus $a=0$ and either individual condition gives $d=0$.

Normalize the kernel function by $q'(0)=1$. Its coefficients are uniquely determined from the lower readings by the eight equations
$$
 q(0)=q(\pm h)=0,\quad q'(0)=1,\quad q'(sh)=\lambda_s,\quad
 q''(sh)-\lambda_s q''(0)=2R_s'(0).
$$
The preceding zero-derivative argument proves that their homogeneous system has trivial kernel. The third-derivative equations now prescribe both directional relative curvatures
$$
 R_s''(0)=\big(q'''(sh)-\lambda_s q'''(0)-3R_s'(0)q''(0)\big)/3.
$$
They depend only on the two mass ratios and the two directional relative first derivatives. On the exceptional mass plane the line-preservation bounds still apply.

At fixed masses and gradients these twenty directional curvatures are independent coordinates for the pair of relative Hessians. The ten by ten matrix evaluating quadratic monomials on the ten $w$ has absolute determinant $91\,552\,734\,375$. The Hessians can also vary independently among real range-two scalar symbols. Write $Pz=z-\operatorname{mean}(z)\mathbf1$. Adding $\operatorname{Re}H(Pz)$ for any complex quadratic form $H$ changes neither center values nor first derivatives. At physical center $s$, its quadratic term is $-\operatorname{Re}(e^{4\pi is/5}H(k))$. The real and imaginary parts of $H$ vary the two relative Hessians by a two-by-two map with determinant proportional to $\sin(4\pi/5)(2\cos(4\pi/5)-\lambda_+-\lambda_-)\ne0$. Thus on the stated mass domain a nonscalar heavy velocity forces the possible relative Hessians at fixed masses and gradients into a finite union of affine subspaces of codimension at least ten. Independence of the two heavy velocities modulo scalars raises this bound to twelve. The existence of a gapped full-torus solution, including the case of scalar heavy velocities, remains open.

## The exceptional mass plane selects the first derivatives

Suppose $\lambda_++\lambda_-=\sqrt5-2$ and define $c=\cos(h/2)$, $s=\sin(h/2)$, $D=\lambda_+-\lambda_-$ and
$$
 C=\frac{D(4c^2-1)}{4sc}.
$$
Write $L$ for the sum of the two relative scalar gradients at the origin, so $L(w)=R_+'(0)+R_-'(0)$ for each of the ten directions. At each circle of rank at most six one has $L(w)\in\{2C,3C\}$.

To see why two values occur, choose a nonzero kernel function $q$ vanishing at zero. Let $g$ be the three-sine product above. First suppose $q'(0)\ne0$ and normalize it to one. A particular function with the required values and slopes at the three lights is
$$
 q_p(t)=\frac{g(t)}{g'(0)}\{1+u(\cos t-1)+v\sin t\},\qquad
 u=\frac{1+2c^2}{2s^2},\qquad v=-\frac{D}{8sc^2}.
$$
Every other such function differs by $g^2(a\cos(t/2)+d\sin(t/2))$. For any difference the sum of its two second-derivative residuals at $\pm h$ vanishes, because it is proportional to $(8c^3-\lambda_+-\lambda_-)a$. For $q_p$, dividing the sum of these residuals by $2q_p'(0)$ gives $3C$. The second-derivative matching equations therefore require $L(w)=3C$.

If $q'(0)=0$, the second-derivative matching equations reduce $q$ to a nonzero multiple of
$$
 q_*(t)=g(t)^2\left(\cos(t/2)+\frac{D}{8c^2s}\sin(t/2)\right).
$$
In particular $q_*''(0)\ne0$. The sum of the third-derivative residuals at $\pm h$, divided by $3q_*''(0)$, gives $2C$. Here each residual of order $k$ means $q^{(k)}(\pm h)-\lambda_\pm q^{(k)}(0)$. Both derivatives can be checked by $g'(0)=-s^2/2$, $g'(h)/g'(0)=-2c$ and $g''(h)/g'(0)=-(4c^2-1)/s$. [Symbolic derivative and finite enumeration](ch39-two-step-singular-mass.py)

A nonscalar heavy map forces at least five rank drops. Every five of the ten $w$ span the four-dimensional tangent space. If the outer masses agree, $C=0$ and those five equations force $L=0$. If the outer masses differ, $L/C$ must take values 2 or 3 on at least five directions. To enumerate it, choose four independent rows from the ten directions and assign either value to each row. Recover the unique covector by solving the four linear equations and evaluate it on all ten rows. Deduplication gives 180 covectors attaining a value in $\{2,3\}$ on exactly five directions, and 150 attaining one on exactly six. Thus there are only 330 candidates, at most six circles can have rank at most six, and independent heavy maps modulo scalars restrict $L/C$ to the latter 150. These counts describe possible first-derivative readings under a necessary test. Realizability also requires the other scalar readings, the kinetic equations and the full-torus conditions.

## When both heavy maps are scalar

Fix a direction $w$ and project $Y(tw)$ to the quotient by the light tangent line $\mathbb R Vw$. If both heavy velocities in the light frame are scalar, the projected vector and its derivative vanish at **all five centers**. Its frequencies are in $[-6,6]$. Multiplication by $e^{6it}$ gives a polynomial divisible by $(e^{5it}-1)^2$. The remaining factor has degree at most two. Thus the projection has the form $\sin^2(5t/2)F(t)$ with $F$ a real vector trigonometric polynomial of degree at most one. The double zero uses scalar heavy velocities at both heavy centers and the common velocity at the three lights.

Set $k=\cos h$, $l=\sin h$ and
$$
 p=\frac{(\lambda_++\lambda_-)/2-1}{k-1},\qquad v=\frac{\lambda_+-\lambda_-}{2l},\qquad G(t)=1+p(\cos t-1)+v\sin t.
$$
A fourth-order match requires $F(t+zh)=R_z(t)F(t)+O(t^3)$ for $z=\pm1$. In particular $F(zh)=\lambda_z F(0)$. The three-point evaluations of $1,\cos t,\sin t$ are invertible, so $F(t)=G(t)F(0)$ everywhere on the circle. When $F(0)\ne0$, both relative scalar two-jets must therefore agree with those of $G(t+zh)/G(t)$. This is also sufficient for the projected fourth-order equations on that circle. All three transverse components have just one common profile, even if the Hermite matrix has a large kernel.

Write $d_z=G'(zh)-\lambda_z G'(0)$ and $L_z=dR_z(0)$ for the two relative gradients in four dimensions. Every circle with nonzero transverse projection requires $L_z(w)=d_z$ at both lights. At unequal masses at least one $d_z$ differs from zero. Indeed $d_++d_-=v(2k-\lambda_+-\lambda_-)$, whose second factor is negative, and for $v=0$ the two derivatives are $\mp p\sin h$. Choose an index with $d_z\ne0$. Then $L_z/d_z$ must read one on every direction with nonzero projection. Any five directions span four dimensions. Enumerating the four independent rows that specify a covector shows that exactly fifteen covectors take value one on at least five directions. Each takes this value on exactly six. Their five-coordinate representatives are proportional to a centered singleton or a centered pair indicator, with the scale fixed by the unit reading. Thus at most six circles can have nonzero transverse projection, and if at least five do, both gradients equal $d_+$ and $d_-$ times the same member of this fifteen-element set. These necessary conditions also cover the exceptional mass plane. Existence of a full gapped two-step symbol with scalar heavy velocities remains open. [Unit readings and the two coordinate patterns](ch39-two-step-singular-mass.py)

## A curvature obstruction without prescribing the heavy maps

Normalize $m_0=1$ by a common positive rescaling of the raw fields. Fix positive outer masses and the two relative gradients. When both heavy maps are scalar, the pair of relative Hessians must lie in a single affine subspace of dimension at most twelve out of twenty, on the exceptional mass plane as well. To construct it, for each $w$ choose a linear functional taking value one on $Vw$, and apply it to the raw vector circle profile. Call the scalar result $y_w$. The five center values vanish. Its derivatives at the middle and outer lights are $1,\lambda_+,\lambda_-$, and its derivatives at the heavies are the same unknown scalars $a_+,a_-$ on all ten circles.

Write $g_z=R_z'(0)$ on the chosen direction, $u_w=y_w''(0)$, and index the outer lights by $z=\pm1$. The second-order match requires
$$
 y_w''(zh)=\lambda_z u_w+2g_z .
$$
On each circle the five values, five first derivatives and three light second derivatives determine $y_w$ uniquely as a real trigonometric polynomial of degree six. A homogeneous solution has three triple and two double zeros, giving thirteen zeros counted with multiplicity. Multiplication by $e^{6it}$ converts it into an ordinary polynomial of degree at most twelve, so it vanishes identically. The thirteen linear conditions have a unique solution for any right-hand side and depend affinely on $a_+,a_-,u_w$. Now the third-order match gives
$$
 3R_z''(0)=y_w'''(zh)-\lambda_z y_w'''(0)-3g_z u_w .
$$
Thus the twenty directional curvatures are affine in the two shared heavy velocities and ten local second derivatives. If both directional gradients coincide with $d_+,d_-$ from the preceding section, the local parameter drops out: varying $u_w$ by one adds $(2/25)\sin^2(5t/2)G(t)$ to $y_w$, yielding zero change in the two curvatures. Each such direction decreases the dimension bound by one.

For example, with $(\lambda_+,\lambda_-)=(2,3)$ and relative gradients $(1,2,4,8)$, $(-2,3,1,5)$ in the first four coordinates, the relaxed circle interpolation map has rank twelve. The Fourier rows for a derivative of degree $j$ at $zh$ have entries $(in)^j e^{inzh}$ for $-6\le n\le6$. Reduction of the twenty by twelve curvature response at both 101 and 181 attains full column rank, hence so does the real map. This verifies the dimension count for independent circle interpolants. A lift to one two-step kinetic field may impose more conditions. [Curvature response replay](ch39-two-step-curvature-space.py)

If $\lambda_++\lambda_-\ne\sqrt5-2$, the earlier nonscalar-heavy bound gives a finite union of affine subspaces of dimension at most ten at the same fixed masses and gradients. Combining the two possibilities, **every** full fourth-order match on this mass domain places the relative Hessians in a finite union of affine subspaces of dimension at most twelve. A scalar symbol can vary in all twenty curvature coordinates at fixed masses and gradients, as shown above. This obstruction applies even to exceptional gradients left by a cubic rank test. It leaves the feasibility of the individual curvature candidates open.
