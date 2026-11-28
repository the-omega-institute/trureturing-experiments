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
