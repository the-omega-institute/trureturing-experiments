# Unique mixed critical ray of the three-standing radiation quartic

The actual three-standing-mode quartic for wave numbers \(1,2,3\) has a unique projective critical zero at its first loss of negative ellipticity, with a definite projective Hessian on the five complementary directions. The threshold is
\[
 X_c^{(1,2,3)}=0.00766765909908700263952\ldots .
\]
The critical vector lies in the mixed odd-mode plane, with nonzero modes one and three. Its cubic self-value vanishes by the half-period spatial symmetry. The proof combines a rational interval root certificate, a positive Gram representation of the shifted quartic at the root, and the earlier global Bernstein certificate.

## Coefficients and coordinates

Take the dimensionless physical amplitudes and Fourier recurrence of the preceding [three-standing threshold obstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/2d2a16c46f135b28535275d5700e96ffca016407/experiments/quantum-geometry/radiation-three-standing-threshold-obstruction/README.md). Put \(X=s^4\), \(A_n=a_n/s\), \(W_n=w_n\), and denote the negative scaled quartic by
\[
 P(s,z)=-F_4(s^4,(a_1/s,w_1,a_2/s,w_2,a_3/s,w_3)),\qquad
 z=(a_1,w_1,a_2,w_2,a_3,w_3).
\]
It is rational polynomial in \(s,z\), with parameter degree at most twelve and amplitude degree four. All six coordinates are independent and the rescaling is invertible for \(s>0\).

The half-period translation \(x\mapsto x+\pi\) sends \((A_1,W_1,A_3,W_3)\) to its negative and leaves \((A_2,W_2)\) fixed. Therefore the quartic is even in the total collection of even-mode amplitudes. This also follows from its checked exact monomial table. The cubic vanishes when \((A_2,W_2)=(0,0)\), since a cubic in the odd-mode amplitudes alone changes sign under the half-period translation. These parity identities hold coefficientwise for the Fourier mean.

The preceding [rational Bernstein certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/651e8234e7d98c38f3b52cfcd1de8e86e8a1d084/experiments/quantum-geometry/radiation-three-standing-global-bracket/README.md) proved strict positivity of \(P\) for every nonzero \(z\) on \(0\le s\le S\), where \(S=2959/10000\). Its positive-definite Gram controls are replayed from the pinned exact source in the present verifier.

## Exact existence of the mixed critical root

In the chart \(a_1=1,\ a_2=w_2=0\), write \(v=(w_1,a_3,w_3)\). We solve the four polynomial equations in \((s,v)\) given by
\[
 f(s,v)=\big(P,\partial_{w_1}P,\partial_{a_3}P,\partial_{w_3}P\big)=0.
\]
Take the rational center stored in the seed file, with approximate value
\[
 (0.2959141270405725605998833,\ 
  0.2575476102439545160297892,\ 
 -0.102051469000544324079879,\ 
  1.937423427048229937949833).
\]
Each coordinate enclosure has radius \(r=10^{-22}\). All interval arithmetic in the verifier uses rational endpoints rounded outward to a fixed grid of spacing \(10^{-45}\) after every operation.

Let \(A\) be the stored rational approximate inverse of the Jacobian at this center \(c\). The exact interval row-sum and center-displacement estimates give
\[
 \|I-A\,Df(B_r(c))\|_\infty<2.763\times10^{-20},
 \qquad \|A f(c)\|_\infty<2.126\times10^{-42}.
\]
It follows that \(u\mapsto u-Af(u)\) is a strict contraction of the closed box into its interior, because the latter displacement plus the contraction bound times \(r\) is less than \(r\). The Jacobian product is nonsingular by the same norm estimate, so \(A\) is nonsingular. The contraction theorem therefore gives a unique exact solution in this box. Denote it by \((s_c,v_c)\), and write
\(R_c=(1,(v_c)_1,0,0,(v_c)_2,(v_c)_3)\).
The even-mode projective derivatives also vanish at \(R_c\) by the parity just proved. The missing radial derivative vanishes by Euler's fourth-degree identity and \(P(s_c,R_c)=0\).

For reference the raw dimensionless direction normalized to \(A_1=1\) is
\[
 (1,\ 0.07621197625672542366\ldots,\ 0,\ 0,\
      -0.10205146900054432408\ldots,\
      0.57331096212293137839\ldots).
\]
The source box certifies \(S<s_c\) and \(s_c^4<1917/250000\), strictly inside the earlier bracket.

## Global positivity at the root modulo the unique ray

Introduce homogeneous coordinates \((q,u_1,\ldots,u_5)\) by \(z_1=q\) and \(z_i=q(R_c)_i+u_{i-1}\) for \(i=2,\ldots,6\). This is an invertible shear of the six real amplitude coordinates. In these coordinates the shifted quartic \(P(s_c,z)\) has no \(q^4\) monomial and no \(q^3u_i\) monomial, by the exact root and derivative equations above.

Consider the 20 quadratic monomials formed by all two-coordinate products in \((q,u_1,\ldots,u_5)\) except \(q^2\), in lexicographic pair order. Write their vector as \(m_{20}(q,u)\). Every quartic monomial except the six just excluded is a product of two of these 20 monomials. We give an exact algebraic Gram representation
\[
                  P(s_c,z)=m_{20}^T G_c m_{20}.
\]
To define it, read the rational symmetric matrix seed in the accompanying data file. For each group of ordered entry pairs with the same product monomial, add to all entries the difference between the actual target quartic coefficient and their current sum, divided by the group size. This defines each entry of the exact symmetric \(G_c\) as a polynomial in the actual root coordinates with rational coefficients. Thus the displayed identity is exact at the root. The verifier encloses each entry by using the certified root box and applying the same operation to rational intervals. The six omitted coefficients are excluded algebraically by the root equations and parity, as required. The replay additionally checks that their interval enclosures contain zero.

Exact interval \(LDL^T\) elimination verifies positive definiteness of \(G_c\). The smallest lower pivot bound exceeds \(8.8592\times10^{-6}\). At every elimination step the positive interval pivot encloses the exact Schur complement pivot, and the remaining entries are enclosed by interval subtraction of the rank-one contribution. This proves positivity for the exact root rather than only the approximate rational center.

Therefore \(P(s_c,z)=0\) precisely when \(u=0\). Indeed if some \(u_i\ne0\), the monomial \(u_i^2\) in \(m_{20}\) is nonzero. This proves uniqueness of the projective zero, including all directions outside the original \(a_1=1\) chart. On \(q=1\) the degree-two part in \(u\) is the positive form from the \(q u_i\) principal submatrix of \(G_c\). The projective Hessian of \(P\) is twice this positive matrix. Since the physical principal quartic is its negative up to the positive normalization and invertible amplitude map, the projective Hessian of the physical quartic is negative definite in the five complementary directions. This is stronger than a Hessian check at an approximate root.

## Closing the gap to the first threshold

It remains to connect the previous Bernstein endpoint \(S\) to the exact root. Retain the same exact root shear. For \(s\in[S,s_c)\), put \(d=s_c-s>0\), and use the divided polynomial difference
\[
 P(s,z)=P(s_c,z)+dD_s(z),\qquad
 D_s=\frac{P(s,z)-P(s_c,z)}{s_c-s}.
\]
For a power \(c_\ell s^\ell\) in the polynomial coefficient, its contribution to \(D_s\) is
\[
 -c_\ell\sum_{k=0}^{\ell-1}s^k s_c^{\ell-1-k}.
\]
This is polynomial in \(s,s_c\), including at \(s=s_c\). The verifier evaluates it over the full interval \(S\le s\le\sup B_r(s_c)\) using the root box. Represent \(D_s\) by a Gram matrix \(D_s^{\rm gram}\) on all 21 quadratic monomials, starting with \(q^2\), by distributing each monomial coefficient equally among every ordered entry pair that produces that monomial. Its exact Gram identity follows directly from this definition.

Write this matrix as
\[
 D_s^{\rm gram}=
   \begin{pmatrix}D_{00}& D_{01}\\D_{10}&D_{11}\end{pmatrix}.
\]
The interval computation gives \(D_{00}>0.7150493\) on the entire interval, including the limiting root. For \(d>0\) represent \(P(s,z)\) by the full Gram matrix
\[
 \begin{pmatrix}0&0\\0&G_c\end{pmatrix}+d D_s^{\rm gram}.
\]
The upper-left entry is positive and the Schur complement is
\(G_c+d(D_{11}-D_{10}D_{01}/D_{00})\).
Let \(d_{\max}=\sup B_r(s_c)-S\). Interval \(LDL^T\) elimination proves the positivity of
\[
       G_c+d_{\max}(D_{11}-D_{10}D_{01}/D_{00})
\]
for every enclosed coefficient and parameter, with smallest lower pivot exceeding \(8.8998\times10^{-6}\). The actual Schur complement for any \(0<d\le d_{\max}\) is the convex combination of this endpoint matrix and the positive \(G_c\), with weights \(d/d_{\max}\) and \(1-d/d_{\max}\). Thus the Gram matrix is positive definite for every \(S\le s<s_c\). This fills the entire interval after the previously certified Bernstein endpoint. Combined with the previous global sign certificate, \(P(s,z)>0\) for all \(0<s<s_c\) and \(z\ne0\).

The same strict \(D_{00}\) bound at \(s=s_c\) states \(-\partial_s P(s_c,R_c)>0\). By smoothness the physical quartic has a positive value along this ray immediately above the critical parameter. Pure modes remain negative there. Consequently the exact root \(X_c=s_c^4\) is the first transition of the full three-standing quartic, with a nonzero first-opening derivative in the unique mixed direction.

## Consequences for the critical quantum geometry

The geometry includes a unique double projective direction, a five-dimensional definite projective Hessian, and a vanishing cubic self-value on that ray. These match the corresponding structural assumptions of the earlier two-standing critical analysis after a suitable canonical linear coordinate change. The mixed critical ray here is a combination of the first and third standing modes. A time-dependent canonical chart tracking it, a positive physical drift certificate, and the coupled quantum boundary analysis must be established in this larger model. In particular the geometric result alone establishes neither a three-mode crossing propagator nor its complementary record closure.

## Replay

The standard-library script reconstructs the exact scaled polynomial from the pinned earlier three-standing Fourier recurrence. It replays the previous exact 13-control Bernstein Gram certificate, checks the rational contraction enclosure, forms the interval critical Gram and divided-difference Gram, and verifies all pivot and strict derivative bounds. The approximate inverse and Gram seeds were obtained numerically, followed by rounding to the integer seed file. Each acceptance decision uses exact rational interval arithmetic, independent of the numerical solver. The pinned sources can be supplied with the named --two, --three, --bracket and --bracket-seeds arguments, together with the optional --seeds path.

All exact interval checks passed, including the critical Gram and the full maximum-distance Schur complement.
