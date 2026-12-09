# Pressure through a tangential scalar–material coincidence

The three-amplitude time model has a polynomial upper transfer bound through first- and second-order speed coincidences, uniformly in the physical pressure parameter. At higher contact orders, a detuned acoustic branch can restore stretched-exponential growth even when the frozen spectrum at zero detuning is purely imaginary. At fixed strictly warm scaled pressure, the sign of accessible detuning distinguishes this case from bounded transfer in balanced variables. [Cold tangency threshold](https://github.com/the-omega-institute/trureturing-experiments/tree/c18d010446adff546314f6b7bd8653145c04cd19/experiments/quantum-geometry/tangent-crossing) · [Full pressure at a simple crossing](https://github.com/the-omega-institute/trureturing-experiments/tree/7d129a00e4d7ff655568d3aee3e859bde6ad8d2d/experiments/quantum-geometry/drift-crossing) · [Research issue #1885](https://github.com/the-omega-institute/trureturing-experiments/issues/1885)

## Uniform upper estimate

On a compact interval around zero, let \(\Delta=t^m c(t)\), \(m\ge1\) an integer, with \(c\) real smooth and bounded away from zero in absolute value. Take real smooth bounded \(F,\beta,D,q\), with \(D\) bounded away from zero. Consider
\[
 s'=-ik\Delta s+\beta d,\quad
 \nu'=ikF s+ P d/D,\quad
 d'=-D\nu,\qquad P=\varepsilon^2 q(t)^2 k^2,\quad 0\le\varepsilon\le\varepsilon_0.
\]
Assume either \(|q'|\le C|q|\) or a fixed finite number of monotonicity intervals for \(q^2\). Set \(\delta=k^{-2/(3m)}\). Off the window \(|t|<\delta\), write \(h=|\Delta|\), \(e=\operatorname{sgn}\Delta\), \(g=h'/h\) and \(M=\sqrt{1+hP}\). The variables
\[
 X=s/\sqrt h,\qquad Y=D(\Delta\nu+F s)/(M\sqrt h),\qquad Z=d
\]
have the exact equations
\[
\begin{aligned}
 X'&=(-ik\Delta-g/2)X+\beta Z/\sqrt h,\\
 Y'&=(D'/D+g/2-M'/M)Y+(D/M)(F'-gF)X
       +\bigl[DF\beta/(M\sqrt h)+e(M-1/M)/\sqrt h\bigr] Z,\\
 Z'&=e(DFX-MY)/\sqrt h .
\end{aligned}
\]
The acoustic terms \(eM Z/\sqrt h\) and \(-eM Y/\sqrt h\) form an exact skew pair. The rest, apart from the skew scalar phase, has norm bounded by \(C(1+|t|^{-1}+|t|^{-m/2})+|M'/M|\). To bound the integral of the last term, split
\[
 (\log M)'=\frac{Ph}{2(1+Ph)}\,\frac{h'}h+\frac{hP'}{2(1+hP)} .
\]
The first term contributes \(O(\log k)\). The second has bounded integral under the relative derivative condition. For the monotonicity condition, bound \(h/(1+hP)\) above by \(h_{\max}/(1+h_{\max} P)\) and integrate the derivative of the corresponding logarithm on each monotone piece. The contribution is again \(O(1+\log k)\), uniformly in \(\varepsilon\). The forward transformation is \(O(k^{1/3})\) and the inverse is at most \(O(k)\), since \(M/\sqrt h=\sqrt{1/h+P}\).

On the center, put \(K=k^{1/3}\), \(\Lambda=\sqrt{K^2+P}\), and use \(s,D\nu/K^2,\Lambda d/K^2\). The skew acoustic pair has coefficient \(\Lambda\). The residual is bounded by \(C K+|\Lambda'/\Lambda|\), with the logarithmic variation bounded by the same conditions on \(q\). The central interval has length \(2\delta\), and its coordinate costs are polynomial. The remaining outer and central integrals thus give polynomial transfer for \(m\le2\). For \(m>2\) they give a bound \(Ck^L\exp(Ck^{(m-2)/(3m)})\), uniform in \(\varepsilon\) and the two time endpoints. These estimates apply in either time direction, after increasing the constant at bounded frequencies.

## The two signs of warm detuning

For the remaining claims, take \(q=1\) and \(\varepsilon=\sigma k^{-2/3}\) with fixed \(\sigma>0\). Write \(\eta=k^{2/3}\Delta\) and \(\kappa=-\beta FD\). In \((s,k^{-2/3}\nu,k^{-1/3}d)\) the mode generator divided by \(k^{1/3}\) is
\[
 A(t,\eta)=
 \begin{pmatrix}
  -i\eta&0&\beta\\
  iF&0&\sigma^2/D\\
  0&-D&0
 \end{pmatrix}.
\]
Its determinant equation on \(\lambda=iy\) is
\[
 (y+\eta)(\sigma^2-y^2)=\kappa.
\]
In particular the cubic at \(\eta=0\) has three real \(y\)-roots when \(|\kappa|<2\sigma^3/(3\sqrt3)\).

For \(\kappa(0)>0\), at \(\eta=-\sigma\) the left side is \(-(y-\sigma)^2(y+\sigma)\). This is nonpositive when \(y\ge-\sigma\). Below \(-\sigma\) it decreases strictly from positive infinity to zero, so the real cubic has exactly one real simple root. The other roots are a nonreal conjugate pair, and one eigenvalue \(\lambda\) has strictly positive real part. Reflection of both \(y\) and \(\eta\) gives the case \(\kappa(0)<0\) at \(\eta=+\sigma\).

If \(m\) is odd, or if \(m\) is even and \(\operatorname{sgn}c(0)=-\operatorname{sgn}\kappa(0)\), there is a real \(\tau_*\) with \(c(0)\tau_*^m=-\operatorname{sgn}\kappa(0)\,\sigma\). In a fixed sufficiently small interval of \(\tau=t/\delta\) about \(\tau_*\), the matrix \(A(t,\eta)\) is uniformly close to the matrix at \(t=0,\eta=c(0)\tau_*^m\) for large \(k\). Its growing eigenvalue is simple, with a real-part gap from the other eigenvalues. In the fixed eigenbasis a cone about its eigenvector stays invariant under this small perturbation, as in the pressureless estimate. Its growth is at least \(\exp(c_1 k^{(m-2)/(3m)})\) up to polynomial factors, for \(m>2\), on time intervals of length proportional to \(\delta\). This lower bound holds at any fixed positive \(\sigma\) under the stated sign and feedback hypotheses. It concerns a supremum over times, including the indicated shrinking intervals.

Conversely, suppose \(0<\kappa(t)\le\kappa_{\max}<2\sigma^3/(3\sqrt3)\) throughout the slab and \(\eta(t)\ge0\). Then \((y+\eta)(\sigma^2-y^2)\) equals zero at \(y=\pm\sigma\), is larger than \(\kappa(t)\) at \(y=\sigma/\sqrt3\), and tends to positive infinity as \(y\to-\infty\). There are exactly three distinct real roots, one below \(-\sigma\) and two between \(-\sigma\) and \(+\sigma\). The reflected conclusion holds for negative \(\kappa\) and nonpositive \(\eta\), with the same strict upper bound on \(|\kappa|\).

For this same-sign case, the eigenprojections \(P_j(t,\eta)\) of \(A\) are smooth and uniformly bounded on compact \(\eta\) intervals. At large \(\eta\), divide \(A\) by \(\eta\); its limiting scalar block is \(-i\) and the two-dimensional block is zero. The scalar projection and the complementary projection are smooth in \(1/\eta\) near zero by spectral separation. The complementary projection is close to the coordinate acoustic plane, so projecting its two coordinate vectors gives a smooth basis. On that plane the restricted \(A/\eta\) vanishes at \(1/\eta=0\) and its first derivative is the acoustic matrix with simple eigenvalues \(\pm i\sigma\). Dividing that restriction by \(1/\eta\) therefore gives a smooth two-dimensional matrix with separated limits. This shows that all \(P_j\) extend smoothly in \(1/\eta\) with bounded \(t\)-derivatives and \(\|\partial_\eta P_j\|\le C/(1+\eta^2)\).

The matrix \(H=\sum_j P_j^*P_j\) is uniformly positive and bounded. The pure imaginary eigenvalues make \(HA+A^*H=0\). The total energy growth is controlled by the integral of \(C(1+|\eta'|/(1+\eta^2))\). Near zero \(\eta=k^{2/3}t^m c(t)\) is monotone on each side of zero, and the derivative term integrates to a bounded arctangent variation. Away from zero, \(|\eta|\gtrsim k^{2/3}\) and \(|\eta'|=O(k^{2/3})\), which gives a uniform integral. Thus the transfer stays bounded in the balanced variables and costs at most \(Ck^{2/3}\) in the original variables, even for higher contact orders. The strict warm condition here provides a uniform margin from a repeated root. The same-sign case at the exact threshold remains open.

These are transfer and spectrum tests of the three-amplitude time model. Determining the accessible detuning signs and pressure profiles in the full fluid–gravity evolution remains an independent microlocal question.

## Replay

The standard-library script checks the exact skew change of variables at rational coefficient values, several detuned frozen cubics, and numerical transfer on the shrinking-scale model. The polynomial and stretched-exponential bounds follow from the analytic estimates.

~~~sh
python3 -B ch39-pressure-tangency.py
~~~
