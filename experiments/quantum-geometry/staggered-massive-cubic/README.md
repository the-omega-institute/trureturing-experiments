# Equal-mass cubic phases on the staggered lattice

Two scalar legs of the same positive mass and one massless transverse-trace-free (TT) leg have no exact cubic time-step resonance at strict staggered CFL when the TT spatial momentum is nonzero. The scalar spatial zero mode is allowed. At CFL equality, a phase alias requires an all-Nyquist scalar and has zero TT numerator. [Research issue #1469](https://github.com/the-omega-institute/trureturing-experiments/issues/1469) · [Massless cubic Fock calculation #1447](https://github.com/the-omega-institute/trureturing-experiments/issues/1447)

## Spherical distances and strict exclusion

Write \(c_i=(\tau/a_i)^2>0\), \(C=\sum_i c_i\), and \(M=(\tau m/2)^2>0\). For step angles \(p\) in the spatial Brillouin torus, the scalar and TT phases are
\[
 E(p)=2\arcsin\sqrt{M+\sum_i c_i\sin^2(p_i/2)},\qquad
 G(p)=2\arcsin\sqrt{\sum_i c_i\sin^2(p_i/2)} .
\]
Assume first \(M+C<1\). For each choice of sign use the unit vector
\[
 U_{\pm}(p)=
 \bigl(\sqrt{1-M-C},\,\pm\sqrt M,\,
             (\sqrt{c_i}\cos p_i,\sqrt{c_i}\sin p_i)_i\bigr).
\]
Its spherical distance to a same-sign vector at \(q\) is \(G(p-q)\). To an opposite-sign vector it is \(E(p-q)\). This follows by taking their dot product and using \(\cos(2\arcsin u)=1-2u^2\).

For a momentum-conserving triad, use the signed scalar spatial angles \(p,k-p\) and the opposite signed graviton \(-k\). The three phase magnitudes are the pairwise spherical distances of
\[
 A=U_+(0),\qquad B=U_-(p),\qquad D=U_+(k).
\]
They are distinct for \(k\ne0\) since each \(c_i\) and \(M\) is positive. Their common strictly positive first coordinate implies that a linear dependence has coefficients summing to zero. Three distinct points of a unit sphere cannot be affinely collinear, so the three vectors are linearly independent. The shorter great-circle arcs are unique since none of the pairs are antipodal. Equality of a spherical triangle inequality would place the three points on one great circle, contradicting independence. Applying the strict triangle inequality to \(A,-B,D\) further gives
\[
 \operatorname{dist}(A,D) <
 2\pi-\operatorname{dist}(A,B)-\operatorname{dist}(B,D).
\]
Thus the three ordinary triangle inequalities are strict and the perimeter is less than \(2\pi\). The three phase magnitudes are positive. For every sign combination, a mixed-sign sum is nonzero by the triangle inequalities, and an equal-sign sum is nonzero by positivity. The perimeter excludes every nonzero multiple of \(2\pi\). The proof allows either scalar spatial momentum to vanish, for which \(E(0)=2\arcsin\sqrt M>0\).

## CFL equality and the TT contraction

Now let \(M+C=1\). If the three vectors are still independent the same strict argument applies. For a dependent triple, the first possibility is \(B=-A\). Otherwise \(A,B\) are independent, as their mass entries have opposite nonzero signs. The mass coordinate forces
\(D=(1+\beta)A+\beta B\) for some real \(\beta\). In each spatial coordinate plane the norm of its circle coordinate then gives
\[
 2\beta(1+\beta)(1+\cos p_i)=0 .
\]
The case \(\beta=0\) implies \(k=0\). The case \(\beta=-1\) gives \(B=-D\). If both coefficients are nonzero, every \(p_i\) is \(\pi\) modulo \(2\pi\), which gives \(B=-A\). Thus a degenerate triple with \(k\ne0\) has \(B=-A\) or \(B=-D\). Equivalently, one signed scalar is all-Nyquist. Its angle is \(\pi\), and the other scalar angle is \(\pi-G(k)\). The zero signed sums are the equality with \(\pi\) as the longest side, and the equal-sign sums have magnitude \(2\pi\).

For one all-Nyquist scalar, let its signed spatial lift be \(p_i=\pi\bmod 2\pi\) in every axis. The opposite-shift covector of the two scalar factors is
\[
 B_i^{\rm split}=\sin((p_i-q_i)/2)/a_i
               =\sin((p_i+q_i)/2)/a_i .
\]
This is half the spatial output covector, so \(B^{\rm split}\otimes B^{\rm split}\) has zero TT contraction. Swapping the scalar factors changes the sign of the covector and preserves its tensor square. Reciprocal lifts change the affected half-grid phases in both the tensor and its polarization, preserving the zero. At angle \(\pi\) the scalar time recurrence has a repeated root, and the oscillator normalization proportional to \((\sin E)^{-1/2}\) is undefined. The endpoint statement concerns the phase and vertex algebra.

## Finite Fock consequence and replay

On a finite spatial box with strict \(M+C<1\), all massive scalar oscillators, including the spatial zero mode, have \(0<E<\pi\). Retain nonzero TT spatial modes. In the normal-ordered cubic interaction, each spatially allowed monomial has a signed sum of the three angles as its time-step phase. Projection onto a finite occupation space commuting with free evolution and spatial translation preserves these multipliers. Thus the resonant block vanishes and the first-order \(N\)-step sum has norm bounded by \(\sum_{z\ne1} 2\|V_z\|/|1-z|\), where \(V_z\) is the finite-volume operator with multiplier \(z\). This bound is for fixed volume and occupation cutoff.

The replay exhausts period-four triads with nonzero TT momentum using the exact Gram determinant \(1+2abc-a^2-b^2-c^2\), where \(a,b,c\) are the cosines of the three positive angles. Its vanishing is equivalent to \((c-ab)^2=(1-a^2)(1-b^2)\), or a signed phase identity modulo \(2\pi\). At \(c_i=1/4,M=1/16\), all 4,032 determinants are positive. For \(M=1/4\), the exact scan identifies all 126 momentum pairs with a phase alias and verifies both transverse polarizations at \((E_1,E_2,G)=(\pi,2\pi/3,\pi/3)\).

For a strict nonzero matrix element, take a scalar at \((\pi,0,0)\) transferring to \((0,\pi,0)\) with a TT quantum at \((\pi,-\pi,0)\). With \(\tau=1,a_i=2,M=1/16\), the scalar angles are equal with cosine \(3/8\), and the TT angle is \(\pi/2\). The actual half-grid pairing gives \(1/\sqrt8\) for the unit polarization proportional to the matrix with \(xx,xy,yx,yy\) entries \(1\) and \(zz=-2\). Its two Wick placements cancel the overall \(1/2\). After factoring the positive oscillator normalizations, its multiplier is \(i\) and the squared geometric partial sums cycle through \(0,1,2,1\).

~~~sh
python3 ch39-staggered-massive-cubic.py
~~~
