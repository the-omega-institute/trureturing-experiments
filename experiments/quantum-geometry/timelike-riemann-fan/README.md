# Local Riemann curvature from timelike intervals

Run `python3 ch39-timelike-riemann-fan.py` from this directory. The replay certifies a rational 20-pair design, recovers all components of a rational test tensor, and checks the curvature sign against an exact de Sitter interval. [Experiment #1173](https://github.com/the-omega-institute/trureturing-experiments/issues/1173)

## Supplied geometry and interval coefficient

Let \(p\) lie in a convex normal neighborhood of a smooth four-dimensional Lorentzian metric. Supply a marked orthonormal tangent frame at \(p\), with \(\eta=\operatorname{diag}(-1,1,1,1)\), and the probe events \(\exp_p(hv)\), \(\exp_p(hw)\) at calibrated scale \(h>0\). The read consists of the squared proper time \(\tau_h^2=-2\sigma(\exp_p(hv),\exp_p(hw))\) of the unique connecting timelike geodesic in the neighborhood. The vectors \(v,w,d=w-v\) are future timelike. For all sufficiently small \(h\) the connecting geodesic is future timelike, since in normal coordinates its tangent is \(hd+O(h^3)\). A clock that follows this geodesic supplies the proper interval. The normal coordinates, marked frame, and clock calibration are inputs. Rate comparisons between nearby clocks also give curvature observables through a distinct metrology protocol. [Poisson, Pound and Vega, §§3 and 8](https://arxiv.org/abs/1102.0529) · [Puetzfeld, Obukhov and Lämmerzahl, §IV.D](https://arxiv.org/abs/1805.10673)

Use \(R_{abcd}=g(R(e_c,e_d)e_b,e_a)\), where \(R(X,Y)=[\nabla_X,\nabla_Y]-\nabla_{[X,Y]}\). In this convention \(g_{ab}(x)=\eta_{ab}-R_{acbd}(p)x^cx^d/3+O(|x|^3)\) in normal coordinates. Affinely parameterize the connecting geodesic on \([0,1]\) and put \(\ell(t)=v+td\). Its coordinates and tangent are \(h\ell(t)+O(h^3)\) and \(hd+O(h^3)\), respectively. Indeed the local inverse exponential map depends smoothly on its two endpoints, giving coordinate position and tangent of order \(h\). Since \(\Gamma(x)=O(|x|)\), the coordinate acceleration is \(O(h^3)\), and the fixed endpoints give both sharpened estimates. In the flat part of the energy integral, the term linear in the tangent correction integrates to zero because the endpoints are fixed. Replacing the geodesic by \(h\ell\) in the metric perturbation changes that part of the integral by \(O(h^6)\). Thus the quartic and quintic terms come from the quadratic and cubic Taylor terms of the normal-coordinate metric along \(h\ell\).

The quartic integrand \(R(d,\ell,d,\ell)=R(v,w,v,w)\) is constant by pair antisymmetry. Since the signed geodesic energy on \([0,1]\) is \(2\sigma\), for each fixed pair
\[
2\sigma=h^2\eta(d,d)-\tfrac13 h^4 R(v,w,v,w)+b(v,w)h^5+O(h^6).
\]
The fifth-order coefficient \(b(v,w)\) is constant as \(h\) varies. The bounds are uniform over the finite design. [Poisson, Pound and Vega, Eq. (8.8)](https://arxiv.org/abs/1102.0529) · [Brewin, §9 and Eq. (11.21)](https://arxiv.org/abs/0903.2087)

## Twenty timelike direction pairs

Let \(a_i\) for \(i=0,\dots,7\) enumerate the lexicographic corners of \(\{-1,1\}^3\). Each listed pair \((i,j)\) gives \(v=(2,a_i)\), \(d=(2,a_j)\), \(w=v+d\). Both \(v\) and \(d\) have squared norm \(-1\), and \(w\) has squared norm at most \(-4\). Use these pairs in this order.

<pre>
(0,7) (1,6) (2,5) (3,4) (0,3) (1,2) (0,5) (3,6) (1,7) (2,4)
(4,7) (5,6) (0,4) (3,5) (2,6) (0,2) (4,6) (1,3) (5,7) (6,7)
</pre>

The independent components are the lexicographic upper triangle of the curvature matrix \(B\) in bivector order \(01,02,03,12,13,23\), with \(B_{03,12}\) eliminated by the first Bianchi identity
\[
B_{01,23}-B_{02,13}+B_{03,12}=0.
\]
Pair antisymmetry and pair exchange give a symmetric \(6\times6\) matrix. The Bianchi defect is alternating in four indices and supplies this single relation. Thus the full space of algebraic curvature tensors has dimension \(21-1=20\). With \(p_{ij}=v^i w^j-v^j w^i\) for \(i<j\), one observation \(R(v,w,v,w)=p^{\mathsf T}Bp\) is linear in these 20 entries. The integer design matrix \(A\) consists of the 20 coefficient rows. Its determinant is \(-3\cdot2^{95}\), and
\[
\|A\|_\infty=160,\qquad \|A^{-1}\|_\infty=\tfrac{27}{32},\qquad
\kappa_\infty(A)=135 ,
\]
using the maximum absolute row-sum norm and the specified component coordinates. The replay verifies these values by exact elimination and checks \(AA^{-1}=I\). Any fixed design using fewer than 20 scalar leading coefficients has rank below 20, so 20 pairs are necessary in this linear leading-coefficient model for unrestricted algebraic curvature.

## Constructing pairs in an open set

The function \((v,w)\mapsto R(v,w,v,w)\) is a polynomial of degree at most two in each of the eight coordinates. If it vanishes identically, take \(v=e_i,w=e_j\) to read off the bivector diagonals. Take \(v=e_i,w=e_j+e_k\) to get the entries with a common index. Of the three disjoint-pair entries, write \(X=B_{01,23},Y=B_{02,13},Z=B_{03,12}\). The choices \((e_0+e_2,e_1+e_3)\) and \((e_0+e_1,e_2+e_3)\) give \(2(X-Z)\) and \(2(Y+Z)\) after the other entries vanish. Together with \(X-Y+Z=0\), this gives \(B=0\).

Consequently the coefficient rows from any nonempty open set of admissible pairs span the full 20-dimensional space. To select a rational basis, put a rational coordinate box inside the open set and choose three distinct rational values for each coordinate. If a tensor annihilates the resulting finite grid, iterated univariate interpolation makes its polynomial identically zero. Exact elimination then selects 20 independent rows. A smaller general spanning grid uses \(v=(1,a)\), \(w=(3,b)\) with each of the six coordinates of \(a,b\) in \(\{-1/2,0,1/2\}\). It is strictly timelike in all three directions since \(|a|^2,|b|^2\le3/4\) and \(|b-a|^2\le3\). Interpolation proves vanishing on the slice \(v^0=1,w^0=3\), and separate degree-two homogeneity in \(v,w\) extends that identity to all nonzero time components and then, by continuity, to all pairs.

## Finite scale and bounded error

For measured squared proper time \(\widetilde{\tau}^2_h\) with absolute error at most \(\varepsilon\), use
\[
q(h)=3\,\frac{\widetilde{\tau}^2_h+h^2\eta(d,d)}{h^4}.
\]
The exact leading coefficient is recovered from noiseless shrinking probes as \(\lim_{h\downarrow0}q(h)\). At one finite scale the component error after applying \(A^{-1}\) is \(O(h+\varepsilon/h^4)\). Reading each pair at both \(h\) and \(h/2\) allows the estimate \(2q(h/2)-q(h)\), with cancellation of the term linear in \(h\). The maximal noise contribution to a row after cancellation is \(3(2\cdot16+1)\varepsilon/h^4=99\varepsilon/h^4\). Thus the 40 readings on the same 20 directions give a component error in maximum norm of at most
\[
\tfrac{27}{32}\bigl(C h^2+99\varepsilon/h^4\bigr),
\]
for some geometry-dependent \(C\) bounding the Taylor remainders of the finite design. As \(\varepsilon\) tends to zero, \(h\) of order \(\varepsilon^{1/6}\) gives \(O(\varepsilon^{1/3})\) when both scales lie in the supplied neighborhood. The replay supplies synthetic squared-time coefficients for a tensor with all 20 entries nonzero. It checks exact quintic cancellation and uses explicit bounded errors to attain the stated noise factor. The tensor reconstruction at a single finite scale retains higher-order geometric terms.

## Curved interval control

In unit de Sitter spacetime realized as \(\langle X,X\rangle=1\) in ambient signature \((-++++)\), the timelike normal exponential is \(\exp_p(hv)=p\cosh(ha)+v\sinh(ha)/a\), where \(a^2=-\eta(v,v)\). This follows from the hyperboloid geodesic in the plane spanned by \(p,v\). The ambient inner product of two nearby timelike-separated points equals \(\cosh \tau_h\) by the same geodesic formula based at the first point. For pair \((0,7)\) above one has \(\eta(v,v)=-1\), \(\eta(w,w)=-16\), \(\eta(v,w)=-8\), and \(\eta(d,d)=-1\). The inner product gives
\[
\cosh \tau_h=\cosh h\cosh(4h)-2\sinh h\sinh(4h)
=\tfrac12\bigl(3\cosh(3h)-\cosh(5h)\bigr).
\]
Expanding this expression through order six gives \(\tau_h^2=h^2-16h^4-16h^6+O(h^8)\). The Gauss equation for the unit spacelike normal gives sectional numerator \(R(v,w,v,w)=\eta(v,v)\eta(w,w)-\eta(v,w)^2=-48\). The measured proper-time quartic term is therefore \(R(v,w,v,w)/3=-16\), fixing the sign in the convention used above.
