# Metric calibration from marked plane-wave transport and clocks

On a marked four-dimensional vacuum plane wave, a full tangent connection with two independent null-rotation directions leaves two constant metric parameters. Two marked geodesic clocks determine those parameters exactly when their squared sensitivities are linearly independent. A marked example has identical transports and one identical clock reading under two metrics, while a second Ramsey clock distinguishes them. [Research issue #1221](https://github.com/the-omega-institute/trureturing-experiments/issues/1221) · [Brinkmann geometry and holonomy](https://arxiv.org/abs/1306.0120)

## Compatible metrics

Use the mostly-plus convention and the plane-wave metric
\[
 g=-2\,du\,dv+dx_1^2+dx_2^2+x^{\mathsf T}K(u)x\,du^2,
\]
where \(K\) is symmetric and trace-free. Work on a connected coordinate region with fixed tangent labels. Supply its tangent Levi-Civita connection \(\nabla\) and suppose its loop transports at one base point include null rotations in two independent directions of the transverse plane. The constant nonflat profile \(K=\operatorname{diag}(1,-1)\) realizes this condition by transverse rectangles with two independent screen offsets. [Marked rectangle transport](../ppwave-holonomy-memory/README.md)

In a null frame \((\ell,e_1,e_2,k)\) with \(\ell=\partial_v\), \(du(k)=1\) and \(g(\ell,k)=-1\), such transports have the form
\[
 T(a)\ell=\ell,\quad T(a)e_i=e_i+a_i\ell,\quad
 T(a)k=k+a_1e_1+a_2e_2+|a|^2\ell/2 .
\]
They compose by adding \(a\). Any metric \(M\) with that connection is parallel and preserved by each base-point loop. The powers of each supplied loop are \(T(na)\) for all integers \(n\). The entries of \(T(ta)^{\mathsf T}M T(ta)-M\) are polynomials in \(t\) vanishing at all integers, so \(M\) is preserved along each full one-parameter subgroup.

Differentiate preservation at zero. The generator \(N(a)\) sends \(\ell\) to zero, \(e_i\) to \(a_i\ell\), and \(k\) to \(a_1e_1+a_2e_2\). Since the two independent \(a\)'s span the screen, the identity
\[
 M(N(a)X,Y)+M(X,N(a)Y)=0
\]
holds for every transverse \(a\). Taking \((X,Y)=(\ell,e_i),(\ell,k),(k,k),(e_i,k)\) in turn gives
\[
 M(\ell,\ell)=M(\ell,e_i)=M(k,e_i)=0,\qquad
 M(e_i,e_j)=-M(k,\ell)\delta_{ij}.
\]
The remaining nondegenerate Lorentzian forms of index one are \(M=\alpha g+\beta\,du^2\) at the base point, with \(\alpha=-M(\ell,k)>0\) and \(\beta=M(k,k)\). The covector \(du=-g(\ell,\cdot)\) is parallel. Thus the same constant combination defines a parallel nondegenerate metric on the region, and connectedness plus parallel transport extends the base-point equality everywhere. Conversely, every such combination has the given connection by the uniqueness of the torsion-free metric connection. Every metric in the family has the same curvature endomorphism and Ricci tensor. Consequently they are all vacuum in this example.

The metrics even admit local unmarked coordinate equivalences. The pullback by \((u,v,x)\mapsto(u,\alpha v-\beta u/2,\sqrt\alpha\,x)\) sends \(g\) to \(\alpha g+\beta du^2\). This transformation changes the supplied tangent or path labels for a nontrivial parameter change. The ambiguity concerns comparisons at the same marks.

## Clock sensitivity and exact example

Use a common affine-parameter interval of length one. For a marked geodesic tangent \(X_i\), set \(U_i=-g(X_i,X_i)\) and \(V_i=du(X_i)^2\). Their values are constant along the geodesic. When the clock is timelike for the metric in question, its squared proper time is
\[
 t_i^2=\alpha U_i-\beta V_i.
\]
One timelike clock gives one linear equation with nonzero coefficients. At a feasible metric, small parameter variations along this equation preserve its timelike reading and index one. Two clocks determine the metric exactly when \(U_1V_2-U_2V_1\ne0\). With zero determinant the constraints have rank one, and the same local ambiguity remains. Here the reference \(g\) names a basis for the two-dimensional space of compatible metrics. A transport-based calculation could choose another basis of invariant forms, in which the criterion is the same rank-two test.

Take \(K=\operatorname{diag}(1,-1)\) and mark the central geodesics \(x=0\) with tangents \(X_1=\partial_u+\partial_v\) and \(X_2=\partial_u+2\partial_v\). These are affinely parametrized since the transverse force vanishes on the central line. The sensitivity pairs are \((2,1)\) and \((4,1)\). Both \(g\) and \((7/2)g+5\,du^2\) give first reading \(t_1^2=2\). Their second readings are \(t_2^2=4\) and \(t_2^2=9\). Thus all transports and the first clock agree, and the second proper time changes from \(2\) to \(3\).

Under the calibrated unit-gap proper-time Hamiltonian, the single-pass pure equatorial Ramsey record acquires a relative phase. The first record is identical for the two metrics. The second differs in phase by one radian, giving pure-state trace distance \(\sin(1/2)>23/48\). The equal-prior optimal mean discrimination error is consequently less than \(25/96\). To recover a continuous proper-time value from repeated Ramsey readings, a phase-unwrapping interval or further calibrated gaps are needed. The exact linear inversion above uses the proper times after that phase calibration. [Proper-time clock channel and calibration](../ramsey-timelike-curvature/README.md)

## Exact replay

The script verifies the dimension of the common invariant space over the rationals, the calibration rank with each clock alone and the pair, both parameter reconstructions, and the lower bound on distinguishability.

~~~sh
python3 experiments/quantum-geometry/parallel-clock-calibration/ch39-parallel-clock-calibration.py
~~~
