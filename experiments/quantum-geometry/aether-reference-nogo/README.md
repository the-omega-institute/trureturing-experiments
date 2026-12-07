# A low-wave-number obstruction for stress-free first-gradient references

For a rotation-invariant class of derivative-only clocks and rods coupled to Einstein–æther, positive normal time kinetics and zero reference stress impose a scalar stability obstruction. If the pure æther Friedmann denominator is positive, the flat reference vacuum has a negative scalar kinetic direction at all sufficiently small nonzero wave numbers. The result allows general clock, rod and strain couplings within the stated first-derivative action. [Research issue #1580](https://github.com/the-omega-institute/trureturing-experiments/issues/1580) · [Exact reference fixture](https://github.com/the-omega-institute/trureturing-experiments/pull/1575)

## Action class and background subtraction

Let \(X^0=T\), and write \(Z_A=w^\mu\partial_\mu X^A\) and \(B_{AB}=P^{\mu\nu}\partial_\mu X^A\partial_\nu X^B\) with normalized timelike \(w\) and spatial projector \(P\). The scalar reference action is \(\int \sqrt{-g}\,F(Z,B)\,d^4x\), with \(F\) twice continuously differentiable, independent of the undifferentiated reference values, and invariant under a common rotation of the three rod labels. The reference action contains no derivatives of \(g,w\). On the flat reference background \(T=t,X^I=x^I,w=\partial_t\),
\[
 Z_0=1,\quad Z_I=B_{00}=B_{0I}=0,\quad B_{IJ}=\delta_{IJ}.
\]
Rotation invariance makes \(F_{Z_I}=F_{B_{0I}}=0\); write \(F_0\) for the background action value. Independent variations of the time-time metric and spatial trace at fixed contravariant æther, using its off-shell normalization, show that zero reference stress implies
\[
 F_{Z_0}=F_0,\qquad F_{B_{IJ}}=\tfrac12 F_0\,\delta_{IJ}.
\]
Indeed one has \(\delta Z_0=h_{00}/2,\ \delta B_{IJ}=-h_{IJ}\), and \(\delta\sqrt{-g}=(\operatorname{tr}h_{ij}-h_{00})/2\). The other first variations either vanish or multiply the zero coefficients from rotation symmetry.

A nonzero \(F_0\) can be subtracted without changing the Euler equations. With \(B_{\rm R}=(B_{IJ})\) in a neighborhood where the projected rod gradients span the spatial directions, define
\[
 D(Z,B)=\sqrt{\det B_{\rm R}}\,
   \bigl(Z_0-B_{0I}(B_{\rm R}^{-1})^{IJ}Z_J\bigr).
\]
On the orientation branch of the background, \(\sqrt{-g}D\,d^4x=dT\wedge dX^1\wedge dX^2\wedge dX^3\). This follows by taking the determinant of the reference derivative matrix in the time-and-space frame of \(w\). The three spatial rod rows give the square root of the Gram determinant, and their Schur complement removes the spatial clock projection. The resulting four-form is exact, so \(\int \sqrt{-g}F_0D\,d^4x\) has zero variation with compactly supported perturbations. Subtraction leaves zero value and first derivatives except possibly \(F_{B_{00}}\). It preserves the \(Z\)-Hessian, since \(D\) is linear in \(Z\) at fixed \(B\). On the projected rank-three domain \(B_{00}=B_{0I}(B_{m R}^{-1})^{IJ}B_{J0}\), so any separate off-domain value of \(F_{B_{00}}\) only affects the representation of the quadratic spatial terms. [Material reference coordinates](https://arxiv.org/abs/gr-qc/9409001)

## Inertia of the scalar kinetic matrix

Take \(c_{13}=0\), \(\Delta=c_{14}>0\), \(M_P^2>0\), and \(2+3c_2>0\). At \(k>0\) fix the scalar spatial shear and the longitudinal covariant æther perturbation to zero. Keep lapse \(n\) and shift \(S\) in the action. Write \(\zeta,\theta,\chi\) for the scalar curvature perturbation, clock displacement, and longitudinal rod displacement. With the same Fourier convention as the explicit scalar calculation, the linear \(Z\) variations are \(\dot\theta-n\) and \(\dot\chi-S\). The \(B\) variations are spatial strain terms independent of lapse, shift and velocities. The remaining first derivative \(F_{B_{00}}\) contributes only a spatial clock-gradient term at quadratic order.

The rotational Hessian in \(Z\) has no clock–rod cross term and is isotropic on the rods. Let its clock and rod coefficients be \(h_0>0,h_{\rm R}>0\). Other terms in the reference Lagrangian couple the time residuals to field positions and leave the velocity Hessian after eliminating the auxiliary variables unchanged. The lapse equation gives the separated positive clock coefficient \(h_0 M_P^2 \Delta k^2/(h_0+M_P^2\Delta k^2)\). The scalar shift has coefficient \(H=h_{\rm R}-M_P^2 c_2 k^2\) and couples to the velocities through \(M_P^2(2+3c_2)k\,\dot\zeta-h_{\rm R}\dot\chi\). Eliminating it gives
\[
 K_{\zeta,\chi}=
 \begin{pmatrix}-M_P^2(6+9c_2)&0\\0&h_{\rm R}\end{pmatrix}
 -\frac{1}{H}\begin{pmatrix}M_P^2(2+3c_2)k\\-h_{\rm R}\end{pmatrix}
 \begin{pmatrix}M_P^2(2+3c_2)k&-h_{\rm R}\end{pmatrix}.
\]
In particular
\[
 \det K_{\zeta,\chi}=-\frac{h_{\rm R}M_P^4(4+6c_2)k^2}{H}.
\]
For sufficiently small nonzero \(k\), \(H>0\). Thus positive \(2+3c_2\) gives a negative determinant and one negative kinetic direction on the scalar gauge quotient. The kinetic test does not require any sign assumption on the reduced potential. The same determinant vanishes at \(2+3c_2=0\). [Explicit lapse and shift reduction](https://github.com/the-omega-institute/trureturing-experiments/pull/1578)

Accordingly, strict scalar kinetic positivity at every small nonzero wave number requires \(2+3c_2<0\) within this class. The pure æther homogeneous coupling then has the opposite sign to the positive bare \(G\), through \(G/[1+(c_{13}+3c_2)/2]\). The result concerns the kinetic block of a flat stress-free reference configuration and the homogeneous coefficient of the pure æther sector. Couplings with derivatives of the metric or æther, or backgrounds with nonzero reference stress, lie outside the premises. [Positive-energy flat branch](https://github.com/the-omega-institute/trureturing-experiments/pull/1579) · [Foster and Jacobson, homogeneous coupling](https://arxiv.org/abs/gr-qc/0509083)

~~~sh
python3 ch39-aether-reference-nogo.py
~~~
