# Angular delay of scalar–transport coincidence

The tuned rotating material reference has a local coincidence surface in ray phase space. Starting at its tuned cell and rotating the initial scalar wave direction by a small angle delays scalar–transport coincidence by a positive quantity quadratic in that angle. The curvature of the crossing surface is fixed at leading order by the exact initial material acceleration. [Research issue #1878](https://github.com/the-omega-institute/trureturing-experiments/issues/1878)

## Crossing surface on the exact positive-pressure solution

Fix a sufficiently small positive matter amplitude \(a\) and pressure ratio \(0<w<1\) of the rotating periodic branch. In the Gaussian chart of its local smooth solution, denote the selected initial point by \(x_0\). The fluid drift there has physical speed \(c_s=\sqrt7/5\) along \(e_x\). The initial æther is aligned and the geometric scalar characteristic is isotropic in the orthonormal physical frame. Its positive physical speed is \(c_s\). The exact initial ray calculation gives
\[
 g(a,w)=\frac{(1-c_s^2)c_s(wK-H_x)}{1-wc_s^2}>0,
 \qquad
 g(a,w)\ge \frac{9\sqrt7}{250}K_0.
\]
Here \(K,H_x\) are the trace and directional expansion of the corrected initial slice and \(K_0>0\) is the corresponding vacuum trace. The initial derivative of the normalized scalar-minus-transport speed is \(-g(a,w)\) on the aligned ray. [Initial detuning calculation](https://github.com/the-omega-institute/trureturing-experiments/tree/608a3466c4bb6d109ee730fa9e15a0fdbd76e4b2/experiments/quantum-geometry/initial-drift-detuning)

Use the physical positive-frequency scalar Hamiltonian in the neighborhood of this characteristic, with coordinate time as ray parameter. The scalar root of the geometric principal symbol is separated from all other roots of its own block at the aligned value. Its smooth local continuation and the nonzero spatial covector give a smooth Hamilton flow. The matter principal block is separate in the first-order geometric and Euler description, so the coincidence with the material transport speed leaves this geometric ray defined. Write \(\Delta(t;y,\xi)\) for the difference between the scalar phase speed and the projected material drift along the scalar ray with initial point \(y\) and initial covector \(\xi\), measured in the instantaneous Gaussian orthonormal frame. This is the characteristic frequency difference divided by the physical norm of the spatial covector. It is homogeneous of degree zero in positive rescalings of \(\xi\).

At the aligned reference ray \((x_0,\xi_0)\), \(\Delta(0;x_0,\xi_0)=0\) and \(\partial_t\Delta=-g(a,w)<0\). The implicit function theorem gives a neighborhood of initial ray parameters and a unique smooth small time
\[
 t_\times(y,\xi)\quad\text{with}\quad \Delta(t_\times;y,\xi)=0.
\]
By continuity the derivative is bounded away from zero there, after shrinking this neighborhood at fixed \(a,w\). The speed difference has a simple zero along every ray in that neighborhood. No uniform neighborhood in the cold limit is needed for this assertion.

## Angular Hessian

At the fixed initial point \(x_0\), parameterize the nearby unit initial covectors by an orthonormal tangent vector \(u\) in the two-plane perpendicular to \(e_x\). Use
\[
 e(u)=\sqrt{1-|u|^2}\,e_x+u,\qquad |u|<1 .
\]
The initial physical scalar speed is exactly \(c_s\), while the projected material transport is \(c_s\sqrt{1-|u|^2}\). Hence
\[
 \Delta(0;x_0,e(u))=c_s(1-\sqrt{1-|u|^2})
                    =\tfrac12 c_s|u|^2+O(|u|^4).
\]
The first derivative of \(t_\times\) in \(u\) vanishes at the reference ray. Twice differentiating its defining equation at \(u=0\), all terms containing the first derivative of \(t_\times\) vanish. This gives the exact angular Hessian
\[
 \partial_u^2 t_\times(x_0,0)=\frac{c_s}{g(a,w)} I_2.
\]
In particular, \(t_\times(x_0,u)=c_s|u|^2/(2g(a,w))+O(|u|^3)\). The constant in the remainder may depend on the fixed positive-pressure solution. The coefficient of \(|u|^2\) has the cold initial-coefficient limit
\[
 \lim_{a,w\to0^+}\frac{c_s}{2g(a,w)}
   =\frac{25}{18K_0}.
\]
For sufficiently small nonzero \(u\) the crossing lies to the future of the tuned aligned crossing. Equivalently, at a small positive time, the initially tuned angular neighborhood has a coincidence contour of angular radius \(\sqrt{2g(a,w)t/c_s}\) to leading order. This describes the intersection in initial covector labels, and does not require the ray positions at that time to coincide.

The crossing surface depends on wave direction as well as position. The common crossing graph hypothesis of the spatially varying three-field model is therefore a separate restriction. A microlocal normal-form estimate in the full direction-dependent phase space and uniform development as pressure tends to zero remain open.

## Replay

The exact rational fixture checks the dimensionless Hessian coefficient, the cold ratio, and the initial cosine-angle identity using a rational chart of the unit sphere. A toy linear detuning calculates the leading time delay for the fixed initial ray parameters.

~~~sh
python3 -B ch39-angular-drift-crossing.py
~~~
