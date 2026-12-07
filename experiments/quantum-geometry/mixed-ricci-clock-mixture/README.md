# Mixing clock directions preserves velocity dependence

A classical probability mixture of independent clock directions leaves the proper-time TT rate velocity dependent. With finite fourth moments, the averaged rate is strictly geodesically convex on the future velocity hyperboloid and has a unique minimizing velocity. Its minimum is zero exactly for a single clock direction. [TT emission rate](https://github.com/the-omega-institute/trureturing-experiments/pull/1541) · [Research issue #1548](https://github.com/the-omega-institute/trureturing-experiments/issues/1548)

## Proper-time factor

Use Minkowski signature \((-+++)\). Let \(u=p/M\) be the future unit four-velocity of the incoming heavy scalar, let \(n\) be the future unit four-velocity of the clock, and write \(a=-u\cdot n\ge1\). The clock-frame energy is \(Ma\) and the squared clock-frame spatial momentum is \(M^2(a^2-1)\). Along the heavy trajectory, a unit heavy proper-time interval is a clock-frame coordinate time interval of length \(a\). Thus the tree TT rate per unit heavy proper time is
\[
 \frac{\lambda_{\rm can}^2(M^2-m^2)^5}{3840\pi M^3}(a^2-1)^2.
\]
The direction \(n\) is the same data that specify the original vertex. This proper-time expression is unchanged under simultaneous Lorentz transformations of \(u\) and \(n\).

Take a Borel probability law \(\nu\) on the future unit hyperboloid with finite fourth moment of \(n^0\) in an inertial frame. The distribution is independent of the incoming momentum, and the canonical coupling and masses are fixed. For nonzero coupling and \(M>m>0\), velocity dependence is determined by
\[
 F(u)=\int [( -u\cdot n)^2-1]^2\,d\nu(n).
\]
The moment assumption bounds the result and its first two derivatives locally in \(u\). Indeed, in a bounded set of velocities each component of \(u\) and its local derivatives is bounded, while \(|\boldsymbol n|\le n^0\).

## Convexity and minimizer

On a unit-speed geodesic \(u(t)=u_0\cosh t+e\sinh t\), where \(u_0\cdot e=0\) and \(e\cdot e=1\), the relative factor satisfies \(a''=a\). The integrand's second derivative is
\[
 \frac{d^2}{dt^2}(a^2-1)^2
   =4\bigl[(3a^2-1)(a')^2+(a^2-1)a^2\bigr].
\]
It is positive whenever \(u(t)\ne n\). A nondegenerate geodesic segment can meet a fixed \(n\) at most once. Each integrand is strictly convex on every such segment, and integrating the strict inequality gives strict convexity for \(F\). With a distribution whose mass spans more than one point, the directional Hessian is positive at every velocity. If all mass is at a single \(n\), the Hessian vanishes at that velocity and the rate grows quartically with rapidity there.

The hyperbolic distance is \(\operatorname{arcosh}(-u\cdot n)\), so the integrand is \(\sinh^4 d(u,n)\). For some radius \(R\), the ball around a reference velocity \(o\) contains positive measure \(p_R\). At distance \(d(u,o)>R\), its contribution to \(F\) is at least \(p_R\sinh^4(d(u,o)-R)\) by the triangle inequality. Hence \(F\) tends to infinity as \(u\) escapes, and continuity and strict convexity give a unique minimizer. The minimum is zero exactly when \(\nu\) is supported at the minimizing velocity. A flat rate on an open velocity set is excluded by strict convexity.

This result uses classical sampling without momentum-dependent selection. Coherent clock superpositions and interacting clock dynamics remain open.

## Exact two-clock replay

Use equally weighted clocks \(n_\pm=(5/3,\pm4/3,0,0)\). Reflections about \(x=0\) and rotations in the transverse plane fix the distribution, so the unique minimizing velocity is \((1,0,0,0)\). Its rate factor is \(256/81>0\). The replay checks different factors for two equal-speed boosts and checks the anisotropy of the geodesic Hessian.

~~~sh
python3 ch39-mixed-ricci-clock-mixture.py
~~~
