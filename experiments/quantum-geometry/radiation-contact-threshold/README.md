# The global contact threshold of the exact viscosity trace

Fix a positive scalar momentum amplitude \(\delta>0\) in the exact flat planar marked ADM radiation slice. For each \(X>0\), let \(w_X=\delta\cos\theta-y_X\) be the unique periodic solution of the proper viscosity trace equation. The only possible corner is at \(\theta=0\). Write
\[
 t=\frac{\delta}{\sqrt{9+\delta^2}},\qquad
 \Gamma(X)=\delta-\sqrt{9+\delta^2}-w_X(0).
\]
There is a unique threshold \(X_c(\delta)>0\) with \(\Gamma(X)=0\) for \(0<X\le X_c(\delta)\) and \(\Gamma(X)>0\) for \(X>X_c(\delta)\). The latter regime has a nonzero corner. The gap is continuous, increases strictly where positive, and tends to \(2\delta\) at large \(X\). The explicit bounds below constrain \(X_c\), and the certified nonlocal corner at \(\delta=9/2\) places it strictly below the local Hessian threshold. [Periodic viscosity trace](https://github.com/the-omega-institute/trureturing-experiments/pull/2401) · [Nonlocal corner](https://github.com/the-omega-institute/trureturing-experiments/pull/2403)

## Parameter dependence

In the half-cycle coordinate \(s=\pi-\theta\) write \(b_X(s)=w_X(\pi-s)\), \(c_s=\delta\cos(\pi-s)\). The initial value problem is
\[
 b_X(0)=m=-\delta-\sqrt{9+\delta^2},\qquad
 b_X'(s)=X^{-1/2}\,q(c_s,b_X(s)),
\]
where \(q=H_{1,+}^{-1}(\max(9,G(c_s-b)-c_s^2))\). This is continuous and nonnegative, and decreases with \(b\). The upper profile \(b_*(s)=c_s-\sqrt{9+c_s^2}\) is independent of \(X\). All solutions satisfy \(m\le b_X(s)\le b_*(s)\), with strict separation from the upper profile on the open half-cycle. Thus \(q>0\) there.

For \(X_1<X_2\) the derivative coefficient in the problem for \(b_{X_1}\) is larger. Since \(q\ge0\), the smaller solution is a subsolution for the larger-coefficient problem. Applying the differential inequality to the squared positive part with their common initial condition gives \(b_{X_2}\le b_{X_1}\). Equality at any interior point is impossible: the differentiable difference would have an interior minimum at zero, but its derivative at an equal value is
\[
               (X_1^{-1/2}-X_2^{-1/2})\,q>0.
\]
If the two profiles have the same endpoint value strictly below \(b_*(\pi)\), this argument gives a strictly positive left derivative of their nonnegative difference at its terminal zero, which is impossible. It follows that once \(\Gamma(X_2)>0\), every \(0<X_1<X_2\) satisfies \(\Gamma(X_1)<\Gamma(X_2)\).

On the compact barrier band let \(C_\delta\) be an upper bound for \(q\). Using that \(q\) decreases with \(b\) gives the quantitative estimate
\[
 \sup_{0\le s\le\pi}|b_{X_1}(s)-b_{X_2}(s)|
       \le \pi C_\delta |X_1^{-1/2}-X_2^{-1/2}|.
\]
This proves continuity on \(X>0\). Also \(0\le b_X-m\le\pi C_\delta/\sqrt X\), so \(\Gamma(X)\to 2\delta\) as \(X\to\infty\).

## A sufficient contact subsolution

Put \(c=\delta\cos\theta\), \(y_*=\sqrt{9+c^2}\), and \(w_*=c-y_*\). Consider the smooth lower profile
\[
                    l=w_*-\tfrac{\delta}{2}\sin^2\theta .
\]
For the radiation constitutive law \(R(z)=12\lambda-3\lambda^{-2}\) and \(z=\lambda^2-\lambda^{-1}\), we have \(R'(z)=6/\lambda\le6\), so \(H_X(p)-9\le Xp^2/6\). The derivative of \(l\) is
\[
       l'=-\delta\sin\theta\left(1+\cos\theta-
                         \frac{\delta\cos\theta}{y_*}\right).
\]
The bracket is nonnegative and bounded by
\[
 B_\delta=\max\left\{2-t,\
        1+\big[1-(3/\delta)^{2/3}\big]_+^{3/2}\right\}<2.
\]
Indeed, for \(x=\cos\theta\in[0,1]\) the bracket \(1+x-\delta x/\sqrt{9+\delta^2x^2}\) is convex and its maximum is \(2-t\). For the negative half substitute \(v=-x\in[0,1]\). The bracket becomes \(1-v+\delta v/\sqrt{9+\delta^2v^2}\). Its derivative is \(-1+9\delta/(9+\delta^2v^2)^{3/2}\). When \(\delta\le3\) its maximum is one, and when \(\delta>3\) the unique interior maximum is \(1+[1-(3/\delta)^{2/3}]^{3/2}\).

Since \(c-l=y_*+\delta\sin^2\theta/2\ge3\), the increase in the squared trace relative to \(y_*^2\) is at least \(3\delta\sin^2\theta\). Therefore
\[
 F_X(\theta,l,l')\le
       \left(\frac{X\delta^2B_\delta^2}{6}-3\delta\right)\sin^2\theta .
\]
For \(X\delta\le18/B_\delta^2\), this is nonpositive and \(l\) is a classical subsolution. Comparison yields \(l\le w_X\le w_*\), and \(l(0)=w_*(0)\) forces zero gap.

This also gives continuity of the gap at the formal parameter value \(X=0\), where the algebraic profile solves the equation and the gap is zero.

## The threshold and its nonlocal bound

For every \(\delta>0\) the zero set of \(\Gamma\) is a nonempty initial interval by monotonicity and the subsolution. It is closed by continuity, and bounded by the large-\(X\) limit. Thus the endpoint \(X_c(\delta)\) belongs to the contact set and is unique. The forced-corner theorem at negative Hessian discriminant gives the upper bound
\[
       \frac{18}{\delta B_\delta^2}\le X_c(\delta)
                    \le \frac{3}{2t(1-t)} .
\]
The criterion is about differentiability at the reflection point. Contact gives \(C^1\) there by the half-cycle formula. Higher derivatives can face separate compatibility conditions.

At \(\delta=9/2\), the exact rational nonlocal certificate gives \(\Gamma(10)>1/50\). By continuity \(X_c(9/2)<10\), whereas the local Hessian upper bound \(3/[2t(1-t)]\) is greater than 10. The two thresholds are strictly separated for this family.

## Replay

    python3 -B ch39-radiation-contact-threshold.py

The script imports the adjacent viscosity trace solver, checks its SHA-256, and samples the monotonic contact gap at fixed amplitudes \(1/2,\sqrt3,9/2\). For a standalone copy pass the solver's path. The discrete gap values at 2048 cells are ordered, with small positive finite-mesh errors even in the analytic contact zone. The large-\(X\) gaps approach \(2\delta\), as predicted by the exact comparison estimate. The analytic proof identifies the continuous threshold and the nonlocal certificate establishes its strict separation from the local bound at \(9/2\).
