# Delayed spectral identification in nonlinear radiation histories

Use the exact flat continuum radiation geometry with the mixed incoming infrared state, fixed renormalization and ordinary classical radiation. Choose two admissible velocity spectra \(f\) and \(f+\varepsilon g\) from the equal-stress construction. Their vacuum parts agree, and their conformal Wick-square difference on the unperturbed geometry satisfies \(J[g]=H'\), where \(H\) is the odd extension of a smooth positive-lag bump supported in \([a,b]\subset(0,\eta_0)\), with \(a>0\). The even function \(J[g]\) vanishes on \([-a,a]\) and outside \([-b,b]\). Also \(\int_0^\infty g(k)\,dk=0\), so the incoming conformal energy and stress agree on the exact late radiation background. [Equal-stress spectral perturbation](https://github.com/the-omega-institute/trureturing-experiments/blob/e7fd95aa1f5564bf1703f6fbc5f78c76dc5e660f/experiments/quantum-geometry/radiation-equal-stress-distinct-response/README.md)

Set \(i\ge\eta_0\) and \(i-a\ge b\). Take any common smooth positive trial scale factor that agrees with the radiation geometry up to \(i\). We will show that the full propagated stress of the two states agrees through \(i+a\), including all powers of the conformal potential \(Q=a''/a\). In particular, for a common sufficiently small prescribed source the nonlinear causal metric trajectories also agree on this interval, or on their common observation interval if shorter. [Nonlinear causal constraint](https://github.com/the-omega-institute/trureturing-experiments/blob/b923cbcb493200148923529f98eaec84f6a4e1e1/experiments/quantum-geometry/radiation-nonlinear-causal-constraint/README.md)

## Mode support for a common metric history

The normalized velocity solution satisfies
\[
 y_k(t)=\frac{\sin(kt)}{k}
   +\int_i^t Q(s)\frac{\sin(k(t-s))}{k}y_k(s)\,ds .
\]
Set \(U_l=\tfrac12\mathbf1_{[-l,l]}(x)\,dx\) for \(l\ge0\). Its real Fourier transform is \(\sin(kl)/k\), including the limit at zero, and its total mass is \(l\). The Dyson terms for \(y_k(t)\) can be written as sine transforms of signed measures. Start with \(\mu_t^{(0)}=\delta_t\), and define
\[
 \mu_t^{(n+1)}=\int_i^t Q(s)\,(U_{t-s}*\mu_s^{(n)})\,ds .
\]
The integral is defined against continuous test functions. The integrands are weakly continuous on the finite triangle, by induction and continuity of translation on each test function. The symmetry of \(U_l\) implies that convolution by \(U_l\) multiplies the sine transform by \(\sin(kl)/k\). Each measure is supported in \([2i-t,t]\). Indeed, adding a shift in \([-(t-s),t-s]\) to the interval \([2i-s,s]\) gives precisely that same support bound. The total variation satisfies
\[
 \|\mu_t^{(n)}\|_{\rm TV}\le \|Q\|_\infty^n\frac{(t-i)^{2n}}{(2n)!}.
\]
For the induction, integrate \((t-s)(s-i)^{2n}/(2n)!\). Summing the finite measures gives \(y_k(t)=\int \sin(kr)/k\,d\mu_t(r)\), with the same support. The bounds and the smooth spectral decay justify integration at \(k=0\) and exchange of the remaining integrals on compact time intervals.

Using the identity for a product of two sines gives the exact Wick-square difference after transport, divided by \(\varepsilon\),
\[
 \int_0^\infty g(k)y_k(t)^2\,dk
 =\iint\left[J[g]\!\left(\frac{r+r'}2\right)
                -J[g]\!\left(\frac{r-r'}2\right)\right]
            d\mu_t(r)d\mu_t(r').
\]
For \(t\le i+a\) the first argument is at least \(2i-t\ge i-a\ge b\), and the absolute second argument is at most \(t-i\le a\). Both terms therefore vanish, including the endpoints. The result holds for each smooth trial metric on this interval. The curvature subtraction is common to both states. Their stress trace difference is the homogeneous wave operator applied to this Wick-square difference with the factor \(-1/2\). It vanishes, and stress conservation with the identical incoming energy gives zero density difference. The isotropic pressures then coincide as well.

## Consequences for nonlinear metric observations

Use the prescribed conformal energy source in the nonlinear causal equation for each state, with identical amplitude and initial data. The two stress functionals agree on each common smooth history through \(i+a\). The sufficiently small solutions of the two causal equations therefore solve the same problem on that interval. Local uniqueness implies that their scale factors agree throughout the common interval. When the source is silent until \(s_*\ge i\), the exact unperturbed geometry and incoming state persist up to \(s_*\) by the same uniqueness. The bound then applies with \(i\) replaced by \(s_*\). In particular the two entire metric histories agree through \(s_*+a\), when the observation extends that far.

For any \(R<s_*+\eta_0\), choose the lag bump in \((\max(0,R-s_*),\eta_0)\) and take the fixed source sufficiently late that \(s_*-a\ge b\), for example \(s_*\ge2\eta_0\). Cosine inversion and the positive infrared envelope yield distinct admissible spectra with the same late Wick square and energy. With sufficiently small common source amplitude the exact nonlinear histories are identical through \(R\). This lower bound on identification time concerns the full nonlinear trajectories, and adds to the observation obstruction obtained from the linearized constraint. [Identification in the linear response](https://github.com/the-omega-institute/trureturing-experiments/blob/f72d9b3a5981a32b07d90d568dd1c559f469aa33/experiments/quantum-geometry/radiation-trajectory-identification/README.md)

For this positive-lag perturbation the observation bound is sharp as the source amplitude tends to zero, in the following sense. Choose a nonzero nonpositive source and a sufficiently late start for the positive linear comparison. At each fixed (R>s_*+a) within a regular observation interval the derivatives at zero source amplitude of the two relative scale factors differ strictly, by the linear response ordering. The smooth dependence in the nonlinear fixed-point theorem then gives unequal full scale factors at that (R) for every sufficiently small nonzero common source amplitude. This statement does not require a uniform lower bound on the difference for (R) arbitrarily close to the first possible observation. [Strict ordering for the linear coefficients](https://github.com/the-omega-institute/trureturing-experiments/blob/e7fd95aa1f5564bf1703f6fbc5f78c76dc5e660f/experiments/quantum-geometry/radiation-equal-stress-distinct-response/README.md)

## Replay

The replay checks the support and total-mass recursion, and compares the covariance identity with an independent finite-frequency calculation. It also verifies the exact vanishing over the support rectangle for a compact lag fixture.

~~~sh
python3 -B ch39-radiation-nonlinear-observation-delay.py
~~~
