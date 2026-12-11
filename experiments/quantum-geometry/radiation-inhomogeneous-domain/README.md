# Guarded propagation of equal radiation states on inhomogeneous trials

Fix a pair of pure Hadamard states of the massless minimally coupled scalar from the arbitrary finite-horizon construction. Their background geometry is the exact flat radiation solution. Choose their background deadline \(T'>s_*\), where \(s_*\) is the observation onset, and write \(\Sigma=\{t=s_*\}\). Their local Weyl restrictions agree in \(s_*<t<T'\), \(|x|<T'-t\). On a common prescribed spatially inhomogeneous metric, the states still agree wherever their past footprints on \(\Sigma\) lie inside the original agreement ball. [Pure radiation pair](https://github.com/the-omega-institute/trureturing-experiments/blob/329be39f19c6e937cbc2a7ff0adf209e36c7f883/experiments/quantum-geometry/radiation-pure-arbitrary-horizon/README.md) · [Local Weyl observations](https://github.com/the-omega-institute/trureturing-experiments/blob/5506ac4fd1383770671a20622a3280fcf7836800/experiments/quantum-geometry/radiation-causal-weyl-observation/README.md)

## Propagate the double Cauchy data

Choose an open ball \(B=B_R\subset\Sigma\) with \(R<T'-s_*\). The two incoming two-point functions have smooth difference since they are Hadamard and have the same commutator. Equality of the centered quasifree states on the open background cone gives equality of their two-point distributions there by differentiation and polarization of Weyl expectations. For each pair in \(B\times B\), there are open product neighborhoods above \(\Sigma\) inside the cone. Taking limits of the smooth difference and its derivatives to \(\Sigma\times\Sigma\) gives
\[
 w|_{B\times B}=\nabla_n w|_{B\times B}=\nabla_{n'}w|_{B\times B}
   =\nabla_n\nabla_{n'}w|_{B\times B}=0.
\]
Here \(n,n'\) denote the future unit normals in the two variables. A strictly interior ball suffices for this argument without any extension of the state equality beyond the cone.

Let \(g\) be a smooth globally hyperbolic trial metric with \(\Sigma\) a spacelike Cauchy slice. Assume that \(g\) agrees with the background on an open incoming collar of \(\Sigma\). Use the common Cauchy evolution of \(\Box_g\) in each variable to carry the two incoming states onto the trial metric. The symplectic Cauchy map preserves positivity and the commutator. The Hadamard condition holds on the collar and propagates along the smooth normally hyperbolic equation. Thus the transported difference \(w_g\) is a smooth bisolution with the same four traces on \(B\times B\). [Cauchy solution map and finite propagation, §3.2](https://arxiv.org/abs/0806.1036) · [Hadamard propagation](https://doi.org/10.1007/BF02199503)

Write \(O_g\) for the interior of the future domain of dependence \(D_g^+(B)\). For each fixed second variable on \(B\), the functions of the first variable obtained by taking the second-variable restriction and normal derivative each solve \(\Box_g u=0\). Both have zero initial value and zero normal derivative on \(B\) by the four traces. Cauchy uniqueness for the domain of dependence makes both functions zero on \(O_g\). For every fixed first variable there, these are now zero Cauchy data in the second variable. A second application of the same uniqueness gives \(w_g=0\) on \(O_g\times O_g\). In particular this product contains an open neighborhood of the diagonal over every compact observation set in \(O_g\). Equivalently, a test supported in the future region can be carried back to Cauchy data with support in its past footprint on \(\Sigma\).

The two transported centered quasifree states agree on the Weyl observables with real spacetime tests supported in \(O_g\). Their mean stress difference is the coincidence limit of the local stress bidifferential operator on \(w_g\). Every derivative of the difference vanishes on the open product, so the limit vanishes in every tensor component. The Hadamard subtraction and local curvature counterterms cancel because the trial metric and renormalization prescription are common. Wick's rule also gives equal expectations of local Wick polynomials supported there. [Local Wick construction and finite renormalization terms](https://arxiv.org/abs/gr-qc/0103074)

## A uniform coordinate condition for trial families

Use a common time coordinate with temporal gradient and Cauchy slices, and write the metric as
\[
 g=-N^2dt^2+h_{ij}(dx^i+\beta^i dt)(dx^j+\beta^jdt).
\]
Let a family of such metrics have uniform bounds \(h\succeq a_0(t)^2m(t)\,\mathrm{Id}\), \(N/a_0(t)\le N_+(t)\), and \(|\beta|\le \beta_+(t)\) in the cylinder \(s_*\le t\le t_1, |x|\le R\), with \(a_0(t)=At\), \(N>0\), and \(m(t)>0\). The Euclidean norm uses the displayed coordinates. A causal curve parametrized by \(t\) has \(|\dot x+\beta|_h\le N\), hence
\[
 |\dot x|\le V(t)=\beta_+(t)+N_+(t)/\sqrt{m(t)}.
\]
An event at \((t,x)\) with \(|x|+\int_{s_*}^t V(u)du<R\) lies in \(O_g\). A past causal curve from this event that reaches the cylinder wall before \(\Sigma\) would contradict the integrated bound up to its first exit. Every past inextendible causal curve meets the Cauchy slice, so its intersection lies strictly in \(B_R\). For a compact observation set in \(t>s_*\), the uniform condition is
\[
 \sup_{(t,x)\in K}\left[|x|+\int_{s_*}^t V(u)du\right]<R.
\]
It gives an open common neighborhood of \(K\) for all trials. A compact smooth family on the closed cylinder with positive lapse and positive spatial metric has finite uniform choices for these bounds. A strict inequality for a set of chosen bounds persists under small uniform changes of the coefficients on the cylinder, while retaining the smooth metric and Cauchy hypotheses. An observer can use an arbitrarily late \(T'\) in the pure-state construction when a larger initial ball is needed for a prescribed bounded observation family.

## Semiclassical residual on a shared trial

For every guarded trial \(g\), the local geometric residual and prescribed classical stress are common when the geometric couplings and classical sources are common. Equality of the quantum mean stresses therefore gives equality of the two state-dependent semiclassical residuals on the guard, evaluated on the same metric. In particular, if a guarded metric satisfies the equations there for one incoming state, it satisfies them there for the other. The statement is conditional on such a metric. The nonlinear inhomogeneous evolution and its constraints require a separate well-posedness result. [Finite-interval homogeneous semiclassical problem](https://github.com/the-omega-institute/trureturing-experiments/blob/b923cbcb493200148923529f98eaec84f6a4e1e1/experiments/quantum-geometry/radiation-nonlinear-causal-constraint/README.md)

## Exact finite propagation in a curved trial

Use coordinates \((t,x,y,z)\) on \(t>-1\), set \(a(t)=1+t\), and take a smooth step \(\sigma\) that is zero for \(t\le1/4\), one for \(t\ge3/4\), and satisfies \(\sigma(t)+\sigma(1-t)=1\) on \([0,1]\). Let \(B(t)=\tfrac12\int_0^t\sigma(u)du\) and \(X=x+B(t)\), so for \(t\ge1\), \(B(t)=t/2-1/4\). In the optical coordinate \(X\) the metric is
\[
 g=a(t)^2[-dt^2+dX^2+e^{2q(t,X)}dy^2+e^{-2q(t,X)}dz^2],
 \qquad q(t,X)=(\log 2)\sigma(t)\sin X.
\]
It is the flat radiation background for \(t\le1/4\) and its smooth lapse and spatial speeds on bounded time intervals make the slices Cauchy. On \(t\ge1\) the scalar curvature is \(-2a^{-2}(\partial_X q)^2\), which is nonzero on an open region. This follows by summing the base and fiber terms of the Ricci scalar for the two one-dimensional warps with logarithms \(q,-q\), then using \(a''=0\) for the conformal factor. The transverse determinant of the conformal metric is one. For a field independent of \(y,z\), \(\Box_g(\chi/a)=a^{-3}(-\partial_t^2+\partial_X^2)\chi\). Its exact solution can be computed by d'Alembert's formula even though the spacetime has nontrivial transverse geometry.

Take the physical classical solution \(\phi=\chi/a\) with conformal initial data \(\chi(0,X)=b(X)\), \(\partial_t\chi(0,X)=0\), where
\[
 b(X)=(X-2)\theta(2(X-2))\theta(2(4-X)),
\]
where \(\theta(u)=\sigma(1/4+u/2)\) is a smooth step from zero at \(u=0\) to one at \(u=1\), strictly positive in between. The support is in \([2,4]\), with \(b(X)=X-2\) on \([5/2,7/2]\). Add the smooth positive bisolution \(w_g=\phi\otimes\phi\) to the two-point function of a Hadamard reference state on the trial. This gives a centered quasifree fixture pair. Its four ordinary and normal Cauchy traces agree on the ball of radius two in \(t=0\), since both initial data vanish on its interior. For a plane field the exact solution is
\[
 \chi(t,X)=\tfrac12[b(X+t)+b(X-t)].
\]
On the spatial origin the common-ball guard certifies equality at least for \(t<4/5\), since \(N=a\), \(h\succeq a^2\mathrm{Id}/4\), and \(|\beta|\le1/2\). The propagated field remains zero through \(t=3/2\), when \(X+t=2\). Immediately after that time the left edge of the initial nonzero data enters the past footprint along a null curve. At \(t=15/8\), \(X+t=41/16\) and \(X-t=-19/16\), giving \(\chi=9/32>0\) and \(\chi_t=\chi_X=1/2\) in optical coordinates. In particular the diagonal covariance difference is positive. The minimally coupled energy difference in the unit normal frame is \(\tfrac12[(n\phi)^2+a^{-2}(\partial_X\phi)^2]>0\) there. The optical shift explains why the signal reaches the origin before the unit-speed estimate in the original \(x\) coordinate would suggest.

## Replay

Run `python3 -B ch39-radiation-inhomogeneous-domain.py`. The companion checks the measured Cauchy traces, characteristic support and the Weyl covariance and local energy readouts for the exact fixture. For immutable inputs, pass the pure phase and local Weyl README paths in that order.
