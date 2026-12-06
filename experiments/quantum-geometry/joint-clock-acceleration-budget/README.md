# Joint proper-time and coordinate acceleration budgets for null shear

Run `python3 ch39-joint-clock-acceleration-budget.py` from this directory. The replay uses rational Taylor enclosures for the active branch of the optimum and verifies a strict gap from each separate upper bound. The calculation prescribes the Brinkmann geometry and permits controlled trajectories. It combines a fixed longitudinal displacement with clamped transverse tangents and a coordinate acceleration cap. [Experiment #1206](https://github.com/the-omega-institute/trureturing-experiments/issues/1206) · [Causal budget #1156](https://github.com/the-omega-institute/trureturing-experiments/pull/1156) · [Acceleration budget #1182](https://github.com/the-omega-institute/trureturing-experiments/pull/1182)

## Path constraints

Take the constant vacuum Brinkmann profile \(K=\operatorname{diag}(k,-k)\), \(k>0\), and motion in its defocusing axis \(x\) over \(0\le u\le 1\). The metric on these paths is \(-2\,du\,dv+dx^2+kx^2du^2\). Impose \(x(0)=x(1)=x'(0)=x'(1)=0\). Fix the common longitudinal displacement \(\Delta v\), a minimum constant proper-time rate \(\tau_0>0\), and the coordinate control cap \(|x''-kx|\le A\) with \(A\ge0\). For any such transverse path the constant-rate timelike lift exists precisely when
\[
 E(x)=\int_0^1 (x'^2+kx^2)\,du\le E_0=2\Delta v-\tau_0^2 .
\]
In that case \(v'=(\tau^2+x'^2+kx^2)/2\) with \(\tau^2=2\Delta v-E(x)\). The proper acceleration has magnitude \(|x''-kx|/\tau^2\), so the coordinate cap guarantees proper acceleration at most \(A/\tau_0^2\). The chosen bound on the coordinate control is held fixed as the path and its rate vary. [Matched-tangent transport #1172](https://github.com/the-omega-institute/trureturing-experiments/pull/1172)

Set \(t=u-1/2\), \(\omega=\sqrt{k}\) and \(T=-\partial_u^2+k\) with Dirichlet conditions. Use \(f=Tx\) as the control, so \(|f|\le A\). Clamping the first derivatives imposes the two moments \(\int f\cosh(\omega t)=\int f\sinh(\omega t)=0\). For each of those homogeneous solutions \(\psi\), integration by parts gives \(\int f\psi=[-x'\psi]_0^1\). The two independent boundary rows force \(x'(0)=x'(1)=0\). From now on write \(E(f)=\int fT^{-1}f\) for the same energy. It is a positive definite quadratic form since integration by parts recovers \(E(x)\). All integrals without limits run from \(0\) to \(1\).

For transport along path 1 followed by inverse transport along path 2, the signed relative Levi-Civita shear is \(z=k\int(x_1-x_2)=\int(f_1-f_2)\). The second equality uses the clamped first derivatives. The largest \(|z|\) is twice the optimum of \(\int f\) for one path, since opposite controls attain opposite one-path extrema and yield the same rate \(\tau\) and endpoint tangents. Piecewise smooth paths below are continuously differentiable, and their control cap holds on the smooth segments. [Causal transport convention #1156](https://github.com/the-omega-institute/trureturing-experiments/pull/1156)

## Sharp shear

Suppose \(A>0\). For \(0<c\le A\) define \(r_c\) and \(d_c\) by
\[
 (A+c)\sinh(\omega r_c)=A\sinh(\omega/2),\qquad d_c=1/2-r_c .
\]
The optimal family has \(f_c=c\) for \(|t|<r_c\) and \(f_c=-A\) for \(r_c<|t|\le1/2\). The switch condition cancels the hyperbolic cosine moment and evenness cancels the hyperbolic sine moment. Its solution \(x_c=T^{-1}f_c\) on the outer intervals is
\[
 x_c=\frac Ak\bigl(\cosh(\omega(1/2-|t|))-1\bigr).
\]
On the inner interval, \(x_c=c/k+D_c\cosh(\omega t)\) with \(D_c=-A\sinh(\omega d_c)/(k\sinh(\omega r_c))\) by derivative matching. These formulas follow from the clamped endpoint conditions and evenness of the Dirichlet solution. In particular, their values agree at the switches by the switch equation. Integrating \(f_c\) and \(f_c x_c\) gives
\[
 Z(c)=2\int f_c=4(cr_c-A d_c),\qquad
 E(c)=E(f_c)=\frac2k\left(c^2 r_c+A^2 d_c-\frac{A(A+c)}{\omega}\sinh(\omega d_c)\right).
\]
Both functions extend continuously by \(Z(0)=E(0)=0\).

To prove optimality for a given energy, first consider \(J_\mu(f)=\int f-\mu E(f)/2\) over the cap and the two moments. Set \(\mu=k/c\) and \(\nu=-\mu D_c\). The function \(\phi=1-\mu x_c-\nu\cosh(\omega t)\) vanishes on the inner interval. On the outer intervals \(T\phi=k+\mu A\) and both \(\phi\) and \(\phi'\) vanish at the switches. Hence
\[
 \phi(t)=-(1+A/c)\bigl(\cosh(\omega(|t|-r_c))-1\bigr)<0\quad\text{for }|t|>r_c.
\]
For any feasible \(f\) under the cap and moments, the exact difference is
\[
 J_\mu(f)-J_\mu(f_c)
 =\int\phi(f-f_c)-\frac{\mu}{2}E(f-f_c)\le0 .
\]
The integral is nonpositive since \(f_c=-A\) on the outer intervals. Positivity of \(E\) gives strict inequality unless \(f=f_c\) almost everywhere.

For \(0<c_1<c_2\le A\), denote \(F_i=\int f_{c_i}\), \(E_i=E(c_i)\) and \(\mu_i=k/c_i\). The two strict optimality inequalities give \(\mu_2(E_2-E_1)/2<F_2-F_1<\mu_1(E_2-E_1)/2\). Since \(\mu_1>\mu_2>0\), both \(E\) and \(Z\) increase strictly. Positive definiteness also gives \(E(c)>0\) for every \(c>0\). For \(0<E_0<E(A)\) there is a unique \(c\) with \(E(c)=E_0\). Its penalized optimality proves that \(f_c\) uniquely maximizes \(\int f\) under \(E(f)\le E_0\). The maximal \(|z|\) for the pair is \(Z(c)\), attained by \(x_c,-x_c\) up to ordering.

For \(E_0\ge E(A)\), the cap-only maximizer \(f_A\) is feasible. In fact the function \(1-\cosh(\omega t)/\cosh(\omega r_A)\) pairs with every feasible \(f\) to give \(\int f\) and has the same sign as \(f_A\) except at the switches. This proves uniqueness of the maximizer up to changes on a null set. The saturated maximal shear is \(Z(A)\) at every such budget. In both regimes the lift uses the same fixed \(\Delta v\) on both branches. When \(E_0>E(A)\) the saturated paths have \(\tau>\tau_0\) and still obey the fixed coordinate cap.

For \(E_0<0\) the path class is empty. For \(E_0\ge0\) with \(E_0=0\) or \(A=0\), the only transverse solution is \(x=0\). The available shear is zero.

## Smooth paths

When \(A>0\) and \(E_0>0\), strict uniqueness and the jumps in \(f_c\) preclude smooth attainment of either signed extreme. To approximate the positive extreme, choose a slightly smaller central level than its optimal \(c\), with strict energy slack. At that smaller level, still denoted by \(c\), use
\[
 f_\epsilon(t)=\frac{c-A}{2}+\frac{c+A}{2}\tanh((r_\epsilon^2-t^2)/\epsilon).
\]
This function satisfies the cap and the hyperbolic sine moment. The hyperbolic cosine moment is continuous and strictly increasing with \(r_\epsilon>0\). By dominated convergence, choosing fixed radii on either side of \(r_c\) gives opposite signs for small \(\epsilon\), and the moment root \(r_\epsilon\) tends to \(r_c\). The resulting \(f_\epsilon\) converges to \(f_c\) in \(L^2\), so both the energy and shear converge. The strict energy slack survives for small \(\epsilon\). Sending the smaller central level to the optimal one recovers the sharp smooth supremum. Scaling a smooth control down and using its opposite yields every signed shear strictly between the two extremes.

For comparison at small positive energy, set \(\gamma=1-2\tanh(\omega/2)/\omega>0\). The switch equation gives \(d_c=c\tanh(\omega/2)/(A\omega)+O(c^2)\). The formulas then give \(Z(c)=2\gamma c+O(c^2)\) and \(E(c)=\gamma c^2/k+O(c^3)\). Thus the optimal magnitude is \(2\sqrt{k\gamma E_0}+O(E_0)\) as \(E_0\downarrow0\) at fixed positive \(k,A\).

## Rational certificate

The causal bound with free transverse endpoint slopes has magnitude \(2k\sqrt{E_0\int T^{-1}1}=2\sqrt{k\gamma E_0}\). This follows by applying Cauchy–Schwarz in the energy inner product to \(\int x\). Equality for \(E_0>0\) would require a nonzero multiple of \(T^{-1}1=(1-\cosh(\omega t)/\cosh(\omega/2))/k\), whose endpoint slopes are nonzero. Thus that bound is strict for every positive joint budget, although it gives the exact leading term as \(E_0\downarrow0\). The acceleration-only optimum is also a strict upper bound whenever \(0<E_0<E(A)\).

Take \(k=A=\tau_0=1\) and \(\Delta v=101/200\), so \(E_0=1/100\). Exact rational Taylor bounds put the active central level between \(0.53\) and \(0.54\) and the optimal shear between \(0.04605\) and \(0.04653\). The acceleration-only maximum is greater than \(0.06149\), with \(E(A)>0.02123\). The causal-only bound is greater than \(0.05505\).
