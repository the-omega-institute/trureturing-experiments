# Global lapse flux for a positive periodic planar ADM trace

Every strictly negative periodic Lipschitz viscosity trace of the exact planar marked radiation constraint has a unique nonnegative integrable lapse for the distributional homogeneous-volume adjoint equation. The associated flux is absolutely continuous. At a downward reflection corner the lapse vanishes linearly and cannot be a strictly positive continuous lapse in the material coordinates. These statements concern the adjoint equation on a fixed slice.

## The speed and the contact set

Use the dimensionless magnitude \(y=-\widehat T=r-w>0\) of the trace on the circle. For the smooth planar data define
\[
 g=y^2-V-9,\qquad A=Xe^{-2u}/36 .
\]
The exact scalar viscosity equation holds almost everywhere and is \(R(A(w')^2)=9+g\), where \(R(0)=9\) and \(R'(0)=6\) in the exact constitutive normalization. Thus \(g\ge0\) everywhere by continuity. Put \(Z=\{g=0\}\). The minimum of \(w\) lies in \(Z\) because the constant lower test there gives \(V+9-y^2\ge0\). If \(Z\) is the entire circle, the material velocity vanishes almost everywhere and the lapse is given directly by its algebraic equation below.

In a component of the complement of \(Z\), the magnitude of the derivative is the continuous positive function \(s=\sqrt{R^{-1}(9+g)/A}\). There is no interior local minimum of \(w\), by the same lower test. More explicitly, for \(a<b<c\) in the component, \(w(b)\ge\min(w(a),w(c))\), since a violation would give a minimum in \((a,c)\). The function extends continuously to the endpoints of the component, so taking an interval maximum shows it is nondecreasing before its maximum and nonincreasing after. The derivative magnitude \(s>0\) excludes any constant interval, so an interior maximum, if present, is unique. On each monotone branch it has derivative \(s\) or \(-s\) everywhere, by absolute continuity and the equation almost everywhere. Thus the only possible interior join is a downward corner with opposite nonzero slopes. This also applies if a maximum lies at an endpoint and leaves a single monotone branch.

At any contact \(\theta_0\in Z\), the bound \(|w'|\le C\sqrt g\) holds almost everywhere, since \(R^{-1}\) is smooth near its zero and \(A>0\). Continuity gives \(w'(\theta_0)=0\) by integrating this bound. The differentiable nonnegative function \(g\) therefore has \(g'(\theta_0)=0\). In a neighborhood of the contact,
\[
 |g'|\le C\big(|\theta-\theta_0|+\sqrt g\big)\quad\text{almost everywhere}.
\]
Indeed \(g'=2y r'-V'-2y w'\), and the first two terms form a Lipschitz function vanishing at \(\theta_0\). If \(M_d\) is the maximum of \(g\) within distance \(d\) of this contact, then \(M_d\le C(d^2+d\sqrt{M_d})\), which implies \(M_d\le C'd^2\). The constants can be uniform for the slice since the coefficients and \(y\) are bounded on the circle and are Lipschitz.

## Construction on each branch

Let \(H_{\rm ref}>0\) and \(a_{\rm vol}>0\) denote the reference expansion rate and scale factor for the homogeneous volume clock. The exact material-coordinate adjoint equation is
\[
 a_T N-(bN)'=L,\qquad a_T=2H_{\rm ref}y/3,\quad L=2a_{\rm vol}H_{\rm ref},\quad
 b=H_{\rm ref} X e^{-2u} w'/(9\ell),
 \qquad \ell=\ell(A(w')^2)\ge1 .
\]
On \(Z\) take \(b=0\). The coefficients \(a_T\) and \(L\) have strictly positive lower bounds. Near a contact, \(|b|\le C|\theta-\theta_0|\) by the preceding estimate. At a corner there are nonzero and opposite one-sided limits of \(b\). [Exact local adjoint and fluid speed](https://github.com/the-omega-institute/trureturing-experiments/blob/6eac954e87377024386d1aba8e2e33e41fad3fa5/experiments/quantum-geometry/radiation-four-standing-weak-reflection/README.md)

Parametrize a monotone branch by oriented arclength \(\tau\in(0,d)\) in the direction of decreasing \(w\). Its upstream endpoint is either a corner or a contact, and the downstream endpoint is a contact. Write \(k=|b|\) and \(q=kN\) on the branch. With this orientation \((bN)'=-dq/d\tau\) in the original spatial derivative, so
\[
 \frac{dq}{d\tau}+\frac{a_T}{k}q=L .
\]
Using the zero upstream flux, define
\[
 q(\tau)=L\int_0^\tau\exp\left(-\int_s^\tau \frac{a_T(v)}{k(v)}\,dv\right)ds .
\]
This nonnegative function is continuously differentiable in the open branch and solves the displayed equation, by local differentiation under the integral or the integrating-factor identity on interior subintervals. It tends to zero upstream since \(0\le q(\tau)\le L\tau\). For any fixed \(s>0\) the inner integral diverges as \(\tau\uparrow d\), because \(k(v)\le C(d-v)\) at the downstream contact and \(a_T\) is bounded below. Dominated convergence gives zero downstream flux as well. Integrating the equation over interior subintervals and passing monotonically to the full nonnegative integral yields
\[
 \int_0^d a_T(\tau)N(\tau)\,d\tau=Ld,\qquad
 \int_0^d |q'(\tau)|\,d\tau\le2Ld .
\]
Thus its zero extension across the endpoints is absolutely continuous and has integrable derivative.

Use these formulas on the at most countably many branches and put \(N=L/a_T\) on \(Z\). Assign arbitrary point values to the corner set, which is countable. The branch fluxes extended by zero sum absolutely in \(W^{1,1}\) because their lengths sum to at most the period and \(q\le Ld\) on each branch. On each branch the derivative of their sum is \(a_T N-L\). On \(Z\) the derivative is zero almost everywhere, both by the zero extensions and the sum in \(W^{1,1}\). The resulting \(N\) is nonnegative and integrable. Its flux \(bN\) has the summed absolutely continuous representative and solves the global equation.

## Uniqueness and the reflection lapse

For any nonnegative integrable solution \(N\), its flux has an absolutely continuous representative by the distributional equation. At a corner that representative must vanish, because it has opposing signs on the adjacent branches. At an endpoint in \(Z\), a nonzero flux limit at an adjacent branch would give \(N\ge c/|\theta-\theta_0|\) there by the contact estimate, contradicting integrability. Solve the scalar branch equation between two interior points and let the upstream point tend to the endpoint. The initial term vanishes because the flux does, and the integral gives exactly the kernel above. On \(Z\) the flux vanishes almost everywhere, so its absolutely continuous representative has derivative zero almost everywhere on \(Z\). The equation gives \(N=L/a_T\) there. This identifies the solution almost everywhere.

If a reflection point lies in \(\{V+9<0\}\), then \(g>0\) there and an even trace has the downward corner. On each branch emanating from the corner \(k\to k_0>0\), so \(q=L\tau+O(\tau^2)\) locally. The coefficients extend smoothly from the branch to the corner by the scalar trace ordinary differential equation. Both one-sided values of \(k_0\) agree by reflection. Hence
\[
 N(\theta)=\frac{L}{k_0}|\theta-\theta_*|+O(|\theta-\theta_*|^2)
\]
there. At the sufficiently large amplitudes for which the periodic four-standing trace exists, the reflection point at the shape minimum has this property. A continuous lapse would have value zero at that point. The integrable lapse may also be unbounded at contacts, as the exact flat planar example demonstrates. [An unbounded lapse on a continuously differentiable trace](https://github.com/the-omega-institute/trureturing-experiments/pull/2413)

## Replay

The standard-library companion checks rational branch solutions with a nonzero upstream corner speed, contacts at both ends and a lapse that is integrable and unbounded near its downstream contact. The written argument handles arbitrary contact sets for a strictly negative periodic trace.

`python3 ch39-radiation-planar-periodic-lapse.py`
