# The first variation of the exact radiation trace across a contact threshold

Fix positive squared scale ratio \(X\) and standing momentum amplitude \(\delta\). The [global contact threshold](https://github.com/the-omega-institute/trureturing-experiments/pull/2405) separates the contact and strict-corner regions of the unique periodic exact viscosity trace. We show that its dependence on \((X,\delta)\) is continuously Fréchet differentiable in the uniform norm, including at the transition.

## Half-cycle equation and uniform parameter control

On \(s\in[0,\pi]\), set \(c(s)=-\delta\cos s\), \(U(s)=w(\pi-s)\), \(y=c-U\), and \(p=U'\). The exact half-cycle equation and barriers are

\[
 H_X(p)+c^2-(c-U)^2=0,\quad
 H_X(p)=R(Xp^2/36),\quad R(0)=9,\quad R'(z)=6/\lambda(z),
\]
\[
 U(0)=-\delta-\sqrt{9+\delta^2},\qquad
 U(0)\le U(s)\le U_*(s)=c(s)-\sqrt{9+c(s)^2}.
\]

The unique solution has \(p>0\) on the interior and \(y\ge3\). Its even reflection gives the periodic viscosity trace. The two barriers give uniform bounds on \(U,y,p\) on compact positive parameter neighborhoods, using coercivity of \(H_X\). Proper residual comparison gives local uniform Lipschitz dependence on \((X,\delta)\). In detail, when substituting one parameter solution in the equation for a nearby pair, the residual difference is bounded by a constant times the parameter distance, because test slopes are bounded by the uniform Lipschitz bound. The proper extension of the Hamilton-Jacobi equation has scalar derivative bounded below by 6 on the negative branch. Comparison with constant shifts of the solution bounds the difference by the residual bound divided by 6. This is the same comparison principle as in the viscosity existence proof.

The positive half slope is recovered by the continuous inverse \(p=H_{X,+}^{-1}(y^2-c^2)\). The inverse is jointly continuous in \(X>0\) and energy at or above 9, and uniformly continuous on compact ranges. Therefore \(p\) also depends continuously on parameters uniformly over the closed half-cycle. At a strict corner, this statement uses the one-sided slope at the terminal endpoint.

## Linearized equation and endpoint selection

Let \((X_e,\delta_e)=(X,\delta)+e(\dot X_e,\dot\delta_e)\) with direction converging as \(e\to0\). Write \(v_e=(U_e-U)/e\). Subtract the two exact equations. On the open interval,

\[
 a_e v_e+b_e v_e'=f_e,qquad a_e=y_e+y,
\]
\[
 b_e=\int_0^1 H_X'(p+t(p_e-p))dt,\qquad
 f_e=-(U_e+U)\frac{c_e-c}{e}-
 \frac{H_{X_e}(p_e)-H_X(p_e)}{e}.
\]

The functions \(a_e,b_e,f_e\) converge uniformly to

\[
 a=2y\ge6,\quad b=H_X'(p)=Xp/(3\lambda),\quad
 f=-2U\dot c-\frac{p^2}{6\lambda}\dot X,
 \qquad \dot c=-\dot\delta\cos s .
\]

Both \(b_e\) and \(b\) are strictly positive in the interior. At \(s=0\), differentiation of the initial algebraic value gives \(v_e(0)\to f(0)/a(0)\). The barrier bound gives \(U_*(s)-U(s)=O(s^2)\) there, hence \(p=O(s)\) and \(\int_0^{s_1} a/b=\infty\) for interior \(s_1\).

The unique bounded solution of the linearized primal equation on the open half is

\[
 v(s)=\int_0^s\exp\left[-\int_u^s\frac{a(r)}{b(r)}dr\right]
              \frac{f(u)}{b(u)}du .
\]

Indeed the kernel with \(f/b=(a/b)(f/a)\) has total mass one, since the integrated damping diverges at zero. This gives \(\|v\|_\infty\le\|f/a\|_\infty\), the initial value \(f(0)/a(0)\) by continuity, and uniqueness because a nonzero homogeneous solution grows unboundedly at zero.

For any positive interior start \(s_0\), variation of constants gives \(v_e(s)\) as a convex combination of \(v_e(s_0)\) and the values of \(f_e/a_e\) between \(s_0\) and \(s\). It gives the same estimate at the initial endpoint by taking \(s_0\downarrow0\); continuity of \(v_e\) and the convergent initial values suffice even when \(a_e/b_e\) diverges. Uniform convergence of the target near zero makes the initial endpoint uniformly controlled. Ordinary ODE convergence on closed interior intervals then gives local uniform convergence of \(v_e\) to \(v\).

At a strict corner \(p(\pi)>0\) and the ODE extends regularly to the terminal point. At contact, \(g(\theta)=w_*(\theta)-w(\theta)\ge0\), where \(\theta=\pi-s\) and \(g(0)=0\). The exact inverse energy near zero slope gives \(|w'|\le C\sqrt g\). Since \(w_*'(\theta)\le0\) near zero, \(g'\le C\sqrt g\). Integration with \(\sqrt{g+\eta}\) and \(\eta\downarrow0\) gives \(g=O(\theta^2)\), so \(b=O(\pi-s)\). In particular \(\int_{s_0}^\pi a/b=\infty\).

This divergence controls the terminal region uniformly even across perturbations that create a corner. Given a tolerance, choose \(s_0\) near \(\pi\) so that \(f/a\) is close to its endpoint value throughout \([s_0,\pi]\). Choose a fixed \(s_1\in(s_0,\pi)\) where the integrated damping from \(s_0\) to \(s_1\) is arbitrarily large. The integral for \(a_e/b_e\) over this fixed interior interval converges to it. The exponentially small initial weight and the nearly constant forcing target make \(v_e(s_1)\) close to \(f(\pi)/a(\pi)\). For all subsequent points, the same convex-combination estimate preserves this closeness, including the endpoint by continuity of \(v_e\). Thus \(v\) extends with \(v(\pi)=f(\pi)/a(\pi)\) and the convergence is uniform on the entire half-cycle. No uniform quadratic barrier for the perturbed terminal point is needed.

This argument proves convergence for every sequence of converging directions. Compactness of the unit sphere in the two-dimensional parameter space and linearity of the bounded solution imply Fréchet differentiability into \(C([0,\pi])\). Applying the identical coefficient and endpoint convergence argument to the linearized solutions at nearby base parameters proves continuity of the derivative. Even reflection is a bounded linear map into the periodic uniform space. Thus both the reflected \(w\) and the normalized negative trace \(t=w-c\) depend continuously Fréchet differentiably on \((X,\delta)\) in \(C^0\).

## The gap and the weak lapse

The contact gap is \(\Gamma=\delta-\sqrt{9+\delta^2}-U(\pi)\). At contact the terminal slope vanishes. The derivative is the algebraic derivative of \(U_*(\pi)\); hence both partial derivatives of \(\Gamma\) vanish. In particular,

\[
 \partial_X\Gamma(X_c,\delta)=0,\qquad
 \Gamma(X_c+\epsilon,\delta)=o(\epsilon)\quad(\epsilon\downarrow0).
\]

In the pure \(X\) direction the forcing is strictly negative on the open half and the initial value is zero. The positive linearized kernel gives \(v_X<0\) there, and also at any strict corner by the regular terminal equation. Thus \(\partial_X\Gamma>0\) in the strict-corner regime.

The coefficients of the linearized exact row are related to the canonical trace coefficients by the positive factor \(3/h\): \(a=(3/h)a_T\) and \(b=(3/h)k\) in the inward half coordinate. The viscosity first variation gives a unique bounded primal solution, even when the signed weak adjoint on the full circle has the interface freedoms described in [the finite lapse measure result](https://github.com/the-omega-institute/trureturing-experiments/pull/2429). The positive physical adjoint uses zero outgoing flux at the corner. Integrating the primal equation against that adjoint on the two halves has no boundary pairing, because the variation is bounded and the endpoint flux vanishes. This identifies the selected dual action on the reflected branch. The differentiability result is in the uniform norm and leaves differentiability of a classical regular canonical graph and full weak spacetime evolution open.

## Replay

Run the standard-library experiment in the repository, or pass the path to the existing viscosity solver:

```sh
python3 ch39-radiation-trace-derivative.py
```

It verifies the pinned solver digest, differentiates the existing implicit half-cycle discretization, compares the resulting tangent profiles to centered finite differences in both parameters, and checks refinement and response at a contact and a strict-corner fixture. Finite-mesh contact gaps and their derivatives have small discretization errors. The continuous endpoint result is established by the proof above.
