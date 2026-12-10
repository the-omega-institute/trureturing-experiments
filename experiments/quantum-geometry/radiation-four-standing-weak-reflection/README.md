# Weak reflection traces and lapse collapse on the four-standing radiation rays

The exact planar marked ADM radiation constraint allows local even viscosity traces at the reflection points where the differentiable trace is excluded. Every strictly negative local branch has a downward corner in the planar momentum primitive. Its one-sided fluid speeds have a positive lower bound that tends to light speed as the ray amplitude grows. The nonnegative lapse preserving the material coordinates and homogeneous volume clock vanishes linearly at the corner.

## Exact planar equation

Write \(\theta\) for the periodic spatial coordinate and shift the chosen reflection point to \(\theta=0\). The given shape \(u\) and trace-free momentum \(p\) are even. Set \(y=-\widehat T\), \(A=Xe^{-2u}/36\), \(V=p^2-\frac32{\cal R}\) and
\[
  r=p-\tfrac32\int_0^\theta p(s)u'(s)\,ds,\qquad w=r-y .
\]
The exact momentum norm and the scalar row are
\[
 z=A(w')^2,\qquad y^2=V+R(z),\qquad
 R(z)=12\lambda-3\lambda^{-2},\quad
 z=\lambda^2-\lambda^{-1},\quad\lambda\ge1 .
\]
Here \(R(0)=9\), \(R\) is strictly increasing and unbounded, and the squared fluid speed in the slice normal frame is \(1-\lambda^{-3}\). Use the viscosity equation
\[
             F(\theta,w,w')=V(\theta)+R(A(\theta)(w')^2)
                                -(r(\theta)-w)^2=0
\]
on the strictly negative trace branch \(y=r-w>0\). On a small neighborhood where \(y\) is bounded below, the usual proper extension in the trace does not affect this equation. No pointwise lower bound on \(V+9\) is required for this local calculation. [Exact planar ADM reduction](https://github.com/the-omega-institute/trureturing-experiments/pull/2407) · [Viscosity test conventions](https://arxiv.org/abs/math/9207212)

## The corner and its local solutions

Suppose \(V(0)+9<0\) and \(w\) is an even Lipschitz viscosity solution with \(y(0)=y_0>0\). By continuity shrink the neighborhood until \(V+9<0\) and \(y>0\) throughout. At a local minimum, the constant test from below would give \(F(\theta,w,0)=V+9-y^2<0\), contrary to the supersolution condition. Thus \(w\) has no local minimum there. For \(0\le a<b\), an inequality \(w(a)<w(b)\) would give a minimum in the interior of \([-b,b]\), since the two endpoint values equal \(w(b)\). Hence \(w\) is nonincreasing to the right. At differentiability points the scalar viscosity equation holds and determines the sign and magnitude of \(w'\):
\[
     w'(\theta)=-s(\theta,w(\theta)),\qquad
     s(\theta,v)=A(\theta)^{-1/2}
        \sqrt{R^{-1}((r(\theta)-v)^2-V(\theta))}.
\]
The right side is smooth near \((0,w(0))\) because the argument of \(R^{-1}\) is strictly greater than nine and \(A>0\). The absolutely continuous solution therefore solves this ordinary differential equation classically on the right and has a right derivative at zero. Its even extension has
\[
                 w'(0+)=-s_0,\qquad w'(0-)=s_0,\qquad
                 s_0=A(0)^{-1/2}\sqrt{R^{-1}(y_0^2-V(0))}>0.
\]
Conversely, prescribe any \(y_0>0\), solve the displayed ordinary differential equation with \(w(0)=r(0)-y_0\) and reflect it evenly. It stays on \(y>0\) for a sufficiently small interval. At the cusp every smooth upper test has derivative in \([-s_0,s_0]\), and monotonicity of \(R\) gives the upper test inequality. A smooth lower test would need derivative both at least \(s_0\) and at most \(-s_0\), so there is none. This produces a local viscosity solution for each \(y_0\), and the one-sided ordinary differential equation shows uniqueness at fixed \(y_0\). Periodic continuation must determine whether any of these locally permitted values can occur in a global negative trace.

## Fluid speed on the two orientations

Let \(a_{\rm ray}\) multiply the certified raw representative with \(|A_1|=1\). Use the reflection point \(\pi\) for the positive representative at amplitude \(a_{\rm ray}=6\) and \(0\) for its negative at amplitude \(a_{\rm ray}=5\). At those points, the exact rational trace obstruction gives \(V+9<-39\) and \(V+9<-44\), respectively. Both bounds persist at larger amplitude. Indeed the rational upper bound \(9+p_*^2 a_{\rm ray}^2-3X_*d\,a_{\rm ray}e^{2ba_{\rm ray}}\), divided by \(a_{\rm ray}^2\), is decreasing after the certified starting amplitude and is already strictly negative there. The undivided bound is then decreasing too. The inequalities persist in narrow nearby normalized ray cones with the same strict constants.

It follows that \(R(z_0)=y_0^2-V(0)>48\) and \(>53\), respectively, on the two orientations. At the trial values \(\lambda=4\) and \(\lambda=22/5\), the pressure values \(12\lambda-3\lambda^{-2}\) are \(765/16<48\) and \(127401/2420<53\), respectively. By strict monotonicity, the corresponding \(\lambda_0\)'s exceed \(4\) and \(22/5\). The one-sided squared physical speeds therefore exceed \(63/64\) and \(1-(5/22)^3\). Any sequence along these directions with \(a_{\rm ray}\to\infty\) has \(\lambda_0\to\infty\), independent of the choices of \(y_0\), because \(-V(0)\) grows at least as a positive multiple of \(a_{\rm ray}e^{2ba_{\rm ray}}\) minus a quadratic. The speed tends to one on both sides, with opposite longitudinal signs. The other mixed line has the same bounds by half-period spatial translation. [Exact reflection-point ray bounds](https://github.com/the-omega-institute/trureturing-experiments/blob/775d3c13d565919b132410b3d0cba9b25655505b/experiments/quantum-geometry/radiation-four-standing-trace-obstruction/README.md)

## Lapse flux for the homogeneous volume clock

Write \(a_{\rm vol}\) for the reference scale factor and \(H_{\rm ref}>0\) for its proper-time expansion rate, to distinguish both from \(a_{\rm ray}\). With the material spatial gauge the trace-linearized adjoint equation is
\[
        \frac{2H_{\rm ref}y}{3}N-(bN)'=L,\qquad
        L=2a_{\rm vol}H_{\rm ref},\qquad
        b=\frac{H_{\rm ref}X e^{-2u}w'}{9\lambda}.
\]
The normal derivative of the material label, divided by its spatial frame derivative, is \(\sqrt X e^{-u}w'/(6\lambda)\). The Eulerian fluid velocity is its negative, since the material labels are constant along the fluid four-velocity. Thus \(v_E=-\sqrt X e^{-u}w'/(6\lambda)\). The downward corner gives \(v_E(0-)<0<v_E(0+)\) in the increasing spatial orientation. The drift \(b\) uses the signed normal label derivative, converted to coordinate units by \(e^{-u}/a_{\rm vol}\) and multiplied by \(2/3\) from the trace derivative of the label momentum. The lapse equation and its source are those of the volume-rate prescription after imposing the compensating shift in the material gauge. [Adjoint trace equation and lapse flux](https://github.com/the-omega-institute/trureturing-experiments/pull/2412)

On the right, \(b<0\) and \(b(0+)=-k_0<0\). On the left \(b>0\), with opposite nonzero limit. For a nonnegative locally integrable lapse \(N\), the distributional equation gives \(bN\in W^{1,1}_{\rm loc}\). Its continuous value at the corner must be zero, since it has opposite one-sided signs. On the right let \(k=-b\), \(q=kN\) and \(a_T=2H_{\rm ref} y/3\). Then
\[
                 q'=L-\frac{a_T}{k}q,\qquad q(0)=0 .
\]
The coefficients extend continuously from the right, so the solution is unique and satisfies \(q=L\theta+O(\theta^2)\). The reflected solution gives a nonnegative local lapse on both sides, matches the zero flux continuously and satisfies the distributional equation there. In particular
\[
                 N(\theta)=\frac{L}{k_0}|\theta|+O(\theta^2).
\]
The continuous representative of the lapse vanishes at the reflection point for every locally allowed \(y_0\). A continuous lapse that stays strictly positive there cannot preserve these two gauges on this weak branch. The full spacetime evolution and a periodic weak solution with a compatible gauge lapse remain open.

## Replay

The verifier runs the pinned exact reflection-point certificate and checks the rational implications for the pressure root and speed. The local ordinary differential equation and the viscosity and lapse statements follow from the proof.
