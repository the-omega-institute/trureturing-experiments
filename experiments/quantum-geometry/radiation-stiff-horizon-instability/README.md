# A homogeneous scalar charge changes the positive-area radiation endpoint

The locally rotationally symmetric Bianchi I radiation branch has a positive-transverse-area endpoint for one sign of its anisotropy. Adding an arbitrarily small nonzero homogeneous massless scalar charge changes that endpoint into a zero-area singularity. The exact scale factors exhibit a singular dependence on the scalar charge: the transverse area stays close to its zero-charge endpoint over a long logarithmic volume interval, then tends to zero. The radial null focusing contraction has a different affine power.

## Coupled homogeneous Einstein equations

Use proper time \(\tau\), positive longitudinal scale \(b_x\) and positive transverse scale \(a\), and the spatially homogeneous diagonal metric

\[
 g=-d\tau^2+b_x^2 dx^2+a^2(dy^2+dz^2),\qquad \mathcal V=b_xa^2 .
\]

The spatial coordinates have fixed periodic lengths. Let \(H_x=\dot b_x/b_x\) and \(H_a=\dot a/a\), where the dot denotes the proper-time derivative. Take isotropic radiation with proper density \(\rho_r=m_*\mathcal V^{-4/3}\), \(m_*>0\), and a homogeneous minimally coupled massless real scalar \(\varphi(\tau)\). The expanding solution has conserved scalar charge \(J=\mathcal V\dot\varphi\). Its proper density and pressure are both \(J^2/(2\mathcal V^2)\). The Einstein coupling is \(\kappa>0\).

For this diagonal flat spatial metric the \(00\) Einstein constraint is

\[
 2H_x H_a+H_a^2=\kappa(\rho_r+J^2/(2\mathcal V^2)).
\]

The spatial differences of the Einstein equations give
\(\frac{d}{d\tau}(H_x-H_a)+(H_x+2H_a)(H_x-H_a)=0\), since the total spatial pressure is isotropic. Thus \(S=\mathcal V(H_x-H_a)\) is constant. Fix \(S>0\), the sign that gives the positive-area radiation endpoint.

Writing \(L=\sqrt{S^2+3\kappa J^2/2}\), \(A=3\kappa m_*\), the constraint and the conserved difference give the expanding volume equation and transverse expansion,

\[
 \dot{\mathcal V}=\sqrt{L^2+A\mathcal V^{2/3}},
 \qquad H_a=\frac{\dot{\mathcal V}-S}{3\mathcal V}.
\]

The first follows by substituting \(H_x=H_a+S/\mathcal V\) and \(\dot{\mathcal V}/\mathcal V=3H_a+S/\mathcal V\). The scalar equation gives charge conservation, and the radiation conservation equation gives \(\rho_r\). Differentiating the constraint, using these conservation equations and the conserved shear difference, also gives the remaining independent spatial Einstein equation on the expanding branch. Hence these first-order equations are sufficient for the homogeneous system.

## Exact normalized solution and the charge limit

Fix positive reference data \(\mathcal V_*,a_*\), with the same material normalization when varying \(J\). Define

\[
 y(\mathcal V)=\sqrt{L^2+A\mathcal V^{2/3}},\qquad
 \delta=\frac{1-S/L}{3}.
\]

Dividing the transverse expansion equation by the volume equation gives

\[
 \frac{d\log a}{d\mathcal V}
  =\frac{1}{3\mathcal V}
      \left(1-\frac{S}{y(\mathcal V)}\right).
\]

The antiderivative
\[
 \int\frac{d\mathcal V}{\mathcal V y(\mathcal V)}
   =\frac3L\log\left(\frac{\sqrt A\mathcal V^{1/3}}{y(\mathcal V)+L}\right)
\]
is verified by differentiation. Consequently

\[
 \frac{a(\mathcal V)}{a_*}
   =\left(\frac{\mathcal V}{\mathcal V_*}\right)^\delta
     \left(\frac{y(\mathcal V)+L}{y(\mathcal V_*)+L}\right)^{S/L}.
 \tag{1}
\]

The remaining longitudinal scale is determined by \(b_x=\mathcal V/a^2\). The proper-time solution is unique while \(\mathcal V>0\) and has a finite past endpoint at \(\mathcal V=0\), since \(\dot{\mathcal V}\ge L>0\).

For \(J=0\) we have \(L=S,\delta=0\) and \(a_c(0)=2Sa_*/(y(\mathcal V_*)+S)>0\). Equation (1) gives the exact relation
\[
 a=a_c(0)\frac{y+S}{2S},\qquad
 \mathcal V^{2/3}=\frac{4S^2}{A a_c(0)^2}\,a(a-a_c(0)).
\]
This is the positive-area branch previously expressed through \(R\propto a-a_c(0)\), where \(\mathcal V=(\lambda a R)^{3/2}\). [Exact radiation areal branch](https://github.com/the-omega-institute/trureturing-experiments/blob/ff40ce3cbaeef7153561a975871872c611345a4d/experiments/quantum-geometry/radiation-homogeneous-areal-boundary/README.md)

For every nonzero \(J\), the exponent satisfies \(0<\delta<1/3\), and
\[
 a(\mathcal V)\sim A_J\mathcal V^\delta,\qquad
 b_x(\mathcal V)\sim A_J^{-2}\mathcal V^{1-2\delta},\qquad
 A_J=a_* \mathcal V_*^{-\delta}
       \left(\frac{2L}{y(\mathcal V_*)+L}\right)^{S/L}.
\]
The relation \(\mathcal V\sim L(\tau-\tau_c)\) gives the proper-time spatial powers \(1-2\delta,\delta,\delta\), and all three scale factors tend to zero. The scalar density \(J^2/(2\mathcal V^2)\) dominates the radiation density near the endpoint.

The dependence on the small scalar charge is singular. For fixed \(S>0\),
\[
 \delta=\frac{\kappa J^2}{4S^2}+O(J^4).
\]
As \(J\to0,\mathcal V\to0\), the second factor of (1) divided by the zero-charge endpoint factor equals \(1+O(J^2+\mathcal V^{2/3})\). Thus for the joint limit specified by \(\delta\log(\mathcal V_*/\mathcal V)\to z\in[0,\infty)\),
\[
                         a(\mathcal V)/a_c(0)\longrightarrow e^{-z}.
 \tag{2}
\]
A fixed nonzero change in the transverse scale from the zero-charge endpoint occurs at a volume exponentially small in \(J^{-2}\). The transverse area ratio is the square of (2). The two orders of the limits give different results.

## Affine null focusing

Along a radial null geodesic with constant \(y,z\) and nonzero longitudinal conserved covariant momentum, choose the positive affine parameter distance \(\xi\) to the past endpoint with \(d\xi/d\tau=b_x\) by fixing the magnitude of that conserved momentum to one. Then
\[
 \xi(\mathcal V)=\int_0^{\mathcal V}
   \frac{v\,dv}{a(v)^2\sqrt{L^2+Av^{2/3}}}
 \sim \frac{\mathcal V^{2-2\delta}}{A_J^2 L(2-2\delta)}.
\]
The upper integral converges near zero because \(2-2\delta>0\).

The transverse radius along this affine curve has the power \(\alpha=\delta/(2-2\delta)\) for a nonzero scalar charge. In particular \(0<\alpha<1/4\). In (1) the factor apart from the leading power is analytic in \(\mathcal V^{2/3}\) at zero, and the affine integral has the corresponding differentiated expansion. Inversion gives the transverse radius and its two affine derivatives as those of a positive multiple of \(\xi^\alpha\), with smaller relative errors. The diagonal warped metric gives the exact null Ricci contraction \(R_{\mu\nu}k^\mu k^\nu=-2a''(\xi)/a(\xi)\), where \(k=d/d\xi\). Hence

\[
                   R_{\mu\nu}k^\mu k^\nu
                 \sim 2\alpha(1-\alpha)\xi^{-2}.
\]

Its first affine integral diverges, and the integral weighted by affine distance diverges logarithmically. For zero charge the positive-area branch instead has \(a=a_c(0)+c\xi^{1/3}\) for a positive \(c\), and its null Ricci contraction has power \(\xi^{-5/3}\), with finite distance-weighted integral. [Zero-charge null geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/f34c632c6c6c10294cb977d96df10918b6a0cba4/experiments/quantum-geometry/radiation-positive-area-null-extension/README.md)

This exact Einstein–radiation–scalar calculation concerns a spatially homogeneous scalar whose stress is included in the classical Einstein equations. The zero-charge geometric endpoint is unstable under turning on that charge. A self-consistent quantum stress tensor is a further problem.

## Curvature crossover at small charge

The null contraction is also fixed exactly by the Einstein equations. Since \(d\tau/d\xi=a^2/\mathcal V\), its value is
\[
 R_{\mu\nu}k^\mu k^\nu
 =\kappa a^4\left(\frac{4m_*}{3}\mathcal V^{-10/3}
                   +J^2\mathcal V^{-4}\right).
\]
The scalar-to-radiation ratio in this contraction is \(3J^2/(4m_*\mathcal V^{2/3})\). The two contributions agree at
\[
 \mathcal V_\times=\left(\frac{3J^2}{4m_*}\right)^{3/2}.
\]
At fixed \(z>0\) in the joint limit \(J\to0\), \(\mathcal V=|J|^3 z\), equation (1) yields \(a\to a_c(0)\) and the affine integral gives \(\xi/\mathcal V^2\to1/(2S a_c(0)^2)\). For the latter limit substitute \(v=\mathcal V t\) in the integral. The integrand after division by \(\mathcal V^2\) tends pointwise to \(t/(S a_c(0)^2)\), and is bounded by a constant times \(t^{1-2\delta}\) uniformly for small \(J\). Consequently,
\[
 |J|^{10} R_{\mu\nu}k^\mu k^\nu
 \longrightarrow \kappa a_c(0)^4\left(\frac{4m_*}{3}z^{-10/3}+z^{-4}\right).
\]
The curvature crossover therefore occurs at a polynomially small volume in the charge, whereas a fixed relative area change occurs at the exponentially smaller volume in (2).

## Replay

The companion verifies the pinned zero-charge solutions, normalized exact integration and small-charge and affine-power limits for the homogeneous family.

~~~sh
python3 -B ch39-radiation-stiff-horizon-instability.py
~~~
