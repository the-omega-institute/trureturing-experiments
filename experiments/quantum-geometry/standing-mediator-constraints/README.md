# Exact periodic constraint data for the standing mediator control

The standing transverse control with homogeneous volume velocity \(T=1\) is tangent to a family of exact periodic initial data of the finite modified mediator action. The construction solves the mean-zero metric constraints first. Spatial symmetries force the three mean momentum rows to vanish. The mean lapse equation then fixes the volume velocity through a simple root after dividing by the squared perturbation amplitude. [Transverse Taub charges and standing control](https://github.com/the-omega-institute/trureturing-experiments/pull/1731) · [Finite local Cauchy evolution](https://github.com/the-omega-institute/trureturing-experiments/pull/1709) · [Research issue #1730](https://github.com/the-omega-institute/trureturing-experiments/issues/1730)

## Choosing the periodic data

Use coordinates of period \(2\pi\), \(M_P^2=1\), \(c_{14}=1\), \(c_{13}=0\) and \(c_2=13/12\). Use \(c_A^2=3/4\) and one mediator with \(c_X^2=1/4\), \(M^2=1/2\) and canonical acceleration coupling \(\beta=1/4\). The scalar bare squared speed is \(13/63\), and the stability inequality at the vacuum is strict. The two transverse polarizations of the standing wave have \(A=\cos z\cos t\), \(X=\cos z\sin t\). Its linear initial metric data are zero in the transverse spatial gauge. Add a homogeneous first-order trace of extrinsic curvature \(T\), whose linear evolution has spatial metric variation \(2Tt\,I/3\).

For amplitude \(\epsilon\), prescribe the tangential covariant æther component \(\epsilon(e_x+e_y)\cos z\), with zero tangential normal covariant derivative. Prescribe zero mediator value and tangential normal covariant derivative \(\epsilon(e_x+e_y)\cos z\). The first-order spatial fields and velocities are those of the standing control. The temporal matter components and their first derivatives follow from the unit and orthogonality constraints. Use a lapse of one and zero shift on the initial surface, so these conditions are geometric normal-derivative data in a fixed coordinate chart.

Let the remaining spatial metric and curvature data be
\[
\gamma=e^{2\phi}\delta,\qquad
K_{ij}=\frac{\epsilon T}{3}\gamma_{ij}+(\mathbb L_\gamma W)_{ij},\qquad
(\mathbb L_\gamma W)_{ij}=\nabla_iW_j+\nabla_jW_i
-\frac23\gamma_{ij}\nabla_kW^k.
\]
Take \(\phi,W\) to have zero flat coordinate mean. The trace of \(K\) is \(\epsilon T\) exactly.

## The mean-zero and momentum rows

Use the original normal metric constraints in the chart with retained covariant spatial fields. Their dependence on these Cauchy data is smooth between periodic Sobolev spaces. The diffeomorphism Noether identity removes the pure second normal derivatives from the normal metric rows. The discarded algebraic field components and their multipliers are recovered as in the finite evolution result. At the vacuum, normalize the lapse row \(\mathsf H\) by twice the lapse Euler derivative divided by \(M_P^2\), as a density in the flat coordinates. Normalize the momentum rows \(\mathsf P\) to have the usual divergence as their curvature derivative.

For the \((\phi,W)\) columns, their linearization at the vacuum is
\[
D_{(\phi,W)}(\mathsf H,\mathsf P)=
\bigl(-4\Delta\phi,\ \operatorname{div}_\delta\mathbb L_\delta W\bigr).
\]
The scalar derivative is the linear spatial curvature. The æther acceleration and the mediator coupling give divergence terms involving the fixed matter data in the lapse row. The \(c_2\) contribution to the linear momentum row is a gradient of the trace of \(K\) and of the æther divergence, and vanishes in these columns. The fixed æther and mediator data are zero at the vacuum. The trace-free longitudinal derivative gives \(\Delta W+\nabla\operatorname{div}W/3\), invertible on mean-zero vector fields. The lapse operator is invertible there as well. At any fixed sufficiently high Sobolev order, the implicit function theorem therefore solves the mean-zero projections of all four rows for a smooth \((\phi,W)(\epsilon,T)\) near \((0,1)\). The first-order data already solve the linear constraints, so \((\phi,W)=O(\epsilon^2)\). The claim uses the mean-zero projection in the flat measure.

The projected elliptic linearization stays uniformly elliptic on a sufficiently small branch. Elliptic bootstrapping then gives smooth data on the same parameter interval when the prescribed fields are smooth. The low-order inverse of the projected linearized map also upgrades by elliptic regularity, which gives smooth parameter dependence in the higher Sobolev spaces.

The prescribed data are invariant under \(z\mapsto-z\) and \((x,y,z)\mapsto(-x,-y,z+\pi)\), with the æther and mediator components transforming as spatial covectors. The field action and constraints are invariant under these torus symmetries. They preserve the flat averaging projection. Uniqueness of the implicit-function solution makes \(\phi,W\) invariant under the same actions. The first reflection changes the sign of the mean \(z\) momentum, and the second changes the signs of the mean \(x,y\) momenta. All three mean momentum rows thus vanish on the projected solution.

## The mean lapse equation and evolution

For the mean lapse row use the off-shell variational identity of the covariant action. Let \(C_\xi\) denote the negative contraction of the Euler rows with the coefficient of the first derivative of \(\xi\) in the diffeomorphism variation. The off-shell Noether identity makes \(J_\xi-C_\xi\) closed. Choose \(\xi=\partial_t\) near the initial slice and zero near an earlier slice. Stokes gives equality of the integrals of \(J_\xi\) and \(C_\xi\) on the initial torus. On the initial slice the normal derivative of \(\xi\) acts only on the metric slots, because the retained matter slots are covariant spatial components. Consequently \(C_{\partial_t}\) integrates to the negative lapse Euler row at \(N=1\) and zero shift. This agrees with the canonical time-translation density convention.

Extend the initial family to local off-shell histories with first variation the full linear standing-plus-volume solution at fixed \(T\). Since the background and first variation obey their equations, the Euler rows are \(O(\epsilon^2)\). The off-shell Iyer–Wald identity on the compact slice gives
\[
\Omega_{\Phi_\epsilon}(\partial_\epsilon\Phi_\epsilon,\mathcal L_{\partial_t}\Phi_\epsilon)
  =\partial_\epsilon\int C_{\partial_t}+O(\epsilon^2).
\]
The total spatial derivative has zero integral. Its order-\(\epsilon\) coefficient gives \([\epsilon^2]\int C_{\partial_t}=\Omega_0(h,\mathcal L_{\partial_t}h)/2\), the quadratic Hamiltonian of the linear tangent. This coefficient depends only on the first variation. The standing energy per volume is \(7/8\) and the homogeneous volume contribution is \(-7T^2/8\). Hence
\[
\left.\frac{\overline{\mathsf H}(\epsilon,T)}{\epsilon^2}\right|_{\epsilon=0}
=\frac74(T^2-1).
\]
This sign uses \(\mathsf H\) as twice the lapse Euler row. The quotient has a smooth extension across \(\epsilon=0\) by the integral Taylor formula, since the constant and linear terms in \(\epsilon\) vanish for all \(T\) near one. Its \(T\) derivative at \((0,1)\) is \(7/2\). A scalar implicit function gives \(T(\epsilon)\) with \(T(0)=1\) and zero mean lapse row. Together with the projected equations this constructs exact initial data. [Covariant Noether identity](https://arxiv.org/abs/gr-qc/9403028)

A diffeomorphism fixing the initial slice and its first coordinate jet varies the lapse and shift velocities while preserving the geometric Cauchy data. It preserves the original normal metric constraints by covariance. Choose those four initial coordinate velocities so the separated harmonic gauge holds. Its temporal gauge matrix is invertible, and the original constraints give compatible gauge-wave data. Local finite evolution then gives exact solutions. For initial data of sufficiently high Sobolev regularity the solution's first variation at \(\epsilon=0\) is the displayed standing-plus-volume perturbation modulo linearized diffeomorphism. In a fixed gauge one obtains this by subtracting the linearized evolution and applying the linear energy estimate at one lower Sobolev order to the difference quotient. Smooth data curves with one additional derivative give a quadratic remainder in the lower norm. Arbitrary initial data satisfying all translation Taub conditions are a separate existence problem.

## Replay

The rational replay checks the two linear constraint inverses on nonzero Fourier covectors and the exact standing energy and simple mean-lapse root. The nonlinear constraint existence follows from the two implicit-function arguments.

```text
python3 ch39-standing-wave-constraints.py
```
