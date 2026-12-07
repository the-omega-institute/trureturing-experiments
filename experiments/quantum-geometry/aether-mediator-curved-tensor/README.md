# A supermetric tensor characteristic on a nonzero mediator background

The joint linear æther derivative is metric-causal at the flat vacuum of the acceleration-mediator theory. The same covariant kinetic terms allow a different tensor characteristic on arbitrarily small nonvacuum backgrounds. We construct homogeneous solutions and compute the physical helicity-two principal speed parallel to a background polar mediator. [Flat joint observables](https://github.com/the-omega-institute/trureturing-experiments/pull/1694) · [Covariant acceleration action](https://github.com/the-omega-institute/trureturing-experiments/pull/1677) · [Research issue #1695](https://github.com/the-omega-institute/trureturing-experiments/issues/1695)

## An exact homogeneous background

Use the direct Einstein–æther model with \(c_{13}=0\), \(c_2>0\), \(0<c_{14}<2\). Keep a positive gapped acceleration-coupled multiplet that satisfies the flat scalar stability bound, and add one more polar field \(X_\mu\) with zero acceleration coefficient. It has the same positive projected kinetic prescription as each other field, with mass \(M>0\) and speed \(0<c_X\le1\). Its projected derivatives are
\[
T_\mu=P_\mu{}^\nu u^\rho\nabla_\rho X_\nu,\qquad
D_\alpha X_\mu=P_\alpha{}^\rho P_\mu{}^\sigma\nabla_\rho X_\sigma,\qquad
u^\mu X_\mu=0.
\]
Its action density is \(\tfrac12(T_\mu T^\mu-c_X^2D_\alpha X_\mu D^\alpha X^\mu-M^2X_\mu X^\mu)\). In particular, this field has the independent symmetry \(X\mapsto-X\).

Take homogeneous axisymmetric Bianchi I data with a geodesic normal æther and \(X\) along the third axis. Spatial translations, rotations about that axis, and the reflection of that axis combined with \(X\mapsto-X\) preserve the ansatz. The combined reflection forbids the longitudinal æther tilt and longitudinal homogeneous metric shift. The other acceleration-coupled fields can be set to zero, since the normal æther has zero acceleration and their equations then have zero source. The time component of \(X\) is fixed by its orthogonality constraint. These symmetries and the algebraic constraints implement the homogeneous reduction of the full field equations.

Write
\[
ds^2=-N^2dt^2+a_\perp^2(dx^2+dy^2)+a_\parallel^2dz^2,\qquad
X_z=a_\parallel x(t).
\]
The projected spatial derivative \(D_\alpha X_\mu\) vanishes because the spatial coordinates are homogeneous and \(X_0=0\). The physical time derivative is \(T_{\hat z}=\dot x/N\): the term from \(\dot a_\parallel\) in \(\partial_t X_z\) cancels the connection term. Thus the \(X\) action per coordinate volume becomes
\[
a_\perp^2a_\parallel\left(\frac{\dot x^2}{2N}-\frac{N M^2x^2}{2}\right).
\]
Varying both scale factors at fixed \(x\) is equivalent on the \(x\) equation to varying at fixed covariant components of \(X\). The resulting scale dependence is through the volume, so there is no homogeneous anisotropy source. The gravitational kinetic density in this normal sector is \(K_{ij}K^{ij}-(1+c_2)K^2\), and it is stationary in the anisotropy at isotropic expansion. Hence the isotropic specialization \(a_\perp=a_\parallel=a(t)\) solves the homogeneous metric equations. After imposing the lapse constraint and choosing \(N=1\), the remaining equations are
\[
3M_P^2\left(1+\frac32c_2\right)H^2
=\frac{\dot x^2+M^2x^2}{2},\qquad
\ddot x+3H\dot x+M^2 x=0,\qquad H=\frac{\dot a}{a}.
\]
The other isotropic metric equation follows by differentiating the constraint and using the \(x\) equation on the expanding branch. Given \(a(0)=1,\ x(0)=x_0\ne0,\ \dot x(0)=0\), choose the positive root of the constraint. The equations have a regular local solution. Its initial expansion and physical field both tend to zero with \(x_0\). For example the field energy satisfies \(\dot\rho=-3H\dot x^2\), so they remain small on a fixed local future interval as \(x_0\) tends to zero.

## The helicity-two principal term

At an event with \(x\ne0\), use the local orthonormal æther frame. Freeze the field values and take a short-wavelength tensor perturbation propagating along the third axis. Its two independent helicity-two metric amplitudes are \(h_{ab}\), \(a,b\in\{1,2\}\), with \(h_{11}+h_{22}=0\). This sector is isolated by rotations about the third axis. None of the vector fields or auxiliary lapse and shift components has a helicity-two amplitude. Background derivatives contribute terms of lower derivative order in this calculation.

At principal order the time projection has no tensor variation involving a metric derivative. Indeed its relevant connection would be \(\delta\Gamma^3_{0a}\), which vanishes for this polarization and wave vector. In the projected spatial derivative,
\[
\delta(D_a X_b)=-x\,\delta\Gamma^3_{ab}
=\frac{x}{2}\,\partial_3 h_{ab}.
\]
This contributes \(-c_X^2x^2|\partial_3 h|^2/8\) to the quadratic principal Lagrangian. The active mediators have zero background, and their acceleration couplings contain just one derivative. The Einstein–æther tensor principal term at \(c_{13}=0\) is the metric wave term \(M_P^2(|\partial_t h|^2-|\partial_3 h|^2)/8\). [Uncoupled tensor principal speed](https://arxiv.org/pdf/gr-qc/0402005#page=4)

Combining the principal terms gives
\[
\mathcal L_{\rm princ}
=\frac{M_P^2}{8}|\partial_t h|^2
-\frac{M_P^2+c_X^2x^2}{8}|\partial_3 h|^2,
\qquad
c_{\parallel,\mathrm{tensor}}^2=1+\frac{c_X^2 x^2}{M_P^2}>1 .
\]
This is a tensor characteristic of an actual family of arbitrarily small background solutions. It exceeds the metric light speed measured by the same local orthonormal frame. The flat-vacuum statement concerns the zero-background mediator value. A covariant modification that restores the metric tensor cone on nonzero backgrounds remains open.

## Replay

The exact rational replay checks the homogeneous constraint and the added connection-gradient term for both tensor components. It gives the squared tensor speed \(201/200\) at \(M_P=1,\ M=1/2,\ c_X^2=1/2,\ x_0=1/10\).

```text
python3 ch39-mediator-curved-tensor.py
```
