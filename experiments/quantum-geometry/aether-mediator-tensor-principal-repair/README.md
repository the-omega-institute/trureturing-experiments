# A mediator action that retains the metric tensor characteristic

The projected rough spatial derivative of a polar mediator produces a supermetric tensor characteristic on a nonzero mediator background. We replace the squared spatial derivative by covariant curl and divergence terms and use an exterior derivative for the time kinetic term. This keeps the flat quadratic action and restores the metric principal tensor polarizations at general background field values. [Nonzero-background tensor counterexample](https://github.com/the-omega-institute/trureturing-experiments/pull/1696) · [Research issue #1697](https://github.com/the-omega-institute/trureturing-experiments/issues/1697)

## Covariant kinetic terms

Let \(u\) be the unit timelike æther, and take a polar covector \(X_\mu\) with \(u^\mu X_\mu=0\). Put \(P_\mu{}^\nu=\delta_\mu{}^\nu+u_\mu u^\nu\), \(F_{\rho\sigma}=\nabla_\rho X_\sigma-\nabla_\sigma X_\rho\), and define
\[
E_\mu=P_\mu{}^\nu u^\rho F_{\rho\nu},\qquad
B_{\mu\nu}=P_\mu{}^\rho P_\nu{}^\sigma F_{\rho\sigma},\qquad
\Theta_X=P^{\mu\nu}\nabla_\mu X_\nu.
\]
Replace the mediator density by
\[
\tfrac12\left[
 E_\mu E^\mu
 -c_X^2\left(\tfrac12 B_{\mu\nu}B^{\mu\nu}+\Theta_X^2\right)
 -M^2 X_\mu X^\mu\right]
 +\beta M_P\sqrt{c_{14}}\,X^\mu u^\rho\nabla_\rho u_\mu.
\]
The same replacement can be made for each field in the multiplet. Around the flat vacuum with zero mediator fields, \(X_0^{(1)}=0\), hence \(E_i^{(1)}=\dot X_i\), \(B_{ij}^{(1)}=\partial_iX_j-\partial_jX_i\), and \(\Theta_X^{(1)}=\partial_iX_i\). Integration by parts gives
\[
\int_{\mathbb R^3}\left(\tfrac12 B_{ij}^{(1)}B_{ij}^{(1)}+
(\Theta_X^{(1)})^2\right)d^3x
=\int_{\mathbb R^3}\partial_i X_j\partial_i X_j\,d^3x .
\]
This follows by canceling the integral of the crossed gradient \(\partial_i X_j\partial_j X_i\) against that of the square of the divergence. It also holds for periodic perturbations. The flat actions coincide as quadratic functionals under these boundary conditions, with the same acceleration coupling. In particular the flat stability thresholds and local linear response calculations have the same coefficients.

## Principal tensor polarizations at a frozen point

At any point of a smooth background, freeze the metric, æther and mediator values and use the orthonormal æther frame \(u=(1,0,0,0)\). For a nonzero spatial wave vector \(\mathbf k\), choose a pure metric polarization satisfying \(h_{0\mu}=0\), \(k^i h_{ij}=0\) and \(h_i{}^i=0\), with \(\delta u=\delta X_{\rm covector}=0\). This is tangent to the two algebraic constraints, since \(h_{0\mu}=0\) and the background \(X\) is spatial. There are two such amplitudes. In a formulation with contravariant mediator variables the same variation has \(\delta X^\mu=-h^{\mu\nu}X_\nu\).

The highest-derivative metric variation of \(E_\mu\) and \(B_{\mu\nu}\) along this polarization vanishes. The exterior derivative uses partial derivatives of a covector, and the projection factors are algebraic. The possible metric derivative in \(\Theta_X\) comes from the trace of the connection variation. Its principal symbol is
\[
\delta_{\rm princ}\Theta_X
=-i X^r\left(k^i h_{ir}-\tfrac12 k_r h_i{}^i\right)=0.
\]
This calculation holds at every angle between the mediator and \(\mathbf k\). In the original rough derivative square, individual components of the same connection are retained and need not vanish.

For a Lagrangian quadratic in first derivatives, each kinetic square contributes to the second-order principal Hessian by the product of its principal first variations. Thus vanishing of these variations on the pure tensor direction also removes its mixed principal entries with the other fields. Variations of the algebraic coefficients or the background derivatives generate lower-order terms. The acceleration coupling contains only one derivative and contributes no second-order principal entry.

At \(c_{13}=0\) the æther action has no principal shear square. In the frozen æther frame a pure metric transverse trace-free polarization changes only æther shear among its kinematic derivatives at principal order. Therefore the two tensor polarizations obey the Einstein metric-null characteristic equation in the full modified principal symbol. The usual metric constraints have zero principal variation for these polarizations. In particular the tensor shift on the parallel wave of the nonzero-mediator comparison is absent in this modified action. [Baseline Einstein–æther tensor mode](https://arxiv.org/pdf/gr-qc/0402005#page=4)

The result gives the two metric tensor principal polarizations for general frozen field values. Other modes on curved backgrounds and the nonlinear coupled evolution remain open.

## Replay

The exact rational replay checks the flat curl–divergence identity and projects the principal connection variation for two independent tensor polarizations at oblique momentum. The projected divergence and the exterior terms vanish, while the rough spatial derivative retains a metric contribution.

```text
python3 ch39-mediator-tensor-principal-repair.py
```
