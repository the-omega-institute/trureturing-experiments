# Metric-cone support for scalar observables of acceleration mediators

The acceleration coupling allows a positive scalar sector below an inverse-mass moment bound. We study retarded responses of two local observables about the flat vacuum: the spatial curvature projected orthogonally to the æther and the projected divergences of the mediators. Their sources leave the lapse and shift equations unchanged, and the reduced response has a local energy proof of causal support. [Scalar stability bound](https://github.com/the-omega-institute/trureturing-experiments/pull/1681) · [Research issue #1683](https://github.com/the-omega-institute/trureturing-experiments/issues/1683)

## Local observables and sources

Use the flat direct Einstein–æther model at \(c_{13}=0\) and a finite family of polar mediators of masses \(M_j>0\), speeds \(0<c_j\le1\), and acceleration couplings \(\beta_j\). Put \(\alpha=c_{14}\in(0,2)\), \(h=2/\sqrt{\mathcal K\alpha}\), \(\mathcal K=2(2+3c_2)/c_2\) for \(c_2>0\), and \(c_S^2=h^2(2-\alpha)/2\). Use the projector \(P^{\mu\nu}=g^{\mu\nu}+u^\mu u^\nu\). The local observables are
\[
\mathcal R=P^{\mu\rho}P^{\nu\sigma}R_{\mu\nu\rho\sigma},
\qquad
\mathcal D_j=P^{\mu\nu}\nabla_\mu X_{j,\nu}.
\]
The background Riemann tensor and each background \(X_j\) vanish. Their first variations vanish on gauge directions, and the projectors in these variations can be evaluated in the flat rest frame. With the spatial curvature sign convention of the scalar action,
\[
\delta\mathcal R=\partial_i\partial_j h_{ij}-\Delta h_{ii}=-4\Delta\psi,
\qquad \delta\mathcal D_j=\partial_iX_{j,i},
\]
where the spatial scalar gauge has \(h_{ij}=2\psi\delta_{ij}\) in its scalar sector. The transverse metric and vector contributions to the first expression vanish. These linear sources contain neither the scalar lapse nor the metric shift.

With \(\Psi=M_P\sqrt{\mathcal K}\,\psi\), the nonzero momentum scalar constraints give the same kinetic and stiffness terms as the acceleration stability calculation. They can be represented by a local scalar \(\Psi\) and full spatial vectors \(Y_j\) with Lagrangian density
\[
\begin{split}
2\mathcal L={}&|\dot\Psi|^2-c_S^2|\nabla\Psi|^2\\
  &+\sum_j\bigl(|\dot Y_j|^2-c_j^2|\nabla Y_j|^2-M_j^2|Y_j|^2\bigr)
  -|B|^2-2h\nabla\Psi\cdot B,\qquad B=\sum_j\beta_jY_j.
\end{split}
\]
On gradient vectors \(Y_j=\nabla\sigma_j\) this gives the reduced scalar action. In a nonzero Fourier mode the canonical longitudinal amplitudes are \(K\sigma_j\). Each divergence source for \(Y_j\) acts by a gradient, and the \(\Psi\) coupling also acts by a gradient in the \(Y_j\) equations. The curls of the \(Y_j\) solve an independent homogeneous system with zero initial data before the source. Hence the local solutions for these sources stay in the gradient sector. A test source \(f\) for \(\mathcal R\) gives the wave force \(-4\Delta f/(M_P\sqrt{\mathcal K})\), and a source \(g_j\) for \(\mathcal D_j\) gives the force \(-\nabla g_j\) on \(Y_j\). The observable readouts are the final Laplacian or divergences. This realizes the physical source-to-observable kernels without an inverse spatial Laplacian on any input. At zero momentum all the displayed linear observables vanish on the spatial Fourier slice.

## A positive energy current

Let \(G=\nabla\Psi+(h/c_S^2)B\). The energy density of the local system can be written
\[
2e=|\dot\Psi|^2+c_S^2|G|^2
 +\sum_j\bigl(|\dot Y_j|^2+c_j^2|\nabla Y_j|^2+M_j^2|Y_j|^2\bigr)
 -\frac{\alpha}{2-\alpha}|B|^2.
\]
Pointwise weighted Cauchy–Schwarz gives
\[
|B|^2\le
\left(\sum_j\frac{\beta_j^2}{M_j^2}\right)
\left(\sum_j M_j^2|Y_j|^2\right).
\]
Thus the energy density is nonnegative under the scalar stability bound \(\sum_j\beta_j^2/M_j^2\le(2-\alpha)/\alpha\), including equality. The equations give \(\partial_t e+\nabla\cdot F=0\) in a source-free region, with
\[
F=-c_S^2\dot\Psi\,G-\sum_j c_j^2\sum_i \dot Y_{j,i}\nabla Y_{j,i}.
\]
For any unit normal \(n\), each wave-current term is bounded by its speed times the corresponding two squares in \(e\), using \(2|ab|\le a^2+b^2\). Consequently \(|n\cdot F|\le v e\) with \(v=\max(\{c_S\}\cup\{c_j\})\). The shrinking-cone estimate at speed \(v\) yields support in that cone. At scalar saturation, zero energy still forces all velocities to vanish, hence zero fields inside a backward cone with zero initial data. The lower-derivative mixing leaves the principal speeds \(c_S,c_j\).

The speed \(v\) is sharp for the full matrix of scalar observables. Rescale spacetime by \((t,\mathbf x)=\varepsilon(\hat t,\hat{\mathbf x})\) and scale source and output derivatives with their orders. In the rescaled equations the mixing derivative is multiplied by \(\varepsilon\) and the mass matrix by \(\varepsilon^2\). The Fourier stiffness stays nonnegative, so the retarded matrix for a velocity impulse has norm at most \(\hat t\) for each real momentum. Including the fixed rescaled derivative factors gives a polynomial bound, and dominated convergence against Schwartz tests gives a distributional limit to the uncoupled wave responses. The scalar curvature diagonal has two Laplacians applied to the scalar wave kernel. Each mediator divergence diagonal has one Laplacian applied to its own wave kernel, up to sign. These kernels retain nonzero wave-front terms because the spatial wave-front normal is nonzero. Any strictly smaller cone containing the full response would contain every rescaling and its distributional limit, in conflict with the fastest uncoupled front.

In the book fixture \(\alpha=1/2,\ c_2=1/4\), \(c_S^2=3/11\). When all mediator speeds are at most one and the scalar stiffness is stable, the entire matrix of the specified linear scalar response observables is supported in the metric cone. This result and the separate transverse twist estimate concern local linear observables at the specified vacuum. General curvature correlators, nonlinear dynamics and matching an interacting continuum remain open.

## Replay

The rational fixtures verify the completed energy, the sharp pointwise mass comparison, and a directional flux inequality for two mediators at the scalar moment boundary.

```text
python3 ch39-aether-spin-one-acceleration-scalar-locality.py
```
