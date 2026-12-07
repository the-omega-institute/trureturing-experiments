# Causal response of the full linear æther gradient

A flat æther has four linear derivative observables: acceleration, shear, expansion and twist. The acceleration–shear response already includes its scalar, vector and tensor projector cancellations. We add the expansion and twist sources and prove cone support for the entire joint response. [Acceleration and shear matrix](https://github.com/the-omega-institute/trureturing-experiments/pull/1692) · [Research issue #1693](https://github.com/the-omega-institute/trureturing-experiments/issues/1693)

Use the flat direct \(c_{13}=0\) acceleration-mediator model with \(\alpha=c_{14}\in(0,2)\), \(c_2>0\), positive speeds and masses, and \(\sum_j\beta_j^2/M_j^2\le(2-\alpha)/\alpha\). Define \(Q^\theta=M_P\,\delta(\nabla_\mu u^\mu)\) and \(Q^w_i=M_P\,\delta W_i\), where \(W^\mu=\epsilon^{\mu\nu\rho\sigma}u_\nu\nabla_\rho u_\sigma\) is the twist in the orientation \(W_i^{(1)}=(\operatorname{curl}a)_i\). Use acceleration and shear normalizations \(Q^a_i=M_P\sqrt\alpha\,\delta(u^\nu\nabla_\nu u_i)\) and \(Q^s_{ij}=M_P\delta\sigma_{ij}\). These observables are gauge invariant at the linear flat vacuum because the background derivative of \(u\) vanishes.

## Expansion and the shared scalar shift

Use the scalar time gauge \(u_i=0\), the spatial scalar gauge \(h_{ij}=2\psi\delta_{ij}\), and the longitudinal shift \(N_i=\partial_i B\). Write \(S=\Delta B\), \(\mathcal K=2(2+3c_2)/c_2\) and \(\Psi=M_P\sqrt{\mathcal K}\,\psi\). The normalized scalar observables are
\[
Q^\theta=M_P(3\dot\psi-S),\qquad
Q^s_{ij}=-M_P S\,T_{ij},\qquad T_{ij}=n_i n_j-\delta_{ij}/3
\]
for \(\mathbf k=Kn\), \(K>0\). Indeed the expansion is the trace of the linear extrinsic curvature, and the shear is its trace-free part. Neither has a lapse term. The homogeneous shift value is \(S_0=(2+3c_2)\dot\psi/c_2\) and its quadratic term is \(-M_P^2c_2(S-S_0)^2/2\).

With local source \(+\int (\eta Q^\theta+H:Q^s)\), the shift varies by \(\delta S=-(\eta+H:T)/(M_Pc_2)\). The reduced action consequently has a source-only term \(+(\eta+H:T)^2/(2c_2)\). The dynamical outputs are
\[
Q^\theta_{\rm dyn}=-d_\theta\dot\Psi,\qquad
Q^s_{{\rm dyn},ij}=-d_s T_{ij}\dot\Psi,\qquad
d_\theta=\frac{2}{c_2\sqrt{\mathcal K}},\quad d_s=\frac{\sqrt{\mathcal K}}2.
\]
Let \(G_\Psi\) be the causal scalar wave inverse from the local scalar–vector extension, with unit initial velocity in \(\Psi\). At Laplace frequency \(\tau>0\) set \(f_\Psi=1-\tau^2G_\Psi\). Two derivative vertices of strengths \(d_1,d_2\) give \(-d_1d_2+d_1d_2 f_\Psi\), with the first term a contact. The expansion self-response therefore has contact \(c_2^{-1}-d_\theta^2=3/(2+3c_2)\), which is local. Its noncontact scalar coefficient \(d_\theta^2f_\Psi\) is causal without any projector.

For expansion and shear the shift contact is \(T_{ij}/c_2\), which cancels the derivative contact because \(d_\theta d_s=1/c_2\). The remaining tensor multiplier in either direction is \(f_\Psi T_{ij}/c_2\). The scalar kernel \(f_\Psi\) is causal and radial, with \(f_\Psi(\tau,0)=0\) because \(G_\Psi(\tau,0)=1/\tau^2\). One spatial Newton inverse therefore preserves support of its time-smeared spatial distribution. Two local spatial derivatives of that potential account for the \(n_in_j\) term, while the \(\delta_{ij}\) term is already local.

Expansion and acceleration involve no shared algebraic source term. The acceleration source for \(\Psi\) has multiplier \(h(1-R)i\mathbf k\cdot J\), where \(h=2/\sqrt{\mathcal K\alpha}\) and \(R\) is the mediator-only causal response from the acceleration–shear calculation. The expansion readout differentiates \(\Psi\) in time with coefficient \(-d_\theta\). Conversely the expansion source drives \(\Psi\) with the adjoint temporal derivative, and the acceleration readout on that solution is \(-h(1-R)i\mathbf k\Psi\). Both transfers have multiplier \(-d_\theta h\,i k_l\,\tau(1-R)G_\Psi\). Their factors are local derivatives or convolutions of causal scalar kernels, with no remaining projector.

## Twist and the full gradient

Twist is purely transverse and \(Q^w=\operatorname{curl}A/\sqrt\alpha\). It is independent of the auxiliary vector shift, whereas the vector shear contains that shift. The twist source enters the transverse wave through a local curl and keeps the shift equation homogeneous in the absence of a shear source. The curl on the source or on the output annihilates the longitudinal projection. The twist self-response and its cross responses with acceleration and shear are local derivatives of the transverse retarded wave kernel. The expansion–twist cross response vanishes by spin separation. These twist statements hold in both source directions because curl is its own spatial adjoint.

The joint retarded response of the four kinematic observables is therefore supported in the cone of speed \(\max(\{1,c_A,c_S\}\cup\{c_j\})\), including scalar stability saturation. The four components reconstruct the full first derivative \(\delta(\nabla_\mu u_\nu)\) by background tensor contractions. In the rest frame the nonzero candidate temporal part is \(\delta(\nabla_0 u_i)=\delta a_i\), while differentiation of \(u^\nu u_\nu=-1\) gives \(\delta(\nabla_\mu u_0)=0\). The spatial part is recovered from its symmetric trace-free part, trace and antisymmetric part. These are local linear relations. Thus the retarded response for the full linear derivative has metric-cone support in the book fixture. The advanced response has the reflected support, and their difference gives spacelike vanishing of the free commutator of these linear observables. The result applies to the specified flat quadratic theory.

## Replay

The exact rational replay checks the expansion contact, the shared shift cancellation, the scalar remainder and the curl annihilation of the longitudinal component.

```text
python3 ch39-aether-gradient-joint.py
```
