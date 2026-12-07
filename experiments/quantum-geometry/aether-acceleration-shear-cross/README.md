# Causal support of the mixed æther acceleration and shear response

The complete acceleration and shear self-responses have speed-cone support in the flat acceleration-mediator model. Their joint response also requires the mixed entries. We derive both mixed kernels from the same local source action and check the remaining spatial projector. [Acceleration response](https://github.com/the-omega-institute/trureturing-experiments/pull/1688) · [Shear response](https://github.com/the-omega-institute/trureturing-experiments/pull/1690) · [Research issue #1691](https://github.com/the-omega-institute/trureturing-experiments/issues/1691)

Use the flat \(c_{13}=0\) direct Einstein–æther fixture with \(\alpha=c_{14}\in(0,2)\), \(c_2>0\), and the finite acceleration mediator multiplet. Assume \(M_j,c_j,c_A>0\) and the scalar stability bound \(\sum_j\beta_j^2/M_j^2\le(2-\alpha)/\alpha\). Set \(\mathcal K=2(2+3c_2)/c_2\), \(h=2/\sqrt{\mathcal K\alpha}\) and \(c_S^2=h^2(2-\alpha)/2\). Let \(Q^a_i=M_P\sqrt\alpha\,\delta(u^\nu\nabla_\nu u_i)\) and \(Q^s_{ij}=M_P\delta\sigma_{ij}\). Add \(+\int(J\cdot Q^a+H:Q^s)\) for a vector \(J\) and a symmetric trace-free tensor \(H\).

Use the spatial Fourier derivative \(i\mathbf k\), put \(s=|\mathbf k|^2\), and take a positive real Laplace frequency \(\tau\). The scalar transfer functions are
\[
J_m=\sum_j\frac{\beta_j^2}{\tau^2+M_j^2+c_j^2s},\quad
R=\frac{J_m}{1+J_m},\quad
G_A=(\tau^2+c_A^2s+\tau^2J_m)^{-1},\quad
G_\Psi=(\tau^2+c_S^2s-h^2sR)^{-1}.
\]
Write \(g_V=\tau G_A\) and \(g_L=\tau(1-R)G_\Psi\).

## The two cross transfers

In the transverse sector, the acceleration vertex is \(\dot A_T\) and the dynamical shear vertex is \(\partial_{(i} A_{T,j)}/\sqrt\alpha\). The auxiliary vector shift couples only to \(H\). With only \(J\) applied the wave force is \(-\dot J_T\), giving the vector shear
\[
-\frac{i}{\sqrt\alpha}\,g_V\, k_{(i}P_{T,j)l}J_l.
\]
With only \(H\) applied the transverse wave force is \(-P_T\operatorname{div}H/\sqrt\alpha\) and the acceleration output differentiates the resulting wave in time. These give the same transfer tensor with output and input indices exchanged at fixed \((\tau,\mathbf k)\).

In the scalar sector, the lapse elimination gives the dynamical acceleration \(W=-h\nabla\Psi-\sum_j\beta_jY_j\) in the local scalar–vector extension, with the separate instantaneous acceleration contact. The scalar shear is \(-\sqrt{\mathcal K}\,\dot\Psi (n_in_j-\delta_{ij}/3)/2\), where \(n=\mathbf k/\sqrt s\). The scalar shift elimination gives an instantaneous shear contact. The lapse and shift squares are separate at this order, so their source corrections give no mixed contact.

A vector force for \(W\) enters the local equations as \(h\,\operatorname{div}J\) on \(\Psi\) and \(-\beta_jJ\) on \(Y_j\). Solving the mediator equations gives \(\sum_j\beta_jY_j=-R(J+h\,i\mathbf k\,\Psi)\). Therefore \(\Psi=h(1-R)G_\Psi i k_lJ_l\). With a scalar shear source alone, the force for \(\Psi\) is \(+\sqrt{\mathcal K}\,\tau H:(nn^{\mathsf T}-I/3)/2\). The scalar acceleration in that case is \(-h(1-R)i\mathbf k\Psi\). Thus the scalar transfer in either direction, in the same index convention, is
\[
-\frac{i}{\sqrt\alpha}\,g_L (n_in_j-\delta_{ij}/3)k_l.
\]
Neither mixed entry acquires an instantaneous contact from a time derivative, since each contains only one temporal vertex and the wave inverse has the canonical retarded initial displacement zero. The tensor shear has no acceleration vertex.

## Removing the mixed projector

Combining the sectors gives the common tensor at nonzero momentum
\[
-\frac{i}{\sqrt\alpha}\left[
g_V\,k_{(i}\delta_{j)l}+(g_L-g_V)\frac{k_i k_j k_l}{s}
-\frac{g_L}{3}\delta_{ij}k_l
\right].
\]
The symmetrization in \(i,j\) includes a factor of one half. This tensor is trace-free in \(i,j\). Its two scalar kernels are radial and causal. For \(g_V\) use the time derivative of the local transverse wave response. For \(g_L\) use the time derivative of the local \(\Psi\)-to-\(\Psi\) response convolved with the identity contact minus the mediator-only kernel \(R\). The latter is the \(\beta\)-weighted response of the local species wave system with mass matrix \(\operatorname{diag}(M_j^2)+\beta\beta^{\mathsf T}\). This factorization uses only scalar kernels that have an independent local representation. Convolution preserves the common retarded cone, since it is closed under addition and compact time support makes the causal convolution well defined locally.

For each \(\tau>0\),
\[
g_V(\tau,0)=\frac{1}{\tau(1+J_m(\tau,0))}=g_L(\tau,0).
\]
Thus the spatial mean of their difference vanishes as a time distribution by uniqueness of the Laplace transform. Smear the difference in time so its radial spatial distribution is compactly supported in the largest corresponding cone ball. A radial compact distribution of zero total mass has a Newton potential supported in the same ball, because its exterior harmonic monopole vanishes. Three spatial derivatives of that potential give the cubic projector term. The other terms use only local derivatives. This proves support of both mixed entries in the cone with speed \(\max(\{c_A,c_S\}\cup\{c_j\})\), including at the scalar stability threshold.

Together with the self-responses, the complete retarded matrix of acceleration and shear has support in the cone with speed \(\max(\{1,c_A,c_S\}\cup\{c_j\})\). This is the metric cone in the book fixture. The proof concerns the specified joint linear observables at the flat vacuum.

## Replay

The replay checks the rest identity, the equivalence of modal and assembled tensor formulas, the trace and the reverse transfer in rational arithmetic. It uses nonzero couplings at scalar stability saturation.

```text
python3 ch39-aether-acceleration-shear-cross.py
```
