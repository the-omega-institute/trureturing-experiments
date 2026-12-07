# An explicit axial tensor Hadamard state on a curved mediator vacuum

On the marked square-torus quarter-turn \(-1\) subalgebra of an aligned curved finite modified Einstein–æther vacuum, the transverse trace-free block with axial momentum is governed by an exactly solvable wave equation. It gives a regular Hadamard sector with the signed Peierls commutator of the axially averaged tensor action on the time–axis cylinder. [Aligned periodic vacuum family](https://github.com/the-omega-institute/trureturing-experiments/pull/1728) · [Research issue #1748](https://github.com/the-omega-institute/trureturing-experiments/issues/1748)

## Exact background and axial sector

Let \(s=1+\epsilon t>0\), with \(\epsilon>0\), and take a short periodic slab in this interval, with equal periods for \(x\) and \(y\). Set
\[
g=-dt^2+a(t)^2(dx^2+dy^2)+b(t)^2 dz^2,\qquad
a=s^{-1/2},\quad b=s^2,\qquad u=\partial_t,\qquad X_j=0.
\]
Use \(c_{13}=0,\ c_2=7/2\) and \(\alpha=c_{14}=1\). The exponent triple is \((-1/2,-1/2,2)\); it has sum one and sum of squares \(9/2=1+c_2\). The homogeneous lapse constraint holds. The volume factor \(a^2b=s\) makes both \(sK\) and \(s\operatorname{tr} K\) constant in proper time, which gives the metric evolution equation in the aligned homogeneous action. The æther acceleration and twist vanish, the expansion is spatially constant, and the zero mediators solve their equations. This is a curved solution for \(\epsilon\ne0\); for example \(R_{\hat x\hat y\hat x\hat y}=H_a^2=\epsilon^2/(4s^2)\) in the curvature convention used below. [Carruthers and Jacobson, aligned Bianchi I dynamics](https://arxiv.org/abs/1011.6466)

Restrict the linear perturbations to the Fourier sector independent of \(x,y\), and then to the marked square-torus quarter-turn \(-1\) subspace. The quarter-turn acts by minus one on symmetric trace-free transverse tensors. The other metric, æther and mediator components transform as scalars or transverse vectors under that turn. Hence the axial transverse trace-free metric block is a direct block of the linearized equations and their symplectic form. Its perturbation is invariant under the transverse average of any periodic infinitesimal diffeomorphism: the derivatives with respect to \(x,y\) average to zero, and the time shift of the transverse background metric is pure trace.

Write the transverse metric block as \(a^2 e^{2Q}\) with \(Q(t,z)\) real symmetric trace-free. Keep lapse one, shift zero, æther aligned and the other fields unperturbed for this second variation. The determinant is unchanged, so the full expansion of the æther is independent of \(Q\). Acceleration and twist vanish on the entire ansatz and \(c_{13}=0\) removes the separate æther shear term. In the ADM kinetic scalar the trace-free transverse part of extrinsic curvature contributes \(\operatorname{tr}(\dot Q^2)\) at quadratic order. The constant-\(z\) spatial two-tori have second fundamental form with zero trace, and their intrinsic curvature is zero. The three-dimensional spatial curvature contributes \(-b^{-2}\operatorname{tr}((\partial_z Q)^2)\) at quadratic order. Thus for the two orthonormal transverse polarization amplitudes \(q\) the quadratic action is
\[
\frac{M_P^2 V_\perp}{2}\int a^2 b\sum_q
       \left[(\dot q)^2-b^{-2}(\partial_z q)^2\right]\,dt\,dz ,
\]
where \(V_\perp\) is the transverse coordinate area. The variation has a positive time-derivative Hessian, and its characteristic cone is the restriction of the metric cone to \(t,z\).

## Exact mode state

Introduce \(\eta=-1/(\epsilon s)<0\), so \(d\eta=dt/b\) and \(a=\sqrt{-\epsilon\eta}\). Use the canonical field \(\varphi=M_P\sqrt{V_\perp}\,a q\) for either polarization. Its symplectic form is the scalar one in \(\eta,z\): the time-dependent rescaling changes the Lagrangian by a time boundary term when the cross term is integrated by parts. Its Fourier modes satisfy
\[
\varphi_k''+\left(k^2+\frac{1}{4\eta^2}\right)\varphi_k=0.
\]
For \(k\ne0\), take
\[
v_k(\eta)=\frac{\sqrt{-\pi\eta}}{2}\,H_0^{(1)}(-|k|\eta).
\]
The Bessel equation gives the mode equation. The Hankel Wronskian in its positive argument is \(-4i/(\pi(-|k|\eta))\). Including the derivative of the argument with respect to \(\eta\) gives \(v_k\overline{v_k}'-v_k'\overline{v_k}=i\). The covariance mode is \(v_k(\eta)\overline{v_k(\eta')}\). With unit-normalized spatial Fourier basis it is positive, and its antisymmetric part divided by \(i\) has equal-time derivative \(-1\) in the first time variable. This matches the retarded-minus-advanced convention for the canonical Hessian \(-\partial_\eta^2+\partial_z^2-1/(4\eta^2)\). For \(k=0\), choose the normalized mode \(v_0(\eta)=\sqrt{-\eta/2}\,[1+i\log((-\eta)/(-\eta_0))]\), whose Wronskian is \(i\). Its covariance supplies the zero-mode canonical commutator with a smooth kernel on compact interior intervals. The two tensor polarizations use the product state. [NIST DLMF Hankel Wronskian](https://dlmf.nist.gov/10.5.E5)

On compact subintervals of \(\eta<0\), \(v_k\) has full high-frequency asymptotics with leading term \((2|k|)^{-1/2}\exp(-i|k|\eta-i\pi/4)\). The differentiated expansion gives the same order in the amplitude after the oscillation is factored out. The two-point sum is the periodization of a classical oscillatory integral with phase \(k(z-z')-|k|(\eta-\eta')\) and nonzero leading amplitude \(1/(2|k|)\). It therefore has exactly the positive-frequency null relation of the time–axis cylinder. Multiplying by the smooth nonzero field normalization transfers this relation to \(q\) and transfers the canonical commutator to the original tensor action. Causal support is the metric cone projected to the cylinder. The observables on the original three-dimensional torus are smeared across the whole transverse torus. [NIST DLMF Hankel asymptotics](https://dlmf.nist.gov/10.17) · [Oscillatory integral wavefront argument](https://doi.org/10.1007/BF02392052)

The result covers the axially averaged tensor block on this exact curved solution. Its spatial smearing is over the full transverse torus, so it does not assert a pointwise three-dimensional local commutator. The arbitrary-direction coupled state and interacting relational observables remain open.

## Replay

The rational fixture checks the exact homogeneous constraint and curvature, the sign of the conformal potential, the Wronskian normalization, and the zero-mode fundamental solutions. The analytically controlled Hankel series determines the state.

~~~text
python3 ch39-curved-axial-tensor.py
~~~
