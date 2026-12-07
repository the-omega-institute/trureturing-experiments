# A covariant twist action for the transverse mediator

The flat [causal mediator comparison](https://github.com/the-omega-institute/trureturing-experiments/pull/1663) has a derivative coupling between the physical æther wave and a gapped spatial vector. We realize that coupling as part of an action for the metric, unit æther and an axial vector. The calculation concerns the linearized direct Einstein–æther model around the flat vacuum. The matter vacuum has zero classical field, and its quantum self-energy is outside this calculation. [Research issue #1662](https://github.com/the-omega-institute/trureturing-experiments/issues/1662)

## The covariant action

Use signature \((-+++)\), an oriented volume tensor with \(\epsilon^{0123}=+1\) in the flat rest frame, and the usual gravitational prefactor \(M_P^2/2\). Let \(u^\mu u_\mu=-1\), \(P_\mu{}^\nu=\delta_\mu{}^\nu+u_\mu u^\nu\), and take an axial covector \(X_\mu\) subject to \(u^\mu X_\mu=0\). Define
\[
T_\mu=P_\mu{}^\nu u^\rho\nabla_\rho X_\nu,\qquad
D_\alpha X_\mu=P_\alpha{}^\rho P_\mu{}^\sigma\nabla_\rho X_\sigma,\qquad
W^\mu=\epsilon^{\mu\nu\rho\sigma}u_\nu\nabla_\rho u_\sigma.
\]
Add the action
\[
S_X=\int d^4x\sqrt{-g}\left[
  \tfrac12\bigl(T_\mu T^\mu-c_X^2D_\alpha X_\mu D^\alpha X^\mu-M^2X_\mu X^\mu\bigr)
  +\kappa M_P\sqrt{c_{14}}\,T_\mu W^\mu
\right],
\]
with \(M>0\), \(0<c_X\le1\) and real \(\kappa\). Both \(T_\mu\) and \(W^\mu\) are axial under orientation reversal and their contraction is parity even. A multiplier may enforce \(u^\mu X_\mu=0\).

The Minkowski solution with \(u^\mu=(1,0,0,0)\) and \(X=0\) is stationary for \(S_X\). At first order \(X_0=0\), \(T_i=\dot X_i\), \(D_iX_j=\partial_iX_j\), and \(W^i=(\operatorname{curl} a)^i\), where \(a_i=\delta u_i\). The last identity uses the antisymmetry of the volume tensor to kill the connection. Variation of the projector, volume element and index contractions multiplies a vanishing background factor in each quadratic term. This gives free spatial-vector kinetic, gradient and mass terms plus \(\kappa M_P\sqrt{c_{14}}\,\dot X\cdot\operatorname{curl}a\).

## Transverse constraint and the local observable

In the vector sector write \(h_{0i}=B_i\), \(h_{ij}=\partial_i E_j+\partial_j E_i\), and \(\delta u^i=v_i\), with \(B,E,v\) transverse. Then \(a=v+B\) and the shift variable invariant under transverse coordinate changes is \(\mathcal B=B-\dot E\). With \(a,\mathcal B\) as the two independent amplitudes after quotienting by the spatial vector gauge, the first-order æther acceleration is \(\dot a_i\) and the spatial derivative is
\[
(\nabla_i u_j)^{(1)}
=\partial_i a_j-\tfrac12(\partial_i \mathcal B_j+\partial_j\mathcal B_i).
\]
Its trace vanishes. Its antisymmetric part depends only on \(a\). The symmetric part has coefficient \(c_{13}\) in the ordinary æther action. At \(c_{13}=0\), the remaining æther gradient term is \(-c_1|\nabla a|^2\) after spatial integration by parts, using \(c_3=-c_1\) and \(\int |\operatorname{curl}a|^2=\int|\nabla a|^2\) for transverse \(a\). The Einstein–Hilbert vector sector contributes \(M_P^2|\nabla\mathcal B|^2/4\). This follows from the square of the vector part of the extrinsic curvature, \(-(\partial_i\mathcal B_j+\partial_j\mathcal B_i)/2\).

With \(A=M_P\sqrt{c_{14}}\,a\) and \(c_A^2=c_1/c_{14}\), the resulting transverse quadratic density, up to divergences, is
\[
\frac{M_P^2}{4}|\nabla\mathcal B|^2
+\tfrac12\bigl(|\dot A|^2-c_A^2|\nabla A|^2+
|\dot X_T|^2-c_X^2|\nabla X_T|^2-M^2|X_T|^2\bigr)
+\kappa\dot X_T\cdot\operatorname{curl}A .
\]
Here \(X_T\) is the transverse part of \(X\). Varying \(\mathcal B\) at fixed \(a\) gives \(\Delta\mathcal B=0\); for the decaying or nonzero-momentum sector this gives \(\mathcal B=0\). A source tested against the local first-order twist \(W\) couples only through \(\operatorname{curl} A\) and leaves this equation homogeneous. In particular it enters the wave equation via a local divergence-free source. This avoids a spatial projection with nonlocal kernel in the twist-to-twist response.

The positive reduced transverse Hamiltonian, retarded cone estimate, and low-frequency Schur coefficient therefore follow from the two-vector calculation. More precisely, if \(0<c_A\le1\) and
\[
\kappa^2\le (1-c_A^2)(1-c_X^2),
\]
the retarded twist kernel has support in the future metric cone. The equality of its kernel with that from the two-vector system follows by solving with a curl source and zero initial data, so only transverse fields are excited. Differentiation by the final curl also preserves support. In canonical quantization of this linear sector, the twist commutator is proportional to the retarded-minus-advanced kernel and vanishes for spacelike separated tests. The inertia coefficient is \(\ell^2=\kappa^2/M^2\) in canonical normalization.

For \(c_1=c_2=c_4=1/4,\ c_3=-1/4\), \(c_A^2=1/2\) and the scalar and tensor squared speeds are \(3/11\) and \(1\). The scalar and tensor quadratic blocks have their original positive mode energies. A scalar æther covector is longitudinal, and neither it nor the tensor metric perturbation contributes to \(W^{(1)}\). The longitudinal \(X\) mode obeys an independent wave equation of speed \(c_X\) and mass \(M\). For \(c_X^2=1/2\) and \(\kappa=M=1/4\), the two modified transverse squared speeds are \((17\pm\sqrt{33})/32\) and \(\ell=1\). [Uncoupled mode speeds and polarizations](https://arxiv.org/pdf/gr-qc/0402005#page=4) · [Uncoupled mode energy signs](https://arxiv.org/pdf/0711.3822#page=3)

The action is covariant on oriented spacetimes. Positivity and the twist commutator support here are statements about its linear sector at the specified vacuum. Stability on curved or finite-\(X\) backgrounds, matching the matter continuum and the interacting relational operator remain open.

## Replay

The standard-library replay uses exact rationals for the projected spatial derivative, the cancellation of shift terms at \(c_{13}=0\), the quadratic shift term and the characteristic speed fixture.

```text
python3 ch39-aether-spin-one-covariant-mediator.py
```
