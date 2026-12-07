# Periodic Taub charges of a transverse mediator wave

On the flat marked three-torus, a transverse acceleration-coupled wave has positive quadratic energy. A traveling normal mode also has nonzero canonical spatial momentum. Both charges constrain whether the wave is tangent to a smooth family of exact periodic solutions. A homogeneous volume velocity can cancel the energy charge, while the spatial charge still requires independent cancellation. [Acceleration-coupled transverse action](https://github.com/the-omega-institute/trureturing-experiments/pull/1677) · [Homogeneous shape constraint](https://github.com/the-omega-institute/trureturing-experiments/pull/1728) · [Research issue #1729](https://github.com/the-omega-institute/trureturing-experiments/issues/1729)

## Translation charges at a periodic vacuum

Let \(\Phi_\epsilon\) be a smooth curve of exact configurations solving the equations of the covariant finite mediator action. Its reference solution is the flat torus with constant æther and zero mediators. Write \(h=\partial_\epsilon\Phi_\epsilon|_0\). Every background translation \(\xi\) fixes all background fields. On a closed Cauchy surface the covariant presymplectic pairing satisfies
\[
\Omega_{\Phi_\epsilon}(\partial_\epsilon\Phi_\epsilon,\mathcal L_\xi\Phi_\epsilon)=0 .
\]
Indeed the on-shell Iyer–Wald current with one diffeomorphism slot is an exact spatial derivative when the other slot solves the linearized equations. Its integral on the torus vanishes. Differentiating in \(\epsilon\) at the invariant background gives the necessary conditions \(\Omega_{\Phi_0}(h,\mathcal L_\xi h)=0\). This holds even when the second-order correction contains inhomogeneous fields. Einstein boundary terms change the potential by a variation or spatial divergence and leave the integrated pairing on the torus. [Iyer and Wald, covariant presymplectic identity](https://arxiv.org/abs/gr-qc/9403028) · [Brill and Deser, closed flat-space constraints](https://doi.org/10.1007/BF01645610)

Use \(c_{13}=0\) and a nonzero-momentum transverse wave. The transverse metric shift is an auxiliary Einstein gradient square, stationary at zero in the transverse spatial metric gauge. At fixed covariant æther component it does not enter the acceleration vertex. The flat quadratic action of the modified kinetic terms is the same as the acceleration-coupled action. For a single transverse polarization use normalized coordinates \(A,X_j\) and couplings \(\beta_j\). Its Lagrangian density is
\[
\tfrac12(\dot A^2-c_A^2|\nabla A|^2)
 +\tfrac12\sum_j(\dot X_j^2-c_j^2|\nabla X_j|^2-M_j^2X_j^2)
 +\sum_j\beta_j X_j\dot A .
\]
Eliminating the auxiliary shift in the action preserves the restricted canonical pairing since the shift has no physical velocity. The canonical momenta in this pairing are \(p_A=\dot A+\sum_j\beta_jX_j\) and \(p_j=\dot X_j\). The velocity-linear term cancels in the Hamiltonian evaluated in velocities. Thus \(H_T\) is the integral of the sum of the kinetic, gradient and mass squares with coefficient \(1/2\). With
\(\Omega(\delta_1,\delta_2)=\int(\delta_1 p\,\delta_2 q-\delta_2p\,\delta_1q)\), its pairing with the time translate is \(2H_T\), by the quadratic Hamilton equations. Its pairing with a spatial translate is \(2P_i\), where \(P_i=\int(p_A\partial_iA+\sum_jp_j\partial_iX_j)\), by periodic integration by parts. The acceleration term is present in this momentum.

## A traveling normal mode

For \(k\ne0\), \(K=|k|\), and positive frequency \(\omega\), take \(A=A_0\cos(k\cdot x-\omega t)\) and \(X_j=x_j\sin(k\cdot x-\omega t)\). Let \(a=c_A^2K^2\) and \(d_j=M_j^2+c_j^2K^2\). The transverse equations reduce to
\[
(a-\omega^2)A_0=\omega\sum_j\beta_jx_j,\qquad
(d_j-\omega^2)x_j=\omega\beta_jA_0 .
\]
For example one mediator with \(K=1,\ c_A^2=3/4,\ c_X^2=1/4,\ M^2=1/2,\ \beta=1/4\) admits \(\omega=1,\ A_0=1,\ x=-1\). Its energy per spatial volume is \(7/8\).

For any such nonzero real mode, integrate using the equal spatial averages of sine squared and cosine squared. The mode equations give
\[
H_T=\frac{\operatorname{Vol}}{2}\omega
 \left[\omega\left(A_0^2+\sum_jx_j^2\right)+A_0\sum_j\beta_jx_j\right],\qquad
P_i=-\frac{k_i}{\omega}\,H_T .
\]
The sign of \(P_i\) is the convention for the generator of \(\partial_i\). The energy is strictly positive, so the traveling mode carries a nonzero Taub momentum as well as its energy charge. A pure nonzero transverse perturbation with positive energy fails the time Taub condition regardless of its spatial momentum.

## What a homogeneous volume perturbation can cancel

Write \(T\) for the first-order homogeneous trace of extrinsic curvature. Its quadratic Hamiltonian is
\[
H_{\rm vol}=-\frac{M_P^2\operatorname{Vol}}2(2/3+c_2)T^2 .
\]
Its spatial momentum vanishes. Its pairing with the nonzero wave has no mixed term because the wave has zero spatial average. One can choose the magnitude of \(T\) to cancel \(H_T\), leaving the traveling-wave momentum unchanged. For a standing wave with equal opposite traveling components the spatial momentum vanishes by reflection symmetry. In the rational example, take \(A=\cos z\cos t\), \(X=\cos z\sin t\) in each of two orthogonal transverse polarizations. Together they have the same energy as the single traveling mode. With \(M_P^2=1,\ c_2=13/12\), the homogeneous velocity \(T=1\) cancels the time charge in both examples and all four charges vanish for the standing control. These are necessary conditions from the exact equations. Nonlinear sufficiency for the standing-wave data remains open.

## Replay

The rational replay checks the coupled traveling mode, the momentum from its canonical pair, and the separate homogeneous volume cancellation.

```text
python3 ch39-periodic-taub-spin-one.py
```
