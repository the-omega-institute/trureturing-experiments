# Quantum vorticity of the marked fluid reference

For the free marked material-label action on a fixed flat torus, the transverse modes are canonical free particles. Even a nonstationary state with an ordinary distributional label covariance has a singular static vorticity covariance. Its cotangent directions include both signs at zero temporal frequency, so the acoustic positive-frequency condition cannot apply to the full marked-label algebra. Reducing at zero linear relabeling charge leaves the ordinary longitudinal acoustic modes. [Research issue #1846](https://github.com/the-omega-institute/trureturing-experiments/issues/1846)

## Free quadratic label dynamics

Use the rank-three fluid action on a prescribed flat spacetime \(\mathbb R\times\mathbb T^3\), with constant positive number density \(n_0\), rest flow, and material labels \(Z^i=x^i\). This is the free fixed-geometry sector of the material action. Write \(\pi=Z-x\) in the marked chart, so at quadratic order
\[
 n=n_0\left[1+\operatorname{div}\pi+
       \tfrac12\big((\operatorname{div}\pi)^2-\partial_i\pi^j\partial_j\pi^i
                   -|\dot\pi|^2\big)\right]+O(\pi^3).
\]
The determinant terms come from \(n=n_0\det(I+\partial\pi)\sqrt{1-|b|^2}\) and \(b=-(I+\partial\pi)^{-1}\dot\pi\). On the torus the integral of \((\operatorname{div}\pi)^2-\partial_i\pi^j\partial_j\pi^i\) vanishes by integration by parts. Expanding \(-\rho(n)\) with \(\rho(n)=C n^{1+w}\), \(0<w<1\), gives the quadratic action
\[
 S_2=\tfrac m2\int\bigl(|\dot\pi|^2-w|\operatorname{div}\pi|^2\bigr)\,dt\,d^3x,
 \qquad m=n_0\rho'(n_0)=\rho_0+p_0>0 .
\]
This is the linear compression and vorticity splitting of the fluid action. [Material-label realization](https://github.com/the-omega-institute/trureturing-experiments/tree/019029860e400d18ae8fbcc5d50592b11d6d9632/experiments/quantum-geometry/material-action) · [Comoving-coordinate effective action](https://arxiv.org/abs/hep-th/0512260)

Let \(p=m\dot\pi\) be the linear canonical momentum. Every real transverse Fourier direction with a unit \(L^2\) polarization gives a canonical pair \(q,p\), evolving as \(q(t)=q(0)+tp(0)/m\), \(p(t)=p(0)\). For its Weyl covectors the time step maps the pair \((a,b)\) to \((a,b+ta/m)\), where \(a\) pairs with \(q\). The existing Lean Weyl-shear obstruction excludes a regular state invariant under any fixed nonzero time step when the marked transverse pair is present. The continuity assumption is the one in that frozen result. [Frozen discrete Weyl shear obstruction](https://github.com/the-omega-institute/trureturing/blob/d6c623d0f13df2b6761d6d2e5ef0ffcb86663a73/D5/S3/Quantum/Analysis/NullConeGravity/DiscreteWeylShear.lean)

## Uncertainty forces a horizontal wavefront

The following obstruction uses no invariance in time or space. Assume the free canonical algebra has a positive state in which the ordinary two-point distribution of the three marked label displacements exists, with their canonical momentum defined by differentiation. It suffices to assume finite smeared second moments and the corresponding distributional kernels. The local vorticity component
\[
 J_{\rm v}=\partial_1p_2-\partial_2p_1
\]
is independent of time because \(\dot p=m w\nabla\operatorname{div}\pi\). Its equal-time operators commute, and hence its spacetime covariance is real for real test pairs and independent of both times.

For positive integers \(n\), take the unit real transverse spatial mode \(e_n=N\cos(nx^1)e_2\) and \(s_n=N\sin(nx^1)\), with the same spatial \(L^2\) normalization \(N\). The reference-epoch variables \(q_n=\pi_0(e_n)\), \(p_n=p_0(e_n)\) can be extracted using smooth compact time tests. Use unit-integral test weights and a vanishing first time moment for \(q_n\), because its transverse evolution is affine in time. This uses ordinary spacetime smears rather than a restriction of a general two-point distribution to a time slice. The pair has \([q_n,p_n]=i\). Positivity and Cauchy–Schwarz give \(\omega(q_n^2)\omega(p_n^2)\ge1/4\), by the imaginary part of \(\omega(q_n p_n)\).

The fixed compact test seminorm for the label two-point distribution bounds \(\omega(q_n^2)\le C(1+n)^{N_0}\), where \(N_0\) is some nonnegative integer and \(C>0\). Integration by parts gives \(J_{\rm v}(s_n)=-n p_n\). Therefore
\[
 \omega\bigl(J_{\rm v}(s_n)^2\bigr)\ \ge\
       \frac{n^2}{4C(1+n)^{N_0}} .
\]
If the spatial vorticity covariance were smooth, its pairing with \(s_n\otimes s_n\) would decay faster than every inverse power of \(n\), by Fourier integration by parts. The lower bound disproves smoothness. Since the kernel is constant in both time coordinates, its nonzero wavefront is in cotangent directions with zero temporal components. Its reality implies simultaneous reversal symmetry of the wavefront covectors. Consequently it cannot have a two-point wavefront relation putting the first leg in a proper future cotangent cone and the second in its negative, where the future cone and its negative meet only at zero. For a nonzero leg, the same relation would have to allow its opposite.

The obstruction concerns the simultaneous marked label and vorticity observables. Positive nonstationary distributional states of the free system still exist. For example at an epoch use Gaussian Cauchy data for each mode with reciprocal canonical variances and polynomial symbol weights, and evolve the transverse pairs by their free shears. The covariance then has finite distribution order.

## Restriction at zero relabeling charge

An infinitesimal volume-preserving material relabeling at this background acts on the displacement by an arbitrary divergence-free field, including constants. The linear momentum map is \(\eta\mapsto\int p\cdot\eta\,d^3x\). At zero linear charge, the entire transverse momentum vanishes. Its conjugate transverse displacements then lie in the radical of the restricted symplectic form and disappear on quotienting by those shifts. The remaining nonzero Fourier modes are longitudinal oscillators of frequency \(\sqrt w\,|k|\). The spatially constant modes are removed by the constant relabelings as well. These positive oscillators give the regular flat acoustic vacuum on the reduced algebra. The reduction removes the marked transverse label readouts used in the uncertainty argument. A construction of the full coupled curved quantum state with material labels remains open.

## Replay

Run the standard-library script with Python 3.

    python3 -B ch39-vortical-reference.py

It checks the kinetic sign, vanishing transverse restoring form, linear charge reduction and the mode-wise uncertainty budget in a polynomial Gaussian fixture where the vorticity covariance is singular. The obstruction for arbitrary distributional states follows from the seminorm argument above.

