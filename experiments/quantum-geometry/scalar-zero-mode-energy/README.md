# The spatial mean-energy constraint of the centered Einstein stencil

The spatially averaged linearized Hamiltonian constraint vanishes at every time on a spatial torus. For the point-split free scalar source, a nonzero stress expectation has positive mean energy throughout the global stability bound. It therefore cannot drive the full linearized equation on the stipulated flat torus. The obstruction already occurs with arbitrary time data. [Research issue #1318](https://github.com/the-omega-institute/trureturing-experiments/issues/1318) · [Free scalar stress](../scalar-spin2-source/README.md)

## The spatial constraint with arbitrary time data

Use centered differences with time step \(\tau>0\) and spatial steps \(a_i>0\). At any spatial Fourier mode with \(\sin k_i=0\) in every spatial coordinate, all spatial difference symbols vanish. Let \(H\) be the trace-reversed perturbation and write \(C_\nu=D^\mu H_{\mu\nu}\). On this spatial sector \(C_\nu=-D_0H_{0\nu}\) and \(\Box=-D_0^2\). In \(E_{0i}\) the temporal second difference of \(H_{0i}\) cancels \(D_0C_i\). In \(E_{00}\), the terms have coefficients \(1,-2,1\) on \(D_0^2H_{00}\). Thus \(E_{0\nu}=0\) for every time sequence of metric amplitudes in this sector. The sector includes the spatial average and, on even periods, the centered checkerboards.

At the same spatial modes, exact conservation gives \(D_0T_{0\nu}=0\). The temporal source components are constant separately on the two time parities. If the supplied source vanishes in the past, both constants are zero. This recovers the corresponding constraint in the retarded construction. [Retarded solution with past data](../retarded-spin2-source/README.md)

## Positivity and the equality case

Take a finite harmonic field on the spatial torus, with real time angles, one common mass \(m\ge0\), and Hermitian matrix values. Combine repeated characters modulo \(2\pi\) in all coordinates and write the coefficients as \(\Phi_p\), with \(\Phi_{-p}=\Phi_p^\dagger\). For real scalar fields the same formulas reduce to scalar products. Let \(\rho\) be one fixed positive density matrix. Average the expected source over space and take its Cesàro mean in time. Character orthogonality keeps only pairs \(p,-p\). Their total covector \(R\) is zero, so the point-split stress kernel is \(B_\mu B_\nu\) with \(B_\mu=\sin(2p_\mu)/(2a_\mu)\), where \(a_0=\tau\). Thus
\[
 \overline{\langle T_{00}\rangle}
 =\sum_p\frac{\sin^2(2p_0)}{8\tau^2}
 \left(\|\Phi_p\sqrt{\rho}\|_{\rm HS}^2+
       \|\Phi_p^\dagger\sqrt{\rho}\|_{\rm HS}^2\right).
\]
In particular, a nonzero coefficient visible on the state support gives a strictly positive contribution if \(\sin(2p_0)\ne0\). Under strict stability \(C+\tau^2m^2<1\), where \(C=\sum_i(\tau/a_i)^2\), the pointwise mode weight \(\sin^2(2p_0)/(4\tau^2)\) is at least \((1-C-\tau^2m^2)\sin^2(p_0)/\tau^2\).

If the average vanishes, both products with \(\sqrt\rho\) vanish for every mode with \(\sin(2p_0)\ne0\). Every expected symmetrized product using one such mode vanishes by the Hilbert–Schmidt inner product. For the surviving pairs, assume \(C+\tau^2m^2\le1\). An input with \(p_0=0\bmod\pi\) requires \(m=0\) and all spatial components \(0\bmod\pi\). An input with \(p_0=\pi/2\bmod\pi\) requires equality in global stability and every spatial component \(\pi/2\bmod\pi\). Two inputs of the same type have \(R=B=0\). A mixed pair is massless, has null \(R\), and satisfies \(B=\pm R/2\), so its entire tensor kernel also vanishes. Hence zero average implies zero expected stress. Combining this with the spatial constraint shows that the full linearized equation on the flat spatial torus is solvable for the unprojected expectation exactly when that expectation is zero.

For the massless exact replay at \(\tau=1,a_i=2\), one real cosine contributes mean energy \(1/8\). The positive-mass fixture has the same mean. An upper-edge massless cosine at the CFL equality can have identically zero point-split stress. The replay checks the full centered \(0\nu\) components on a nonperiodic polynomial-in-time perturbation with both uniform and checkerboard spatial profiles.

## An expanding continuum comparison

A spatially flat homogeneous continuum model with a massless homogeneous scalar can instead have positive energy on a three-torus. With scale factor \(b(0)=1\) and initial energy \(\rho_0>0\), its Einstein constraint gives \(6H_0^2=16\pi G\rho_0\). The expanding branch has
\[
 b(t)=(1+3H_0 t)^{1/3},\qquad
 \dot\phi(t)=\sqrt{2\rho_0}\,b(t)^{-3}.
\]
The scale of the initial extrinsic curvature is proportional to \(\sqrt{\rho_0}\). This calculation uses the nonlinear continuum equations of the supplied homogeneous model and describes a different background from the fixed flat spacetime. [Continuum linearization and integrated constraints](https://authors.library.caltech.edu/records/1rvw5-ehg40)

~~~sh
python3 experiments/quantum-geometry/scalar-zero-mode-energy/ch39-scalar-zero-mode-energy.py
~~~
