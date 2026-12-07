# Transport of both horizontal marked polarizations

Project the curved marked LRS reference along its distinguished spatial axis. Both transverse material polarizations then have an exact shear at every nonzero horizontal Fourier mode. A single second-order spatial multiplier and two componentwise vorticity corrections transport the vector strain to one fixed volume epoch. In one regular Gaussian representation the transported mixed vector density has strongly commuting spectral projections for nonnegative tests with metric-spacelike cylindrical supports. [Research issue #1925](https://github.com/the-omega-institute/trureturing-experiments/issues/1925) · [One-polarization horizontal transport](https://github.com/the-omega-institute/trureturing-experiments/tree/0f6428377e3c4849bdb28367499e15c77992a771/experiments/quantum-geometry/horizontal-spacetime-transport)

## Two exact displacement rows

On the homogeneous positive-density reference take spatial metric \(\operatorname{diag}(a^2,a^2,b^2)\) and \(c_{13}=0\), with aligned æther and zero background mediator. Average the fixed material-volume strain and vorticity over the distinguished \(z\) direction before taking their products. At each horizontal \(k\ne0\), write \(r=|k|\), \(e=k/r\) and \(\zeta=Je\), where \(J(x,y)=(-y,x)\). The time-independent change of components leaves the lattice intact. The transverse displacements \(q_s\), \(s=\zeta,z\), are perpendicular to \(e\).

Gauge away both \(h_{e\zeta}\) and \(h_{ez}\) on this mode. The part of the quadratic Einstein shift action in these two transverse channels is
\[
 \frac{mv r^2}{4a^2}\bigl(a^2B_\zeta^2+b^2B_z^2\bigr).
\]
The two derivative components of the extrinsic curvature are orthogonal and trace-free. Covariant æther tilt removes shift dependence from the linear exterior and acceleration terms, the transverse shift has zero divergence in the expansion term, and the background mediator vanishes. The fluid contributes \(D_0\mathfrak h\gamma_{ss}(\dot q_s-B_s)^2/2\) in each channel. These rows give
\[
 \dot p_s=0,\qquad
 \dot q_s=\left(S_{0,s}+\frac{S_{1,s}}{r^2}\right)p_s,\qquad
 S_{0,s}=\frac{1}{D_0\mathfrak h\gamma_{ss}},\quad
 S_{1,s}=\frac{2a^2}{mv\gamma_{ss}},
 \qquad \gamma_{\zeta\zeta}=a^2,\quad\gamma_{zz}=b^2.
\]
Thus the second polarization has its own coefficient determined by the vertical metric. [Exact axial shift elimination](https://github.com/the-omega-institute/trureturing-experiments/tree/75af448cee6c79ef9d7a2a3fb2f865ab0d9db03f/experiments/quantum-geometry/two-clock-wick)

## Vector transport

Use the fixed-volume-clock vector strain \(A=-\operatorname{curl}\operatorname{div}S\) and Kelvin field \(V=-D_0^{-1}\operatorname{curl}\delta\Pi\), with coordinate curl. In the transverse gauge the trace correction in \(S\) has zero curl–divergence on the horizontal modes. Define \(P=-\Delta_\perp\), \({\cal A}=(\bar\gamma^{11})^{-1}A\), and \({\cal V}=PV\). In complex Fourier coordinates the two readings in the odd block are \(ir^3 e\times q\) and \(-ir^3 e\times p/D_0\). Equivalently each normalized real phase has amplitudes of magnitude \(r^3q_s\) and \(r^3p_s/D_0\) with opposite signs in the same output. The curl sends the \(\zeta\) displacement to the \(z\) output, and the \(z\) displacement to the horizontal output along \(-\zeta\). Thus the two outputs have the same mixed commutator \(-ir^6/D_0\) in their real phases. [Fixed-volume-clock vector pair](https://github.com/the-omega-institute/trureturing-experiments/pull/1920)

Let \(E_z,E_\perp\) be the constant orthogonal projections of the vector output onto the \(z\) and the horizontal components. Let \(F_s,G_s\) be primitives of \(S_{0,s},S_{1,s}\) vanishing at the fixed epoch. Define
\[
 B(t)=P{\cal A}(t)+D_0\bigl((F_\zeta P+G_\zeta)E_z
                           +(F_zP+G_z)E_\perp\bigr){\cal V}.
\]
For each real mode this exactly gives \(P{\cal A}\) at the fixed epoch. The transported vector and \({\cal V}\) are constant along material worldlines in the projected theory. Their bracket on the transverse one-particle space has symbol \(-ir^8\Pi_T(k)/D_0\), where \(\Pi_T(k)\) is the projection onto the plane perpendicular to \(k=(k_x,k_y,0)\).

Second order is minimal for a constant-coefficient differential match retaining either polarization. Equality of the bracket with \({\cal V}\) forces the two strain multiplier symbols to coincide on the active transverse space. Denote their common action by \(M(k)\). Clearing \(r^2\) in the remaining identity for either output gives
\(r^2R(k)v(k)=D_0\,\Delta G_s\,M(k)v(k)\) for a polynomial matrix \(R\), with \(\Delta G_s\ne0\) at distinct epochs. For the two channels take \(v(k)=e_z\) and \(v(k)=(-k_y,k_x,0)\), respectively. The identity holds as a polynomial by the root bound in each lattice coordinate. If \(M\) has order at most one, the right side has polynomial degree at most \(1+\deg v\). Each nonzero term on the left has degree at least \(2+\deg v\) because \(v\) is homogeneous. Thus \(M(k)v(k)\) would vanish in that channel. The displayed transport has order two on both.

## The common Fock operator and support

The balanced Gaussian of the transported pairs has covariance \(r^8/(2D_0)\) on each of the two transverse modes. Their normalized Cauchy projections have polynomial bounds. A regular marked Gaussian extends the covariance on the symplectic complement. On the horizontal torus of three-component vector fields use
\[
 T=P\,\operatorname{curl}\operatorname{curl}.
\]
This fourth-order differential operator has symbol \(r^4\Pi_T(k)\), and vanishes on horizontal gradients and constants. Its active restriction is the square root of the bracket symbol with the constant \(D_0^{-1/2}\) removed. The equal-weight mixed vector density cancels its pair terms at each cutoff. For a smooth cylindrical spacetime test \(h\), write \(f_h(x,y)=\int h(t,x,y)\,dt\), and sum the two centered squared norms of \(B,{\cal V}\). The finite operator on the chosen Fock factor is
\[
 \frac{2}{D_0}d\Gamma(P_N T M_{f_h} T P_N).
\]
For a nonnegative test the weighted derivative \(\sqrt{f_h}\,T\) is closable on smooth ambient vector fields. Its adjoint is defined on compact smooth fields in \(f_h>0\) and arbitrary \(L^2\) fields in \(f_h=0\). The common longitudinal and constant kernel belongs to the closed kernel by Fourier truncation. Restrict the Friedrichs form operator to its common transverse orthocomplement. The weak closure of the weighted graph and smooth \(H^4\) recovery prove Mosco convergence of the cutoff forms, hence strong resolvent convergence there and after second quantization.

The ambient forms split into support blocks by smooth cutoffs and mollification away from the supports. If the supports are disjoint, they give commuting spectral resolutions on the full vector space before restricting to the common transverse orthocomplement. Metric-spacelike cylindrical supports have disjoint horizontal projections, since any shared horizontal position allows two events at the same complete material position on a timelike material line. Thus nonnegative tests with such spacetime supports have commuting spectral projections. For signed tests the central differential factor \(T^2\) also gives a zero commutator on the smooth finite-particle domain. The fields still use averaging along \(z\). Transport of modes with nonzero \(k_z\) and the nonlinear spacetime algebra remain open.

## Replay

The standard-library replay checks exact transport in both channels, the transverse fourth-order factor, and a local support product.

~~~sh
python3 -B ch39-two-polarization-horizontal-transport.py
~~~
