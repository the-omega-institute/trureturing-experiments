# The weak-coupling spin-one resonance from Gaussian matter

At total spatial momentum \(K=20\), the free transverse æther wave has frequency \(\omega_0=10\sqrt 2\). The renormalized Gaussian matter response produces a simple pole per transverse polarization on the local continuation of the retarded propagator through the physical cut. Its leading imaginary shift is strictly negative. This result uses the matter Hessian in the otherwise free metric and vector equations. [Causal Ward completion](https://github.com/the-omega-institute/trureturing-experiments/pull/1636) · [Research issue #1640](https://github.com/the-omega-institute/trureturing-experiments/issues/1640)

## Free constrained mode and its two matter sources

Use the original flat model with \(c_1=c_2=c_4=1/4,\ c_3=-1/4\), \(c_{13}=0\) and \(c_{14}=1/2\). Fix the transverse spatial metric gauge at \(K>0\), let \(B_i=h_{0i}\), and set \(a_i=v_i+B_i\) for the transverse covector perturbation. In this gauge
\[
 \nabla_0 u_i=\dot a_i,\qquad
 \nabla_i u_j=\partial_i a_j-\tfrac12(\partial_i B_j+\partial_j B_i).
\]
The æther spatial action depends only on the curl of \(a\) because \(c_3=-c_1\) and the divergence vanishes. The Einstein term contains the squared extrinsic curvature of the shift, giving \(M_P^2K^2|B|^2/4\). The free transverse wave term is \(M_P^2(c_{14}|\dot a|^2-c_1K^2|a|^2)/2\). The wave and shift are therefore separate at this order. [Transverse polarization and propagation, Eqs. 39 and 44](https://arxiv.org/pdf/gr-qc/0402005)

The linear source is \(a_iJ_i+B_i(T^{0i}-J_i)\). For a unit transverse polarization \(e\) define canonical variables \(A=M_P\sqrt{c_{14}}\,e\cdot a\), \(b=M_P\,e\cdot B\) and their matter source operators \(O_A=e\cdot J/\sqrt{c_{14}}\), \(O_b=e_i(T^{0i}-J_i)\). Their common coupling is \(1/M_P\). Rotations about the momentum axis and spatial reflection give identical diagonal propagation in the two polarizations. Set \(g=M_P^{-2}\), or use it as a real parameter multiplying the Gaussian matter kernel. With response convention \(R_{ab}=i\theta(t)\langle[O_a(t,\mathbf x),O_b(0)]\rangle\) and Fourier phase \(e^{izt-i\mathbf K\cdot\mathbf x}\), the inverse linear response per polarization is
\[
 D(z,g)=
 \begin{pmatrix}\omega_0^2-z^2&0\\0&-K^2/2\end{pmatrix}
 -g\,\Pi(z).
\]
The minus sign of the shift row follows from moving both induced source responses to the left of the equations. \(\Pi\) includes the local second source variation and the real reciprocal contact normalization of the matter Hessian. Eliminating the shift where its stiffness is nonzero gives the scalar inverse
\[
 D_A=\omega_0^2-z^2-g\Pi_{AA}
  -g^2\Pi_{Ab}\big(-K^2/2-g\Pi_{bb}\big)^{-1}\Pi_{bA}.
\]
Thus the auxiliary source first changes the pole at order \(g^2\) in this model.

## Regular spectral levels near the free frequency

Let \(G_{ab}(\mathbf p)=E_a(|\mathbf p|)+E_b(|K\hat z-\mathbf p|)\) with \(a,b=H,L\) from the original noncommuting matter doublet. The following bounds hold in the whole interval \(113/8<\Omega<15\), which contains \(\omega_0\).

- Since \(E_H(r)\ge\sqrt3\,r/2\), the heavy–heavy continuum lies above \(10\sqrt3>15\).
- A light–light stationary split must be collinear and forward, because the radial slopes are positive. The bound \(E_L(r)\le\sqrt{147/64+r^2/4}\le r/2+\sqrt{147/64}\) bounds every light–light critical energy by \(10+2\sqrt{147/64}<113/8\).
- The heavy–light split has a unique stationary minimum by the positive combined curvature at every stationary point. The trial at zero heavy momentum gives \(G_{HL}(0)\le2+\sqrt{147/64+100}<113/8\). There are no critical energies in the interval. [Frozen curvature certificate](https://github.com/the-omega-institute/trureturing/pull/41164) · [Unique split proof](https://github.com/the-omega-institute/trureturing-experiments/pull/1599)

The occupied level sets are compact and regular. Simple eigenprojectors of the radial pencil are real analytic in momentum, including at zero radius. Products of the two source amplitudes can be formed using these projectors, with no eigenvector sign choices. Flow by \(\nabla G_{ab}/|\nabla G_{ab}|^2\) transports a fixed compact regular fiber to nearby energies. The flow, coarea form and amplitude products are analytic with a uniform local complex neighborhood by compactness of the fiber. Integration over that fixed fiber therefore gives real-analytic matrix spectral densities near \(\omega_0\).

The \(AA\) density is strictly positive there at \(\omega_0\). In the mixed channel put \(p_z=q_z=10\) and choose opposite transverse momenta. At common radius \(r=10\), \(E_H+E_L<10\sqrt2\), as shown by the exact squared margin \(812585/1024\) with positive unsquared side. At increasing common radius the energy sum rises to infinity. It reaches the shell at \(r>10\), where the transverse momentum, energy gap and off-diagonal gradient entry are all nonzero. The amplitude is nonzero on an open patch of that regular shell.

## Continue through the matter cut

Write \(\rho_{AB}(\Omega,K)\) for the positive-frequency Wightman matrix in the source convention above. The absorptive part of the diagonal retarded response is \(\operatorname{Im}\Pi_{AA}(\Omega+i0,K)=\rho_{AA}(\Omega,K)/2\). For fixed \(K\) the matrix density grows at most as \(\Omega^4\) for large \(\Omega\). In the radial integration the large-radius energy derivative is bounded below uniformly in angle, the two amplitudes are \(O(r^2)\) each, and phase space contributes a factor \(r^2/(E_a E_b)=O(1)\). In this transverse sector the source amplitudes are real in the matter basis and have the same spatial parity. Thus one can integrate the even response kernel against \(\rho(s,K)\,ds/(2\pi)\), using \(1/(s-z)+1/(s+z)\) and subtract through order four in \(z\). The result converges in the ultraviolet and the local contact terms contribute polynomials. The finite subtraction constants can be fixed in the real Ward-compatible response. 

Across a small real interval around \(\omega_0\), the upper and lower first-sheet values of this subtracted Cauchy kernel differ by \(i\rho\), from the pole in \(1/(s-z)\). The real-analytic density extends holomorphically on a local complex disk, so the upper retarded value continues on the lower half of that disk as the lower first-sheet value plus \(i\rho(z,K)\). This is the local second sheet in the pole calculation. At \(g=0\) the shift denominator is nonzero, and \(\partial_z D_A(\omega_0,0)=-2\omega_0\ne0\). The analytic implicit-function theorem gives one simple pole near \(\omega_0\) per polarization for small \(g>0\), with
\[
 z_*(g)=\omega_0-\frac{g\,\Pi_{AA}(\omega_0+i0,K)}{2\omega_0}+O(g^2),
 \qquad
 -2\,\operatorname{Im}z_*(g)=\frac{g\,\rho_{AA}(\omega_0,K)}{2\omega_0}+O(g^2)>0.
\]
The real reciprocal local contact terms may shift the real part at order \(g\). They leave the displayed leading damping coefficient unchanged. This derivation treats the isolated pole of the Gaussian matter resummation at fixed \(K\). The full interacting pole, additional dynamical loops and a time-domain estimate on the pole relative to the continuum remain open. [Analytic pole continuation in a discrete mode coupled to a continuum](https://doi.org/10.1103/PhysRevC.86.024602)

The replay verifies the exact kinematic margins and approximates \(\rho_{AA}\) by a one-dimensional quadrature. The angular average of \((e\cdot\mathbf p)^2\) gives \(\pi p_\perp^2\). The radial delta derivative cancels the \(p_\perp\) in the cylindrical measure. The contributions are about \(0.283793\) from the mixed channel and \(93.905348\) from the light–light channel, with a probability-width coefficient about \(3.330089\) in the displayed units. A separate finite-band logarithmic response verifies the sheet and Schur signs numerically without modelling the real part of the physical kernel.

~~~sh
python3 ch39-aether-spin-one-resonance.py
~~~
