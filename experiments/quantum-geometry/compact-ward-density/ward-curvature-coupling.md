# A Weyl interaction for the paired Ward stress

Use the same flat apparatus frame and compact profile \(W\) as in the [paired tidal experiment](paired-tidal-polarizations.md). In units with light speed one, let \(n=e_3\), \(A=\nabla W\times n\), and \(Q=n\otimes A+A\otimes n\). All orientations rotate both the profile and the material axes.

## Metric variation

Define the spatial double dual \(K_{ij}=\epsilon_{iab}\epsilon_{jcd}R_{abcd}/4\). Consider the local interaction \(-\int\sqrt{-g}\,Q^{ij}K_{ij}\,d^4x\). The spatial tensors can be defined in a material frame orthogonal to the apparatus four-velocity. At flat background, variations of the volume, the frame and the coefficient multiply zero background curvature. Only the linearized Riemann tensor contributes to the first metric variation.

In the [repository curvature convention](README.md#signed-comparison-across-preparations-and-orientations), \(K^{(1)}_{ij}=-\epsilon_{iab}\epsilon_{jcd}\partial_a\partial_c h_{bd}/2\). Move the derivatives from \(h\) to \(Q\). The coefficient of \(h_{bd}/2\) is the double curl of \(Q\). For the term \(n\otimes A\), the first curl applies \(D\times n\) to the profile and the second applies \(D\times\) to \(A\). In operator notation, with \(D=\nabla\), \(a=D\times n\) and \(b=D\times a\), the result is
\[
\delta T^{ij}=(a_i b_j+b_i a_j)W,\qquad \delta T^{0\mu}=0 .
\]
The trace and divergence are zero from \(a\cdot b=D\cdot a=D\cdot b=0\). This reproduces the two calibrated branches at first order. [Conserved Ward source](README.md#retarded-wave-at-fixed-density-current-and-trace) · [Stress potentials](https://doi.org/10.1007/s10714-018-2355-7)

## Equivalent electric and magnetic terms

Let \(E_{ij}=C^{(1)}_{0i0j}\) and \(H_{ij}=\epsilon_{iab}C^{(1)}_{ab0j}/2\), where \(C^{(1)}\) is the linearized Weyl tensor. The spatial double dual of \(C^{(1)}\) is \(-E\). The Ricci decomposition and \(\operatorname{tr}Q=0\) then give \(-Q:K^{(1)}=2Q:E-Q:R^{(1)}_{0i0j}\). For \(n=e_3\) the linearized Bianchi identity gives
\[
2(\partial_2R^{(1)}_{0301}-\partial_1R^{(1)}_{0302})
=-2\partial_0R^{(1)}_{1203},\qquad R^{(1)}_{1203}=H_{33}.
\]
Integrating the spatial and temporal derivatives by parts gives the equivalent linearized action
\[
I^{(1)}=2\int\big[Q:E+(\partial_0W)H_{33}\big]d^4x.
\]
The magnetic term is needed for equality with the full local Ward stress. The identity holds for arbitrary metric perturbations before solving the field equation.

## Compact Ricci control and a matter constraint

For any symmetric compact coefficient \(F^{\mu\nu}\), the interaction \(\int F^{\mu\nu}R^{(1)}_{\mu\nu}[h]d^4x\) equals \(\int \bar F^{\mu\nu}G^{(1)}_{\mu\nu}[h]d^4x\), where \(\bar F=F-\eta\operatorname{tr}_{\eta}F/2\). Formal self-adjointness of \(G^{(1)}\) gives the source \(2G^{(1)}[\bar F]\). The linear Einstein equation therefore has the compact metric representative \(h=16\pi G\bar F\). With zero past data the retarded metric is gauge equivalent to this representative, so the exterior linearized curvature vanishes at every radius. Any scalar curvature coupling is included by taking \(F\) proportional to the metric. This comparison keeps the coefficients fixed. A field redefinition in a coupled matter action also induces contact terms. [Extended-object effective action](https://arxiv.org/abs/hep-th/0409156)

The [paired experiment](paired-tidal-polarizations.md#exact-finite-distance-transfer-and-causal-launch) already certifies a nonzero normalized exterior response, \(97.932333828348<J<97.932333828350\) at \(R=40\). The action equivalence retains this response with the same \(W\) and material frame. As an independent null-symbol control, take \(D=(3,-3,0,0)\) in spacetime components and a cross transverse traceless metric polarization. Its linear Ricci tensor vanishes and the Ward cross symbol is \(-27\) at that source symbol.

The profile \(W=\phi(t-4-x_1)\prod_i\phi(x_i)\), \(\phi(s)=(1-s^2)_+^8\), cannot itself be an autonomous canonical scalar with equation \(\Box W=V'(W)\). At \((9/2,0,0,0)\) and \((9/2,1/2,0,0)\), \(W=6561/65536\) at both events and the wave operator differs by \(38637/4096\). The model still calls for dynamics of the material frame, record and source coefficient, together with their gravitational backreaction.

Run `python3 ch39-ward-curvature-coupling.py` from this directory. The replay uses the existing Ward stress stencil and the full four-dimensional linearized Riemann tensor to check the variations, the compact Ricci identity and the scalar counterexample with exact rational arithmetic.
