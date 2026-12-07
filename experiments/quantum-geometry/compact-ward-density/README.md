# Compact conserved completion of a calibrated signed density

A local polarization flip in the [single-copy calibration](../world-operator-curvature-ensemble/README.md#best-single-copy-calibration-on-a-rank-two-support) changes the dimensionless source reading by \(36/169\) at half pinching. A proposed coupling can use this contrast as a coefficient of a signed density perturbation. Its spatial profile must allow a conserved stress completion before it can serve as a source for linearized gravity.

## Exact criterion for ordinary commuting shifts

Represent a finitely supported source by a polynomial with time shift \(z_0\) and spatial shifts \(z_i\), with lattice origins translated if necessary. Write \(D_\mu=z_\mu-1\). A prescribed density \(\rho\) admits finitely supported current \(J_i\) and symmetric stress \(S_{ij}\) satisfying
\[
D_0\rho+\sum_i D_iJ_i=0,\qquad
D_0J_j+\sum_iD_iS_{ij}=0
\]
if and only if its total spatial mass and every dipole component vanish at every time. All coefficients here are rational.

For necessity, eliminate the currents to get \(D_0^2\rho=\sum_{i,j}D_iD_jS_{ij}\). Setting all spatial \(z_i=1\), or taking one spatial derivative first, kills the right side. The resulting polynomial in \(z_0\) vanishes after multiplication by \((z_0-1)^2\). Cancellation gives both moment conditions at each time. For sufficiency, expand \(\rho(z_0,1+y_1,\ldots,1+y_d)\) in the shifted spatial variables. Its constant term is the mass and its linear coefficients are the dipoles. Each remaining monomial has two spatial factors. Assign each monomial to one such pair and then average the coefficient array with its transpose. Substituting \(y_i=D_i\) yields \(\rho=\sum_{ij}D_iD_j Q_{ij}\) with symmetric \(Q\). Choose \(J_j=-D_0\sum_iD_iQ_{ij}\) and \(S_{ij}=D_0^2Q_{ij}\). Direct substitution gives both identities. This handles arbitrary time dependence of the density inside a finite box. The replay first translates the componentwise spatial minima to zero, then translates the completed arrays back. In these coordinates the construction stays in the same spatial bounding box and extends temporal support by at most two forward steps.

The continuum signed-source analogue uses compact double-divergence potentials and vanishing affine moments. A localized divergence inverse can be applied twice, followed by symmetrization. Its standard support-preserving forms give the corresponding continuum construction. A nonnegative compact density with zero total mass vanishes, so the calibration example concerns a contrast relative to an apparatus background. [Mao, Oh and Tao, §§2.4 and 3.3.1](https://doi.org/10.5802/slsedp.191)

## What the density determines

The replay scales a three-slot quadrupolar density by the calibrated \(36/169\) contrast. It also checks a nonseparable time-dependent example and rejects monopole and uncompensated dipole perturbations. At the same density and current, one can shift the spatial stress by
\[
\delta S_{11}=D_2^2W,\quad
\delta S_{22}=D_1^2W,\quad
\delta S_{12}=\delta S_{21}=-D_1D_2W.
\]
The spatial divergence vanishes by commutation. For a symbol varying along the first axis, \(D_2=D_3=0\), this changes the plus projection \((S_{22}-S_{33})/2\). The replay evaluates the polynomial symbol at \((z_0,z_1,z_2,z_3)=(-1,-1,1,1)\), yielding \(0\) and \(144/169\) with the same density and current. The evaluation is a check of source polarization freedom. A wave prediction requires a matched propagation law and a stress calibration, with the polarization evaluated on that law's characteristic frequencies. Centered or staggered stencils have different symbols and their compatibility conditions require separate analysis.

Run **`python3 ch39-compact-ward-density.py`** from this directory to check the two Ward identities coefficient by coefficient on the finite support.
