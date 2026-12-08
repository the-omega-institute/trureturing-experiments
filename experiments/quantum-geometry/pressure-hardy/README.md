# The marked radiation density at the half-line Hardy threshold

The positive marked density of the classical material spatial gauge has a quantum domain test even for an exact homogeneous sector. With direct Schrödinger ordering on the scale half-line, a fixed anisotropy momentum admits a nonnegative density radicand precisely below or at a Hardy threshold. A symmetric ordering in the logarithmic scale gives a different threshold. [Research issue #2008](https://github.com/the-omega-institute/trureturing-experiments/issues/2008) · [The classical marked density](https://github.com/the-omega-institute/trureturing-experiments/pull/2007)

## The homogeneous radiation constraint

On a flat three-torus of coordinate volume \(V\) take zero shift, lapse \(N(t)>0\), and spatial metric \(\gamma=\ell^2\exp(2\beta T)\) with \(\ell>0\). The fixed matrix \(T\) is real, diagonal, trace-free and has \(\operatorname{tr}(T^2)=1\). Use the Einstein–æther branch with \(c_{13}=0\) and aligned unit æther, and set the acceleration-coupled mediator fields to zero. The normal acceleration vanishes by homogeneity, so it does not source those mediators. This sector uses the theory without a cosmological constant or an additional potential. In diagonal homogeneous data the odd spatial components vanish by reflection symmetry, and the unused trace-free diagonal momentum can remain zero because the homogeneous kinetic term is independent of the shape coordinates.

The extrinsic-curvature terms reduce exactly to \(K_{ij}K^{ij}-(1+c_2)K^2\). In fact \(K^i{}_j=N^{-1}(\dot\ell/\ell\,\delta^i{}_j+\dot\beta\,T^i{}_j)\), the spatial curvature is zero, and the metric volume is \(V\ell^3\). Therefore with \(A=2/3+c_2>0\) the kinetic Lagrangian is
\[
L_{\rm kin}=\frac{M_P^2 V\ell^3}{2N}
      \left[\dot\beta^2-9A(\dot\ell/\ell)^2\right].
\]
These scale and shape normalizations also appear in the flat-background quadratic volume-clock model. [Quadratic volume and shape normalization](https://github.com/the-omega-institute/trureturing-experiments/tree/5b79883f158d08183802ade677acb849f69d324e/experiments/quantum-geometry/taub-volume-quantization)

All spatial momentum densities vanish in this homogeneous comoving sector with \(Z=x\). The integrated scalar row divided by its lapse is
\[
-\frac{p_\ell^2}{18A M_P^2 V\ell}
  +\frac{p_\beta^2}{2M_P^2 V\ell^3}+\frac{VC D^{4/3}}{\ell}.
\]
The last term follows from \(n=D/\ell^3\) and \(\rho(n)=C n^{4/3}\) with \(C>0\). The positive root of this row agrees with the density obtained by the spatial reduction at momentum norm zero. On the open positive branch it is
\[
D_*=\left[\frac{p_\ell^2-9A p_\beta^2/\ell^2}{18A M_P^2 C V^2}\right]^{3/4}.
\]
Here the quantum test concerns the operator for this density before imposing its fixed value \(D_0\).

## Direct Schrödinger ordering

Use \(L^2(\mathbb R_+,d\ell)\otimes L^2(\mathbb R,d\beta)\). At Fourier momentum \(p_\beta=\sigma\), order the radicand as
\[
B_\sigma=-\hbar^2\partial_\ell^2-\frac{9A\sigma^2}{\ell^2}
\]
on \(C_c^\infty(0,\infty)\). Its positive multiplicative factor \(1/(18A M_P^2 C V^2)\) can be restored after taking the operator power. Integration by parts gives the exact Hardy identity
\[
\int_0^\infty |f'|^2\,d\ell-\frac14\int_0^\infty\frac{|f|^2}{\ell^2}\,d\ell
=\int_0^\infty\left|f'-\frac{f}{2\ell}\right|^2\,d\ell .
\]
For sharpness write \(f(\ell)=\sqrt{\ell}\,g(\log\ell)\) with \(g\) of compact support. The Hardy ratio \(\int |f'|^2/\int |f|^2\ell^{-2}\) is \(1/4+\int|g'|^2/\int|g|^2\). Dilating any nonzero compactly supported smooth \(g\) makes the second term arbitrarily small. If \(9A\sigma^2\le\hbar^2/4\), the form is nonnegative and the Friedrichs extension defines a self-adjoint density by the positive \(3/4\) spectral power. Thus the exact permitted interval for a nonnegative extension of this ordered operator is
\[
|\sigma|\le\frac{\hbar}{6\sqrt A}.
\]

For larger \(|\sigma|\), choose a compactly supported smooth function with Hardy ratio strictly below \(9A\sigma^2/\hbar^2\). Its quadratic expectation is negative. The normalized spatial dilation \(f_s(\ell)=s^{1/2}f(s\ell)\) multiplies the expectation by \(s^2\). Thus every self-adjoint extension containing the core is unbounded below on a supercritical fiber. A prescription using only the positive spectrum of an extension would require specifying the extension and its spectral projection. The divergence uses the full half-line down to zero scale. The inverse-square behavior is established in anisotropic quantum cosmology. Here the coefficient and the \(3/4\) power come from the marked radiation density. [Pal and Banerjee, anisotropic Bianchi I, section 3](https://arxiv.org/abs/1410.2718)

## Symmetric ordering in the logarithmic scale

For \(x=\log\ell\) one has \(p_x=\ell p_\ell\). The unitary map to \(L^2(\mathbb R,dx)\) is \(f\mapsto e^{x/2}f(e^x)\), so \(p_x\) in the \(\ell\) representation is \(-i\hbar(\ell\partial_\ell+1/2)\). Another symmetric ordering on the same smooth core is \(\ell^{-1}(p_x^2-9A\sigma^2)\ell^{-1}\). Expanding its differential expression gives
\[
-\hbar^2\partial_\ell^2-\frac{\hbar^2/4+9A\sigma^2}{\ell^2}.
\]
This ordering has a nonnegative extension only at \(\sigma=0\), which is a statement about the zero-momentum fiber. That singleton has spectral measure zero in the kinematic space of the noncompact shape coordinate. More generally a momentum-independent correction \(\hbar^2 c/\ell^2\) to the direct ordering changes the form criterion to \(9A\sigma^2\le\hbar^2(c+1/4)\). No finite \(c\) makes this radicand nonnegative for the entire real shape-momentum spectrum. A preferred ordering, the physical Hilbert space of the fixed-density constraint, and the inhomogeneous quantum constraint remain open.

## Exact replay

    python3 -B ch39-pressure-hardy.py

The replay verifies the classical Legendre identity under exact rational substitution, checks both form thresholds, and builds a rational negative-form witness using the piecewise linear function \(g(t)=(1-|t|/L)_+\). Its Hardy ratio is \(1/4+3/L^2\). Smoothing the corners preserves any strict inequality used in the witness. The replay checks the dilation factor and the \(\hbar^2/4\) ordering shift on monomials. The operator conclusions use the continuum form argument.
