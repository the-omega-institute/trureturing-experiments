# Equal-speed æther–mediator coupling in the marked vacuum column

Retain both transverse vectors and match the homogeneous Gaussian covariance of their coupled Hamiltonian. The acceleration coupling gives an additional positive contribution to the squared two-particle column of a nonconstant marked density. At equal principal speeds it adds a term proportional to the spatial gradient norm of the test, alongside the term from its Laplacian. [Research issue #2074](https://github.com/the-omega-institute/trureturing-experiments/issues/2074) · [Regular Legendre chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2027) · [Single-mediator pair calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/2042)

## The two-vector block on the marked slice

Use the aligned comoving expanding radiation slice on the coordinate \(2\pi\)-torus, with spatial metric \(\ell^2 I\), expansion \(K_{ij}=h\gamma_{ij}\), \(h>0\), and \(c_{13}=0\). Retain one polar mediator and the æther, with both perturbation covectors spatially transverse. Fix other canonical variables at the reference slice. Write \(\alpha=c_{14}>0\), and take \(c_1/\alpha=c_X^2\), so their common coordinate speed is \(c=c_X/\ell\). The acceleration coupling has coefficient \(+\beta M_P\sqrt{\alpha}\,X^\mu u^\nu\nabla_\nu u_\mu\). [Acceleration-coupled vector Hamiltonian](https://github.com/the-omega-institute/trureturing-experiments/pull/1677) · [Curved axial version](https://github.com/the-omega-institute/trureturing-experiments/pull/1782)

At fixed spatial metric the first transverse æther acceleration is its covector time derivative, since \(u^\nu(du)_{\nu i}\) has that linearization. The æther exterior square and acceleration square give the kinetic coefficient \(M_P^2\alpha\) and spatial curl coefficient \(M_P^2c_1\). The projected mediator has the kinetic and curl squares with coefficients one and \(c_X^2\). Both spatial divergences vanish to first order on transverse data. The æther expansion on the fixed metric contains the quadratic contribution from \(\ell^{-3}\partial_t(\ell^3\Gamma)\), where \(\Gamma=(1+\ell^{-2}|a|^2)^{1/2}\) for spatial æther covector \(a\). Its \(c_2\) term therefore shifts the æther momentum by a constant scalar multiple of \(a\) and adds an undifferentiated quadratic potential on this slice. A symmetric canonical shift removes that diagonal affine term. The lapse divergence in the Legendre chart has the linear term \(\partial_i p_a^i\) and its corrections start at cubic degree, since \(\Gamma-1\) and the reconstructed normal mediator component start at quadratic degree. The linear spatial momentum density vanishes on the pure vector field data, since the spatial covectors and their momenta vanish at the reference point and the metric canonical variables are held fixed. Thus the momentum norm in the pressure equation has no quadratic contribution on these data. The linear normalized marked density has zero derivative on the transverse pairs. [Lapse divergence and shifted momenta](https://github.com/the-omega-institute/trureturing-experiments/pull/2027) · [Marked density normalization](https://github.com/the-omega-institute/trureturing-experiments/pull/2036)

At this fixed slice rescale the two covectors by \(\sqrt\ell M_P\sqrt\alpha\) and \(\sqrt\ell\), with inverse scaling for their canonical momenta. The acceleration term gives the kinetic squares \((P_A-\beta Y)^2+P_Y^2\) in the rescaled covectors \(A,Y\). Apply the canonical translation of the two momenta by the gradient of \(\beta A\cdot Y/2\). With \(q=(A,Y)^{\mathsf T}\) and \(p\) the translated momenta, the transverse block of the quadratic marked row becomes
\[
 F_f=\frac1{4h}\int f\left[
 |p|^2+c^2\bigl(|\operatorname{curl} A|^2+|\operatorname{curl}Y|^2\bigr)
 +q^{\mathsf T}M_0q+\beta p^{\mathsf T}Jq\right]dx,
 \qquad J=\begin{pmatrix}0&-1\\1&0\end{pmatrix}.
\]
The dot products over spatial components are implicit. The matrix \(M_0\) is a constant real symmetric potential on the slice and includes \(\beta^2 I/4\) from the translation. Its exact entries do not enter the limit. Only sufficiently large momenta are needed for the result. The homogeneous quadratic form is positive there by the common gradient square and the bounded lower-order couplings. Use the homogeneous coupled ground match on these modes and, if needed, exclude a fixed finite set of low modes from the selected sector.

## Homogeneous matching and the spatial pair kernel

Use a reference oscillator frequency \(w_k=(c^2|k|^2+\mu_0^2)^{1/2}\) with fixed \(\mu_0>0\), identical for both species. Put \(C=M_0-\mu_0^2 I\). Write the normally ordered pair matrix \(B_f\) with coefficient \(B_f/2\) in the ordered creation sum, first in units \(\hbar=1\). Let \(k,j\) be the number-operator momentum labels, so the physical created momenta are \(k,-j\), with total \(t=k-j\). Use the Fourier series coefficients \(\widehat f(t)=V^{-1}\int f(x)e^{-it\cdot x}dx\). For two transverse polarization vectors \(e\in k^\perp\), \(e'\in j^\perp\), the mass difference contributes
\(\widehat f(t)(e\cdot e')C/(4h\sqrt{w_kw_j})\).
The gyroscopic term is skew in species. Its two ordered placements of momentum give
\[
 \widehat f(t)\frac{i\beta(w_k-w_j)}{8h\sqrt{w_kw_j}}(e\cdot e')J .
\]
This follows by multiplying the creation coefficients \(i\sqrt{w_k/2}\) and \(1/\sqrt{2w_j}\), and symmetrizing in the two momenta with the sign from \(J^{\mathsf T}=-J\). The equal-species kinetic, curl and reference mass terms give exactly the one-species screened numerator for each species.

At the homogeneous profile the gyroscopic pair term vanishes. The reference number block at each momentum is \(w_k I/(2h)+O(1)\), and the homogeneous pair block is \(C/(4h w_k)\) in each polarization. The homogeneous relative pairing norm is \(O(w_k^{-2})\). The positive finite-dimensional diagonalization thus yields a symmetric squeeze parameter \(Z(k)=O(w_k^{-2})\) and a linear normalization \(p(k)=I+O(w_k^{-4})\). More explicitly the finite negative-frequency graph is invariant. Its Riccati equation has leading term \((w_k/h)Z(k)+C/(4h w_k)\), with the terms from the bounded number correction of order \(w_k^{-2}\) and the quadratic Riccati term of lower order. Therefore
\[
 Z(k)=-C/(4w_k^2)+O(w_k^{-3}).
\]
Use the corresponding translation-invariant canonical substitution from the homogeneous matched oscillators to the reference ones. In it the reference annihilator column has leading expression \(a=b+Z b^\dagger\). To order \(|k|^{-1}\), the pair block of \(F_f\) then gains \(A_f Z+Z\overline A_f\) from the reference number block. Its leading part at fixed \(t\) cancels the term proportional to \(C\), since the reference number block has leading coefficient \(\widehat f(t)w_k/(2h)\) times the identity between the asymptotic screens.

Let \(r=|k|\), \(u=k/r\), and \(t_\perp=\Pi_u t\). After the homogeneous match, the order-\(r^{-1}\) coefficient is
\[
 B_f^{\rm match}(k,j)
 =\frac{\widehat f(t)}{4hr}
      \left[c\left(t_\perp\otimes t_\perp-\tfrac12|t_\perp|^2I_\perp\right)\otimes I_2
        +\frac{i\beta}{2}(u\cdot t)\,I_\perp\otimes J\right]
      +O_{f,t}(r^{-2}).
\]
Here \(I_\perp\) is the identity on the transverse screen. We used \(w_k-w_j=c\,u\cdot t+O_t(r^{-1})\). The trace-free screen factor and the skew species factor are orthogonal in the Hilbert–Schmidt norm.

## The cutoff vacuum coefficient

The squared norm of the sum of the two principal numerator tensors is \(c^2|t_\perp|^4+\beta^2(u\cdot t)^2\). Their spherical integrals are \(32\pi c^2|t|^4/15\) and \(4\pi\beta^2|t|^2/3\). The radial three-dimensional lattice limit therefore gives
\[
 \lim_{R\to\infty}\frac{\|E_{2,\mathrm{vec}}\widehat F_{f,R}\Omega_{\rm match}\|^2}{R}
 =\frac{\pi\hbar^2}{h^2}
       \sum_{t\in\mathbb Z^3}|\widehat f(t)|^2
       \left(\frac{c^2}{15}|t|^4+\frac{\beta^2}{24}|t|^2\right).
\]
Here \(E_{2,\mathrm{vec}}\) projects onto the two-particle space of the coupled transverse block and vacua of the other fields in the product extension. The boson factor for the squared vacuum column is \(\|B\|_{\rm HS}^2/2\) in the present convention. Scalar subtractions do not affect this projection.

For fixed \(t\), the two radial cutoffs differ from a single ball by a shell of bounded thickness, and the large-relative-momentum summand is \(r^{-2}\) times the indicated smooth angular function. The Riemann sum argument is the same as for the one-species pair. For domination over harmonics, the unmatched pair matrix is bounded by
\(C|\widehat f(t)|(1+|t|^2)/\sqrt{w_kw_j}\) from the Lipschitz dispersion and the exact transverse projection. The matching correction has the same type of bound with possibly another fixed polynomial in \(|t|\), since its linear factors are bounded, its off-diagonal factors are \(O(w_k^{-2})\), and number entries are bounded by \(C|\widehat f(t)|\sqrt{w_kw_j}\). Frequency ratios are bounded by a polynomial in \(|t|\) due to the positive gap. The sum of \(1/(w_kw_j)\) over the intersecting balls is \(O(1+R)\) by Cauchy–Schwarz, uniformly in \(t\). A smooth test thus permits dominated convergence. Omitting any fixed finite set of modes only changes the finite lower part of the same calculation. The result is a vacuum-domain obstruction for the coupled transverse block at equal principal speeds. The full constraint representation with the other canonical pairs remains open.

## Replay

The NumPy replay computes the actual negative-frequency graphs at each tested momentum and applies the homogeneous matching matrices to the original two-species block. It separately tests a frequency parallel to the test harmonic, a perpendicular one and a mixed direction. These give the gyroscopic term, the screen term and both terms respectively.

    python3 -B ch39-coupled-transverse-vacuum.py
