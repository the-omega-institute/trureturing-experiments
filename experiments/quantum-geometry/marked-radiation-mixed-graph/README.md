# The tensor-to-sound graph of smooth marked radiation transfer

A nonzero compact smooth time window gives the first-order tensor-to-two-sound transfer a squared one-particle column of order \(|k|^9\) in the marked ADM radiation model. The limit is uniform in the direction of \(k\) and in unit transverse-tracefree polarizations. The closed domain of this incoming-tensor column is the \(9/2\) power domain of the free tensor energy. [Research issue #2204](https://github.com/the-omega-institute/trureturing-experiments/issues/2204) · [Mixed cubic coefficients](https://github.com/the-omega-institute/trureturing-experiments/pull/2205)

## The integrated shell coefficient

Use the expanding flat marked radiation model with fixed material density, homogeneous log-volume clock, and fixed linear scalar and tensor coordinates on the logarithmic metric shape chart. Write \(t=\eta-\eta_{\rm B}>0\), \(a=a_{\rm rad}t\), \(H=1/t\), \(c=1/\sqrt3\), and \(L=(3Mca_{\rm rad})^{-1}\), with \(M=M_P\). Let \(f\) be real, smooth, and compactly supported at positive times. The argument uses the first coupling derivative in the interaction picture for the cubic with one tensor slot and two scalar slots.

For a tensor \(k\) and scalar daughters \(p,q=k-p\), put \(K=|k|\), \(P=|p|\), \(Q=|q|\), \(s=c(P+Q)-K\). Let \(E\) be a real unit Frobenius tensor polarization, with \(Ek=0\) and \(\operatorname{tr}E=0\), and write \(F=p^TEp=q^TEq\). In the full labeled Hamiltonian coefficient per coordinate volume with unit canonical tensor and unit rescaled scalar amplitudes, the degree-six term is exactly \((Ma/(12H^2))F KPQ\,s\). The degree-five term on the shell \(s=0\) is \(i Ma F KPQ/(4H)\).

For bounded \(s\), all three magnitudes are comparable to \(K\) for sufficiently large \(K\). To compare the degree-five term with its on-shell expression, hold the angular parameters of the ellipsoid fixed and change \(s\) to zero. The rescaled vectors change by \(O(|s|/K)\). The homogeneous coefficient is smooth in the rescaled inputs on this compact region, so the difference is \(O(K^4|s|)\) in the unnormalized cubic. The same argument holds for its time derivatives on a compact interval. The normalized distinct-pair coefficient of the tensor creator and both scalar annihilators thus is
\[
 A_{k;p,q}(t)=C_* F\sqrt{KPQ}\left(\frac{s t^3}{3}+i t^2\right)+O(K^{5/2}),
 \qquad C_*=\frac{M a_{\rm rad}L^2}{8c\sqrt{2{\cal V}}},
 \quad {\cal V}=(2\pi)^3 ,
\]
uniformly for bounded \(s\) and unit \(E\). The coefficient already contains both daughter orders.

Use the Fourier convention \(\widehat g(s)=\int g(t)e^{ist}dt\). The distinct-pair first-order amplitude is \(m=-i\int f(t)e^{ist}\overline A_{k;p,q}(t)dt\). Integrating the detuning term by parts cancels the \(t^2 f\) term with three of the derivative factors in \((t^3 f)'\), leaving
\[
 m(k,p)=\frac{C_*}{3}F\sqrt{KPQ}\,\widehat{t^3 f'}(s)+O(K^{5/2}).
\]
This holds uniformly for bounded detuning, including \(s=0\). All compact smooth nonzero windows give a nonzero transform here. For repeated daughters the auxiliary full labeled entry counts out of the ordered lattice sum with the same factor \(1/2\) as for distinct daughters, because the normalized Bose entry is smaller by \(1/\sqrt2\).

## Weighted lattice shells

Choose an orthogonal frame with first axis \(e=k/K\). At detuning \(s\) the daughter ellipsoid has center \(k/2\) and semiaxes
\[
 \alpha_K(s)=\frac{K+s}{2c},\qquad
 \beta_K(s)=\sqrt{\alpha_K(s)^2-K^2/4}.
\]
Parametrize it by \(p=k/2+A_K(s)z\), \(z\in S^2\), with \(A_K\) the diagonal map of these semiaxes in this frame. Let \(u=z\cdot e\). The focal distances are \(P=\alpha_K+Ku/2,\ Q=\alpha_K-Ku/2\). In the \((s,z)\) coordinates the volume density is
\[
 \alpha_K'\,\bigl[\beta_K^2u^2+\alpha_K^2(1-u^2)\bigr]
   =\frac{PQ}{2c}
\]
against \(ds\,d\sigma(z)\). This follows by taking the determinant of the two sphere tangent columns and the column \(\partial_s(A_K z)\).

For any smooth compact cutoff in detuning, consider the physical-space function proportional to
\[
 W_K(p)=
  \left(\frac{F}{K^2}\right)^2 \frac{PQ}{K^2}
  |\widehat{t^3 f'}(s)|^2\,\vartheta(s) .
\]
It has bounded gradient in \(p\) and angular derivatives of each fixed order uniformly in \(K,e,E\) on a fixed bounded range of \(s\). The enlarged support shell contains \(O(K^2)\) lattice points. Indeed the detuning is \(2c\)-Lipschitz in \(p\), so each unit lattice cube centered in the shell lies in a fixed-width enlarged shell. The ellipsoid volume \((4\pi/3)\alpha_K\beta_K^2\) has derivative \(O(K^2)\) there.

The Fourier integral of \(W_K\) at any nonzero lattice frequency \(n\) is \(O(K/|n|)\). In the ellipsoid parametrization the phase on each sphere is \(2\pi (A_K^Tn)\cdot z\) up to a constant, with \(|A_K^T n|\gtrsim K|n|\). Smooth angular amplitudes in dimension two give the bound \(O((K|n|)^{-1})\) for the sphere integral, uniformly in the phase direction. One can see this by putting the phase along the polar axis and integrating the longitude average by parts in the polar coordinate \(u\). The averaged smooth sphere function has a bounded first derivative up to \(u=\pm1\), since the linear transverse term averages to zero at each pole. The ellipsoid density contributes \(O(K^2)\), and the detuning range is fixed.

Convolve \(W_K\) with a smooth unit-mass kernel supported in a ball of radius \(\epsilon=K^{-1/4}\). The sum over lattice points changes by \(O(\epsilon K^2)\) by the gradient and support bounds, and the integral is preserved. Poisson summation for the mollified function bounds the nonzero frequencies by
\[
 C K\sum_{n\in\mathbb Z^3\setminus\{0\}}
        |n|^{-1}(1+\epsilon|n|)^{-4}
 =O(K\epsilon^{-2}).
\]
Both errors are \(o(K^2)\). Consequently the weighted count divided by \(K^2\) tends to the \(ds\,d\sigma\) integral with the limiting density \(PQ/(2cK^2)\). The estimates are uniform across orientations and over unit polarizations, including the corresponding polarized inner products.

To remove the compact detuning cutoff, take a sufficiently small fixed \(\delta_0>0\). On \(|s|\le\delta_0 K\), the three radii remain comparable to \(K\). The exact detuning factor in degree six and polynomial bound on terms of degree at most five give \(|\partial_t^j A|\le C_j K^{7/2}(1+|s|)\) on the support of \(f\). Integration by parts in time gives an arbitrarily decaying power of \(1+|s|\). Each unit detuning shell in this region has \(O(K^2)\) lattice points by the same volume comparison. The normalized tail for \(|s|>D\) here therefore tends to zero uniformly as \(D\to\infty\). On \(|s|>\delta_0 K\), all magnitudes are \(O_{\delta_0}(1+|s|)\). All time derivatives have polynomial bounds there, including the oscillator denominators because nonzero lattice radii are at least one. The same cube argument bounds a unit shell by \(O((K+|s|+1)^2)\), using the ellipsoid volume formula continued by zero below its degenerate segment. Rapid Fourier decay makes this region \(o(K^9)\) in the unscaled norm squared. The two discarded zero-mode points and the repeated mode have detuning of order \(K\); the latter is already counted with its correct weight.

## The constant and the domain

At the limiting shell,
\[
 \frac{F}{K^2}=\tfrac12 z^TEz,\qquad
 \frac{PQ}{K^2}=\frac{3-u^2}{4},\qquad
 \frac{1}{K^2}\frac{PQ}{2c}=\frac{3-u^2}{8c}.
\]
For real unit \(E\), the longitude integral of \((z^TEz)^2\) is \(\pi(1-u^2)^2/2\). The latitude integral of \((1-u^2)^2(3-u^2)^2\) is \(2752/315\). Multiplying these factors gives the angular integral \(43\pi/(1260c)\), before the factor \(1/2\) for ordered pairs and the squared time prefactor \(C_*^2/9\). Thus the two-sound projection satisfies
\[
 \lim_{|k|\to\infty} |k|^{-9}\|\Pi_{\mathrm{ss}}D_f|k,E\rangle\|^2
 = \frac{43\pi C_*^2}{22680c}\int_{\mathbb R}|\widehat{t^3 f'}(s)|^2\,ds .
\]
The integral equals \(2\pi\|t^3 f'\|_{L^2}^2\) and is strictly positive when \(f\ne0\). By polarization, the limiting Gram matrix of two orthonormal real transverse-tracefree states is this constant times the identity. This also controls complex superpositions.

The two-sound outputs at different total momenta are orthogonal. The closed graph on the incoming tensor one-particle sector therefore has domain \(D((1+H_0)^{9/2})\), with finite momentum support as a core. For this same one-tensor, two-scalar cubic, the other output from a single tensor is the triple-creation term. Its frequency mismatch is a positive sum, so smooth time smearing gives a square-summable creation kernel, whose action on one particle is bounded by bosonic symmetrization. Including this output leaves the same graph domain for the column. The result controls the incoming tensor block of the first-order mixed cubic in the fixed marked chart. Incoming sound in other mixed blocks and nonlinear coupled propagation remain open.

## Replay

    python3 -B ch39-marked-radiation-mixed-graph.py

The replay uses NumPy, SciPy and mpmath. It reads the two pinned adjacent tensor scripts and accepts path overrides. At \(K=5120\) the full tensor transfer agrees with the asymptotic amplitude within \(0.062\%\) at both signs of detuning, using both polarizations and two windows including one with three vanishing moments. The independent finite-radius limiting-symbol sums use a fixed detuning cap. Across axial, rotated and diagonal incoming modes they agree with the finite-radius prolate-coordinate integral within \(0.1\%\). The comparison to the finite-radius integral distinguishes the shell's curvature correction from the lattice error.
