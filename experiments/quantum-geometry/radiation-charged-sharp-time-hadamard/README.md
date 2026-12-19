# Sharp-time stress fluctuations in a charged Hadamard reference

Fix a regular proper-time slice of the expanding charged anisotropic radiation background on the unit coordinate torus. The instantaneous oscillator vacuum at that slice fails the Hadamard condition and its Fock representation is inequivalent to a pure homogeneous Hadamard reference. The reference itself exhibits a different sharp-time obstruction. The variance of the spatially averaged energy ratio grows as the number of retained modes, and its cutoff laws escape every bounded interval under any deterministic centering. The construction uses the exact charged metric on a slab containing the observation slice.

## Hadamard data on the torus

Use normalized real sine and cosine modes, one real mode per nonzero vector of the full reciprocal lattice after pairing opposite vectors. Write \(\xi=(k,k_\perp)\), \(N=|\xi|\), and \(\hat\xi=\xi/N\). With \(V=b_x a^2\) and \(T'=L/V\) in proper time, the mode coordinate \(U=\sqrt L\,\chi\) obeys
\[
 U_{TT}+w_\xi(T)^2U=0,\qquad
 w_\xi=(V/L)\big(k^2/b_x^2+|k_\perp|^2/a^2+\mu^2\big)^{1/2}.
\]
Choose a smooth positive extension of the scale factors into an auxiliary static past, equal to the exact ones throughout a neighborhood of the slice. For example, interpolate their logarithms with a smooth cutoff on a fixed regular interval. Take the ultrastatic Klein–Gordon ground state there and propagate to the slice. A massless zero mode can be assigned a normalized smooth solution separately. The ultrastatic ground mode construction and propagation of the Hadamard condition give a translation-invariant pure Hadamard state on the slab and hence, by Cauchy evolution, on the original regular region. [Junker's static construction](https://arxiv.org/abs/hep-th/9507097) · [Radzikowski's microlocal Hadamard theorem](https://doi.org/10.1007/BF02100096)

The mode estimates below require only a finite interval from the static portion to the observation slice. There \(w_\xi\asymp N\) and each fixed-order time derivative is \(O(N)\), uniformly in direction. Set \(R_w=(w^{-1/2})_{TT}/w^{-1/2}\), \(W=w+R_w/(2w)\). The normalized trial mode \(v=(2W)^{-1/2}e^{-i\int W\,dT}\) matches the static ground data exactly at high frequency. It has residual \(O(N^{-2})v\), since \(W^2=w^2+R_w+O(N^{-2})\) and \(R_W=R_w+O(N^{-2})\). In the unit-current basis \((v,\bar v)\) this gives a transfer matrix differing from the identity by \(O(N^{-3})\) over the finite interval. Thus the exact Hadamard mode \(h\) and its derivative differ from \(v,v_T\) by \(O(N^{-7/2})\) and \(O(N^{-5/2})\), respectively. This also establishes the needed symbol estimates for the state on the torus directly.

## Comparison with instantaneous data

Use the constant phase of \(v\) that makes it positive at the observation slice. The instantaneous data are \(I=(2w)^{-1/2}\), \(I_T=-iwI\). For the trial mode, the negative-frequency coefficient of the decomposition of these data in \(v,\bar v\) is exactly
\[
 \beta_v=\tfrac12\sqrt{W/w}\big(1-w/W-iW_T/(2W^2)\big).
\]
The exact Hadamard basis changes this coefficient by \(O(N^{-3})\). In particular the negative-frequency coefficient in the Hadamard basis satisfies
\[
 \beta=-i\frac{w_T}{4w^2}+O(N^{-2}).
 \tag{1}
\]
To identify its leading factor define the positive function on the coordinate unit sphere and its logarithmic rate at the slice by
\[
 W_1(n)=\frac VL\sqrt{n_x^2/b_x^2+|n_\perp|^2/a^2},\qquad
 D(n)=\partial_T\log W_1(n).
\]
Writing \(H_x=\dot b_x/b_x\) and \(H_a=\dot a/a\) with dots in proper time gives
\[
 D(n)=\frac VL\frac{2H_a,n_x^2/b_x^2+(H_x+H_a)|n_\perp|^2/a^2}
                              {n_x^2/b_x^2+|n_\perp|^2/a^2}.
\]
Both rates are positive on the exact expanding charged shear branch. In fact \(H_x=(\dot V+2S)/(3V)\) and \(H_a=(\dot V-S)/(3V)\), where \(\dot V\ge L>S>0\). Hence \(D\) has a strictly positive minimum on the sphere. Along the full lattice \(w=NW_1(\hat\xi)+O(N^{-1})\) and \(w_T/w=D(\hat\xi)+O(N^{-2})\).

The real symmetrized mixed position–momentum covariance at the slice is \(\operatorname{Re}(\bar h h_T)=-w_T/(4w^2)+O(N^{-3})\) in the reference and zero in the instantaneous vacuum, in units of the common field normalization. A smooth translation-invariant Cauchy kernel on the torus has rapidly decaying Fourier coefficients. The displayed difference fails that property, which contradicts the smooth two-point difference required of two Hadamard states. Also \(|\beta|^2\) is bounded above and below by positive multiples of \(N^{-2}\), so its sum diverges and the Shale criterion excludes unitary equivalence of the two pure Fock representations for the same canonical field. [Shale's implementation theorem](https://doi.org/10.1090/S0002-9947-1962-0137504-6) · [Smooth difference of Hadamard two-point functions](https://arxiv.org/html/2305.11388v2#S5.SS2)

## Lattice laws at the fixed slice

Let \(C=\hbar L/J^2\) and use an ordinary coordinate cutoff \(0<N\le R\). Denote the spatially averaged energy ratio operator by \(Y_R\). In the reference Fock space its mode terms are the independent oscillator quadratics
\[
 C\big[G(2a^\dagger a+1)+F a^2+\bar F(a^\dagger)^2\big],
 \qquad G=|h_T|^2+w^2|h|^2,\qquad F=h_T^2+w^2h^2 .
\]
With both modes normalized, diagonalizing the positive oscillator gives \(G=w(1+2|\beta|^2)\). Equivalently this follows from squared amplitudes by resolving \(h,h_T\) in the instantaneous basis, whose negative component has the same modulus as (1). The current then gives \(|F|^2=G^2-w^2=4w^2|\beta|^2(1+|\beta|^2)\). Direct action on the vacuum gives the single-mode variance \(2C^2|F|^2=(C^2/2)D(\hat\xi)^2+O(N^{-1})\).

Set \(d_{\rm lat}=(2\pi)^{-3}\) for unit coordinate volume. Lattice Riemann sums give
\[
 \lim_{R\to\infty}R^{-1}\sum_{0<N\le R}|\beta_\xi|^2
       =\frac{d_{\rm lat}}{16}\int_{S^2}\frac{D(n)^2}{W_1(n)^2}\,d\omega(n),
 \qquad
 \lim_{R\to\infty}R^{-3}\operatorname{Var}_h(Y_R)
       =\frac{C^2 d_{\rm lat}}6\int_{S^2}D(n)^2\,d\omega(n).
 \tag{2}
\]
For the first integral, the rescaled \(|\xi|^{-2}\) weight is singular only at the origin. Lattice shell counts bound the excluded \(0<N\le\eta R\) contribution after division by \(R\) by \(O(\eta+R^{-1})\). On the complement ordinary bounded Riemann convergence applies. The \(O(N^{-3})\) error in \(|\beta|^2\) sums to \(O(1+\log R)\), which is smaller than \(R\). The variance uses a bounded angular integrand and its summable-to-leading-order remainder.

The vacuum law of \((Y_R-\langle Y_R\rangle_h)/\sqrt{\operatorname{Var}_h Y_R}\) converges weakly to the standard Gaussian. A centered oscillator quadratic applied twice to its vacuum gives components in the zero-, two- and four-quantum levels. The squared norm is \(O(1+G^2)=O(N^2)\) since \(F=O(1)\). The sum of the fourth centered moments is therefore \(O(R^5)\), while the variance squared has order \(R^6\) by (2). The Lyapunov condition follows. Let \(c_R\) be any real scalar sequence. The probability of \(Y_R-c_R\) falling in any fixed bounded interval tends to zero. Indeed the standardized interval has vanishing length, and the distribution functions converge uniformly to a continuous Gaussian distribution function. At the operator level every scalar shift also leaves the same diverging norm of the component of \(Y_R\Omega_h\) perpendicular to the vacuum \(\Omega_h\).

## Relation to the endpoint cutoff

The Hadamard slice data and the instantaneous slice data agree to \(o(1)\) in normalized WKB coefficients at large physical frequency. The uniform exact transfer in the directional calculation sends this difference to \(o(1)\) in the rescaled finite-time state on compact intervals and in the logarithmic endpoint slope. In the chosen Hadamard representation the endpoint and coupled-time integrals, and their respective Gaussian convergence arguments, therefore hold with the same leading coefficients and the exact means from this representation. This conclusion uses the mode estimates and the separate trace-norm approximation in each representation.

The divergence in (2) concerns a sharp proper-time spatial average on a regular slice. Spacetime-smearing is part of the distributional construction of the Wick stress tensor. [Brunetti, Fredenhagen and Köhler](https://arxiv.org/abs/gr-qc/9510056)

## Replay

The companion loads the immutable cutoff input from the neighboring experiment directory and checks the finite fixtures used for this calculation. [Pinned cutoff source](https://github.com/the-omega-institute/trureturing-experiments/blob/8cb3b9d189f494154dc34ccaec9d69d13bddf89a/experiments/quantum-geometry/radiation-charged-anisotropic-stress-cutoff/README.md)

~~~sh
python3 -B ch39-radiation-charged-sharp-time-hadamard.py
~~~
