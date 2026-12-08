# Strong commutation of spatially uniform radiation windows

On the exact isotropic radiation background of the marked model, two nonzero, nonnegative smooth compactly supported uniform time profiles with matched normalized material Grams have a common pure quasifree state. In that state their combined curvature–strain Wick operators strongly commute exactly when the profiles are proportional. Thus the distinct profiles with identical material Grams give two essentially self-adjoint operators on a common core whose spectral measures do not commute. [Compatible window construction](https://github.com/the-omega-institute/trureturing-experiments/tree/e8a4f69d8c1128663075f4142476e1d0199c58b8/experiments/quantum-geometry/3d-window-isotropic) · [Research issue #1972](https://github.com/the-omega-institute/trureturing-experiments/issues/1972)

## The radiation pair matrix element

Use \(a=\sqrt t\), conformal time \(\eta=2\sqrt t\), and a spatial torus of period \(2\pi\) in each direction. For a retained pair \(\{k,-k\}\) put \(K=|k|\), \(c_k=|k_h|^4 K/m\), and

\[
 A_h=\int h(t)a(t)^{-2}\,dt,\qquad B_h(z)=\int h(t)a(t)^{-2} e^{iz\eta(t)}\,dt.
\]

The conformal mode \(\sqrt{K/m}\,a^{-1}e^{-iK\eta}\) and the curvature prefactor \(|k_h|^2\) give the following Wick block when each opposite pair is counted once.

\[
 2c_k \bigl(A_h(N_k+N_{-k})+B_h(2K)a_k^\dagger a_{-k}^\dagger+\overline{B_h(2K)}a_k a_{-k}\bigr).
\]

The material blocks preserve number in the common material ground state. Denote the full self-adjoint closures by \(W_h,W_j\) and their Fock vacuum by \(\Omega\). The rapid decay of \(B_h(2K),B_j(2K)\) puts both vacuum images in \(D(E)\), where \(E=1+d\Gamma(\langle k\rangle^6)\). The energy-relative estimates for the common construction extend each operator from its finite-mode core to all of \(D(E)\). In particular, both ordered products act on the vacuum. Projection onto the normalized radiation pair \(\lvert k,-k\rangle\) selects creation followed by the number term on this pair. Two creations give four particles, and creation followed by annihilation gives the vacuum. The resulting matrix element is

\[
 \langle k,-k\rvert[W_h,W_j]\Omega\rangle
 =8c_k^2\bigl(A_h B_j(2K)-A_j B_h(2K)\bigr).
\]

Strong commutation means the spectral projections commute. Joint spectral calculus then gives equality of the two products on their common domain. Thus strong commutation makes this coefficient zero for every retained pair.

## How the torus frequencies determine the time profile

The difference \(F(z)=A_hB_j(z)-A_jB_h(z)\) is entire with \(|F(z)|\le C e^{T|z|}\), since both time supports lie in a compact interval in conformal time. If \(F\) is nonzero, remove its finite-order zero at the origin. Jensen's formula on radii between \(2R\) and \(3R\) then gives \(O(R)\) zeros in \(|z|\le R\). Each zero inside \(R\) contributes at least \(\log 2\) to the Jensen sum, while the log maximum on the outer circle is \(O(R)\). [Jensen's formula](https://kskedlaya.org/18.785/zeroes.pdf)

For integers \(n\ge 1\) and \(1\le q\le\sqrt n\), the mode \(k=(n,q,0)\) is retained and has \(K^2\in[n^2+1,n^2+n]\). These intervals are disjoint, and the values within an interval are distinct. For integer \(L\ge1\), the subfamily \(L^2\le n<2L^2\), \(1\le q\le L\), already gives \(L^3\) distinct samples at \(2K<4L^2\). The zero bound forces \(F\) to vanish identically. In conformal time it is the Fourier transform of \((A_hj-A_jh)a^{-1}\). Its derivatives at zero give all polynomial moments. By polynomial approximation on a compact interval containing the support, all moments of this real smooth density vanish only if the density vanishes. Since \(A_h,A_j>0\), the profiles are proportional. Conversely a positive proportionality of the profiles scales every Wick cutoff and hence its limiting self-adjoint closure by the same factor.

A single axial progression of samples at \(2K=2n\) can miss a nonzero smooth compactly supported density. For a bump \(g\) supported in a positive conformal interval shorter than \(\pi\), the function \(g(\eta)-g(\eta-\pi)\) has Fourier samples zero on all even integers. The count of distinct radii uses modes in two directions.

## Regular representations with strong resolvent limits

The necessary condition also holds in a common regular CCR representation whenever the two sequences of self-adjoint uniform Fourier cutoffs converge in strong resolvent sense. For each fixed retained radiation pair, its finite-dimensional Weyl subgroup is represented in Schrödinger form with possible multiplicity. Once a cutoff contains the chosen pair, conjugating a Weyl operator in that subgroup by the cutoff unitary is the finite-dimensional symplectic action of the pair block. The complementary modes commute with this subgroup, and scalar Wick shifts cancel in the conjugation. Strong resolvent convergence passes these bounded conjugations to the limiting unitaries at each fixed flow parameter.

Strong commutation would therefore make the two symplectic actions commute. To see the necessary pair coefficient, use the complex linear span of \(a_k,a_{-k}^\dagger\) in those finite-dimensional actions. Up to the common nonzero flow scalar, the linear commutator action of the block with coefficients \(A,B\) is represented by

\[
 \begin{pmatrix}-A&-B\\\overline B&A\end{pmatrix}
\]

when the generators are written as a column. Its commutator with the corresponding matrix for \(A_j,B_j\) has upper right entry \(2(A_hB_j-A_jB_h)\). The ordering convention for composing the linear actions can change the overall sign and leaves the vanishing condition unchanged. Faithfulness of the Weyl labels follows by commuting with all other Weyl operators in this finite nondegenerate sector. The same frequency argument now forces proportionality. This conditional result uses the bounded Weyl actions and applies whenever the cutoff limits exist in the stated sense. Spatially nonuniform tests and nonlinear couplings remain open.

## Exact witness replay

```sh
python3 ch39-radiation-window-commutation.py
```

In \(x=\sqrt t\), let \(\phi_j(x)=u^2(1-u)^2\) for \(u=20(x-1-3j/20)\in[0,1]\), extended by zero. Take \(s_j=(-1)^j\binom5j\) for \(0\le j\le5\), and set \(h_\pm(x^2)=\tfrac12x^5\sum_j(1\pm s_j/20)\phi_j(x)\). The material weights reduce to \(1,x,\ldots,x^4\) against the signed sum of the bumps. The fifth finite difference kills these five moments. The radiation number integrals are also equal to the common moment of degree four.

At \(k=(1,0,0)\) the exact rational Taylor bounds put \(\Re[e^{-4i}(B_{h_+}(2)-B_{h_-}(2))/A_{h_+}]\) between \(-0.00236655\) and \(-0.00236654\). Convolving each \(\phi_j\) with the same nonnegative unit-mass smooth kernel of radius \(10^{-5}\) preserves the moment cancellations. The derivative bounds in the replay show that the real part for the resulting smooth profiles stays below \(-1/500\). The replay also checks the vacuum-to-pair matrix entry with Gaussian rational arithmetic and the distinct lattice sample count at increasing finite sizes.
