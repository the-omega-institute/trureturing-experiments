# Spatial localization of the isotropic material Wick square

On the exact isotropic radiation branch, consider the spatially uniform strain Wick square with a fixed nonzero nonnegative smooth compactly supported time profile \(h\). Give the same time profile a nonconstant smooth real spatial multiplier \(g\). No centered translation-invariant regular quasifree state has bounded cutoff variance for both. At a common radial cutoff \(R\), the infimum of the sum of their variances grows as \(R^3\), including when the states vary with \(R\). The same conclusions hold when the horizontal curvature square is included in both probes. The localized probe has this sharp growth in the product state adapted to the uniform material quadratic even though its radiation pair contribution stays bounded. These statements include nonnegative multipliers such as \(g=1+\tfrac12\cos x\). [Research issue #1974](https://github.com/the-omega-institute/trureturing-experiments/issues/1974) · [Isotropic mode construction](https://github.com/the-omega-institute/trureturing-experiments/tree/e8a4f69d8c1128663075f4142476e1d0199c58b8/experiments/quantum-geometry/3d-window-isotropic)

## The localized material pair coefficient

Here \(a=\sqrt t\), \(I=a^{-2}\), \(K=|k|\), and \(\lambda_k=|k_h|\). Work on the torus of period \(2\pi\) in each spatial direction. Only \(\lambda_k>0\) is retained. The separated material field has \(q_k=Q_k+(\theta+\epsilon_k\chi)p_k\), where \(\epsilon_k=K^{-2}\), \(\theta\) is affine in \(\sqrt t\), and \(\chi\) is affine in \(1/\sqrt t\). Both are strictly increasing. The differential symbol of strain is \(I(t)D_k\) times \(q_k\), with \(D_k=ik_nK^2\) in a real rotated horizontal frame chosen once for \(k,-k\). Thus \(|D_k|=\lambda_k K^2\) and \(D_{-k}=\overline D_k\). [Differential strain reading](https://github.com/the-omega-institute/trureturing-experiments/tree/d63ee7fdbdeba7e7464e6c7041d9d1d9ef0aeff9/experiments/quantum-geometry/3d-horizontal-curvature)

Set \(A=\int hI^2dt\), use the probability measure \(d\nu=hI^2dt/A\), and let \(\Theta=\theta-\int\theta\,d\nu\), \(X=\chi-\int\chi\,d\nu\). Write

\[
 T_\epsilon=\Theta+\epsilon X,\qquad s_\epsilon^2=\int T_\epsilon^2d\nu,\qquad C_{\epsilon\epsilon'}=\int T_\epsilon T_{\epsilon'}d\nu.
\]

The oscillator ground annihilation coefficient of \(q_k\) is \(u_\epsilon=(T_\epsilon+i s_\epsilon)/\sqrt{2s_\epsilon}\). The momentum coefficient is \(1/\sqrt{2s_\epsilon}\) in the convention \([Q,p]=i\). Diagonal creation vanishes since \(\int u_\epsilon^2d\nu=0\). For different modes, conjugating both coefficients gives the same real mixed integral,

\[
 \int u_\epsilon u_{\epsilon'}\,d\nu
 = \frac{C_{\epsilon\epsilon'}-s_\epsilon s_{\epsilon'}}{2\sqrt{s_\epsilon s_{\epsilon'}}}
 =-\frac{\det\operatorname{Cov}_{\nu}(\theta,\chi)\,(\epsilon-\epsilon')^2}
 {2\sqrt{s_\epsilon s_{\epsilon'}}(C_{\epsilon\epsilon'}+s_\epsilon s_{\epsilon'})}.
\]

The determinant is positive because \(1,\sqrt t,1/\sqrt t\) are linearly independent on an interval where \(h>0\). The denominator is positive and bounded above and below on \([0,1]^2\). In fact \(s_\epsilon>0\), and every pair of \(T_\epsilon\) is strictly increasing so has positive covariance. The determinant identity follows by expressing the two rows \((1,\epsilon),(1,\epsilon')\) against the same two-dimensional covariance matrix.

Use \(\widehat g(\ell)=\int_{\mathbb T^3} g(x)e^{-i\ell\cdot x}dx/(2\pi)^3\). For distinct modes \(k,k'\), the ground-state Wick pair coefficient is the integral above times \(2A\widehat g(k+k')\overline{D_kD_{k'}}\). Both orders in the quadratic give the same coefficient. Fix \(\ell\ne0\) with \(\widehat g(\ell)\ne0\) and take \(k'=\ell-k\). On a solid angular cone away from the vertical axis and orthogonality to \(\ell\), \(|\epsilon_k-\epsilon_{k'}|\asymp K^{-3}\) while \(|D_kD_{k'}|\asymp K^6\). For \(K\) in a fixed interior annulus of the radius-\(R\) ball, every such pair has both modes below cutoff and its coefficient is bounded away from zero. There are order \(R^3\) unordered pairs in the annulus. At \(\ell=0\) the two radii are equal and the coefficient vanishes.

For the product-state upper bound, for each \(\ell\) the size is bounded by a constant times

\[
 |\widehat g(\ell)| K^3K'^3(\epsilon_k-\epsilon_{k'})^2
 =|\widehat g(\ell)|\frac{(K-K')^2(K+K')^2}{KK'}
 \le C|\widehat g(\ell)| |\ell|^2(1+|\ell|)^2.
\]

Here \(|K-K'|\le |\ell|\) and both radii are at least one. Each \(\ell\) has \(O(R^3)\) retained pairs and the squared bound is summable in \(\ell\) by smoothness. The radiative sector in the conformal state has two creation frequencies with sum \(K+K'\) after conversion to conformal time. Time integration gives rapid decay in that sum, sufficient to make its pair matrix square-summable even with the size \(O(K^{5/2}K'^{5/2})\) from the two curvature symbols. The two vacuum pair sectors are orthogonal in the product state. This state gives an \(O(R^3)\) variance sum for either choice of probes.

## Lower bound with translation-invariant quasifree correlations

For the uniform cutoff, put the material quadratic into its exact oscillator ground coordinates. When curvature is included, also use the exact radiation ground of the positive uniform radiation Gram. Its isotropic conformal form has number coefficient \(A_h=\int h a^{-2}dt\) and pair coefficient \(B_h(2K)=\int h a^{-2}e^{2iK\eta}dt\). For every retained \(K\), \(|B_h(2K)|<A_h\) because the phase is nonconstant on an interval where \(h>0\). Rapid decay of \(B_h\) bounds the radiation ground change of coordinates. These oscillator transformations preserve the translation labels. A Wick subtraction for any centered quasifree state differs from normal ordering in the oscillator ground by a constant, so the centered uniform operator is a sum of centered numbers with positive weights. On the cone the material weights are comparable to \(K^6\) and the radiation weights to \(K^5\).

For a ground-coordinate annihilator \(b_i\) write \(n_i=\langle b_i^\dagger b_i\rangle\). Gaussian contraction gives \(\operatorname{Var}(N_i)=n_i(n_i+1)+|\langle b_i b_i\rangle|^2\). For distinct commuting oscillators the covariance of their numbers is \(|\langle b_i b_j\rangle|^2+|\langle b_i^\dagger b_j\rangle|^2\). Hence the uniform variance dominates the sum of its squared weights times \(n_i\), including in states that correlate radiation and material.

For a fixed \(\ell\ne0\), in the localized cutoff use the vectors \(b_{M,k}^\dagger b_{M,k'}^\dagger\Omega\) with \(k'=\ell-k\) for the annular pairs just constructed. Here \(M\) labels the material oscillator and \(\Omega\) is the state's cyclic vector. Take a representative of each unordered distinct pair. Translation invariance makes the two witness annihilators contract with distinct field legs of opposite translation labels. It also makes Wick contractions between distinct unordered witness pairs vanish. The witness norm is \(\sqrt{(1+n_{M,k})(1+n_{M,k'})}\). In the overlap with the localized centered operator acting on \(\Omega\), the contraction with the matching material creation contributes the ground coefficient times \((1+n_{M,k})(1+n_{M,k'})\). Each alternative contraction has a factor \(\sqrt{n_{M,k}}\) or \(\sqrt{n_{M,k'}}\) by the canonical commutation relations and Cauchy–Schwarz. Translation invariance leaves just the indicated pair of wave vectors, with possible anomalous contractions at the opposite signs. This includes cross-sector contractions when curvature is included.

Call an annular edge good when at both signs of its endpoints the material occupations satisfy \(R^6\sqrt{n_M}\le\delta\) and all the radiation occupations involved are at most one. The constant \(\delta>0\) is chosen small using the lower bound for the ground coefficient on the fixed cone. On good edges each alternative material contraction contributes at most \(C\delta\), since the unintegrated pair weight is \(O(R^6)\), the temporal coefficients are uniformly bounded, and its other contraction is bounded. Curvature has pair weight \(O(R^5)\), with uniformly bounded normalized temporal coefficients, so its alternative contractions obey the same error bound. Thus the normalized orthogonal witnesses have a uniform positive overlap magnitude on good edges. If at least a fixed fraction of the order-\(R^3\) edges are good, their squared overlaps give the required localized variance lower bound. Otherwise each failed edge has at least one occupation contributing a fixed positive amount to the uniform variance. A signed mode occurs in at most two edges after accounting for both signs, so the uniform variance is then at least a constant times \(R^3\). This proves the lower bound also for cutoff-dependent states. The argument leaves nontranslation-invariant covariances and nonlinear couplings open.

## Replay

```sh
python3 -B ch39-localized-material-wick.py
```

The rational check evaluates the covariance determinant identity with three distinct positive times in \(\sqrt t\). It also verifies the directional derivative factor and counts disjoint unordered pairs for the concrete harmonic \(\ell=(1,0,0)\). The integral proof above applies to smooth compactly supported time windows.
