# Spatial localization with arbitrary quasifree correlations

On the exact isotropic radiation branch, the spatially uniform material strain Wick square and the same time profile with any nonconstant smooth real spatial multiplier have a sharp joint cutoff variance of order \(R^3\). This bound holds for arbitrary centered regular quasifree states, including intermode and material–radiation correlations and choices of states that depend on \(R\). The same result holds when both probes also include the horizontal curvature Wick square. The time profile is smooth, compactly supported in positive proper time and nonnegative, with nonzero integral. The cutoff is the full radial cutoff on the three-torus. [Research issue #1976](https://github.com/the-omega-institute/trureturing-experiments/issues/1976) · [Localized mixed pair and product-state estimates](https://github.com/the-omega-institute/trureturing-experiments/pull/1975)

## Finite covariance estimate

At finite cutoff use orthonormal canonical coordinates of the exact uniform Gaussian ground. The uniform quadratic matrix \(W\) is positive diagonal with repeated canonical oscillator weights and commutes with the orthogonal canonical complex structure \(J\), which satisfies \(J^2=-I\). Write \(G\) for the real symmetric localized quadratic matrix. The centered covariance in the state is \(S=I/2+\Delta\), with \(S+iJ/2\) positive semidefinite. Normal-ordering shifts are scalars and leave variance invariant. For a real symmetric quadratic matrix \(H\), Gaussian contraction in the convention \([X_i,X_j]=iJ_{ij}\) gives

\[
 V_H=2\operatorname{tr}(HSHS)+\tfrac12\operatorname{tr}(HJHJ).
\]

Conjugation by \(J\) preserves the Hilbert–Schmidt inner product and splits each symmetric matrix into the components commuting and anticommuting with \(J\). Let \(G=P+B\) and \(\Delta=N+A\) be those splittings, with \(P,N\) commuting and \(B,A\) anticommuting. The uncertainty condition gives \(N\succeq0\). To see it directly, extend the real matrix to complex coordinates, restrict the uncertainty inequality to the eigenspace of \(iJ\) with eigenvalue \(-1\), and use that \(A\) maps each eigenspace into the other. The restriction is then exactly that of \(N\); complex conjugation gives positivity on the other eigenspace.

Put \(T=W^{1/2}\Delta W^{1/2}\). Expansion around the uniform ground yields

\[
 V_W=2\lVert T\rVert_{\rm HS}^2+2\operatorname{tr}(W^2N)\ge 2\lVert T\rVert_{\rm HS}^2.
\]

The localized ground variance is \(V_{G,0}=\lVert B\rVert_{\rm HS}^2\). Expanding at the same ground gives

\[
 V_G=V_{G,0}+2\operatorname{tr}(G^2 N)+2\operatorname{tr}((PB+BP) A)
       +2\operatorname{tr}(G\Delta G\Delta).
\]

The first correction is nonnegative. The linear term is controlled by the Hilbert–Schmidt inequality and the orthogonal parity splitting of \(T\), and the remaining term is controlled by twice \(\lVert W^{-1/2} G W^{-1/2}\rVert^2\lVert T\rVert_{\rm HS}^2\). In particular,

\[
 V_G\ge V_{G,0}
 -2\lVert W^{-1/2}(PB+BP)W^{-1/2}\rVert_{\rm HS}\lVert T\rVert_{\rm HS}
 -2\lVert W^{-1/2} GW^{-1/2}\rVert^2\lVert T\rVert_{\rm HS}^2.
\]

The last inequality applies to sign-changing spatial multipliers as well. The weighted linear coefficient is at most \(2\lVert W^{-1/2} PW^{-1/2}\rVert\,\lVert W^{1/2}BW^{-1/2}\rVert_{\rm HS}\), by factoring each product and using the transpose for its reversed order.

## Uniform estimates in the Fourier cutoff

The material uniform weights are comparable to \(\lambda_k^2 K^4\) and the radiation uniform weights to \(\lambda_k^4 K\), where \(K=|k|\) and \(\lambda_k=|k_h|\ge1\) on the retained lattice. Only the exact separated material and radiation sectors enter. Their normalized time coefficients are uniformly bounded on the compact support. The localized matrix therefore has entries bounded by a constant times the geometric mean of the two corresponding uniform weights times the spatial Fourier coefficient at the sum or difference of the modes. The two sectors are uncoupled in the probe matrix. In complex Fourier coordinates, a number block uses the difference harmonic and a pair block uses the sum. The equivalent real formulation uses their two signs. The row and column sums of \(W^{-1/2}GW^{-1/2}\) are bounded by the absolute sum of the Fourier coefficients. Its operator norm and that of its commuting part are therefore bounded independently of cutoff.

For the material pair block, the exact mixed Gram identity gives an absolute amplitude bounded by \(C |\widehat g(\ell)| |\ell|^2(1+|\ell|)^2\) on the sum harmonic \(\ell\). The weight ratio \(\sqrt{W_k/W_{k'}}\) on that harmonic grows at most polynomially in \(1+|\ell|\). In fact \(|K-K'|\le |\ell|\) and \(|\lambda_k-\lambda_{k'}|\le |\ell|\), with both denominators at least one. Smoothness of \(g\) and \(O(R^3)\) pairs per harmonic give \(\lVert W^{1/2}BW^{-1/2}\rVert_{\rm HS}=O(R^{3/2})\) for material. The same argument without the weight ratio gives the material upper bound for \(V_{G,0}\). A fixed nonzero harmonic has the order-\(R^3\) material lower bound because the coefficient is separated from zero on an interior annular cone.

For radiation, the conformal pair kernel has rapidly decreasing time factor in \(K+K'\), times \(\widehat g(k+k')\) and polynomial radial weights. The exact uniform radiation ground differs from the conformal coordinates by a two-mode Bogoliubov map whose anomalous part decreases faster than every power of \(K\). Converting a conformal radiation number matrix into a pair matrix brings at least one such factor, at \(K\) or \(K'\). The same term carries a spatial coefficient at the resulting pair harmonic \(\ell\). Since \(|K-K'|\le |\ell|\), arbitrary decay in either one radius and in \(|\ell|\) gives arbitrary decay in \(K+K'\). The radiation pair therefore has bounded weighted Hilbert–Schmidt norm in the exact ground uniformly in \(R\). These estimates use the covariance of the uniform reference ground to compute the kernels and allow arbitrary actual covariance \(S\).

Combining the bounds gives constants \(c,C_1,C_2>0\) independent of \(R\) and of the state, such that for large \(R\)

\[
 V_G \ge cR^3-C_1 R^{3/2}\sqrt{V_W}-C_2 V_W.
\]

If \(V_W\) is at least a sufficiently small fixed multiple of \(R^3\), it already gives the joint lower bound. Otherwise the two errors consume at most half the leading lower bound, so \(V_G\) gives it. The common reference ground supplies \(V_W=0\) and \(V_G=O(R^3)\). This proves the sharp infimum of the sum among centered quasifree states. Fully non-Gaussian covariance bounds and nonlinear operators remain open.

## Replay

```sh
python3 -B ch39-localized-correlated-wick.py
```

A rational symplectic shear correlates distinct mode pairs. Additional correlated classical noise gives mixed controls. The replay checks the commuting and anticommuting covariance split, the exact variance identities, the signs of the trace contributions, and separate error bounds for a real indefinite localized matrix.
