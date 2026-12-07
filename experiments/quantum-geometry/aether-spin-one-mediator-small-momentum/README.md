# The transverse cut as spatial momentum approaches zero

The heavy–light rest current of the original Gaussian doublet is nonzero. We test whether retaining the transverse metric shift can remove this cut in the small, nonzero momentum limit. The answer controls matching to a causal local curl mediator on a fixed frequency band around \(\Omega=3\). [Rest Ward calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/1630) · [Large-energy matching bound](https://github.com/the-omega-institute/trureturing-experiments/pull/1668) · [Research issue #1674](https://github.com/the-omega-institute/trureturing-experiments/issues/1674)

## The matter spectral matrix near rest

Use the massive noncommuting doublet and canonical sources \(O_A=J_x/\sqrt{c_{14}}\), \(O_b=T^{0x}-J_x\), \(c_{14}=1/2\). Take the signed momentum \(K\hat e_3\), and fix a sufficiently small closed frequency interval \(I\) containing \(3\) in its interior. At \(K=0\), the light–light and heavy–light cuts are open on \(I\), and heavy–heavy is closed. Indeed the mixed shell at \(\Omega=3\) has \(r^2=13/16\) and both radial derivatives are positive. \(E_L(0)<1\) and \(E_H(0)^2>115/32\), so \(2E_L(0)<3<2E_H(0)\). Each open channel has one positive radial root for \(K=0\), uniformly separated from zero with positive energy derivative over \(I\). Compactness of the nearby level sets follows from the lower positive principal matter speed. For small \(|K|\), the roots therefore extend analytically with the angle and \(K\) as parameters. Away from their fixed neighborhoods the compact energy-level equation has a positive uniform residual in absolute value. This permits analytic integration on the fixed sphere, using the analytic simple eigenprojectors to form the products of pair vertices. Reflection of the third coordinate preserves the transverse source polarization and gives an even density matrix in \(K\).

At rest, the Ward relation makes the shift form factor zero on every pair. For the mixed pair the wave form factor is nonzero. At \(\Omega=3\) its canonical spectral weight is
\[
\rho_{AA}(3,0)=\frac{13\sqrt{13}}{9216\pi}>0
\]
by the rest calculation and \(c_{14}=1/2\). The light–light shift density supplies a nonzero leading pivot for \(K\ne0\). On the rest shell let \(r>0\) solve \(2E_L(r)=\Omega\), with \(E_L'(r)>0\). At \(\mathbf p=r n\) the partner radius shifts by \(-K n_3+O(K^2)\), with the change of the common radius dropping out of the energy difference to first order. The shift vertex is
\[
-p_x\bigl(E_L(|\mathbf p|)-E_L(|\mathbf K-\mathbf p|)\bigr)
\langle v_L(\mathbf p),v_L(\mathbf K-\mathbf p)\rangle,
\]
using the shift gradient matrix \(-I\), real normalized eigenvectors and the common pair phase of the cutoff calculation. Its first-order coefficient is \(-r n_1 E_L'(r)n_3\). Squaring, integrating using \(\int n_1^2n_3^2\,dn=4\pi/15\), and using the radial Jacobian \(2E_L'(r)\) gives
\[
\rho^{LL}_{bb}(\Omega,K)=
K^2\,\frac{r^4 E_L'(r)}{240\pi E_L(r)^2}+O_I(K^4).
\]
The identical-pair measure is \(r^2\,dr\,dn/(32\pi^2 E_L(|\mathbf p|)E_L(|\mathbf K-\mathbf p|))\) times the energy delta function. The leading term is uniformly positive after division by \(K^2\). The total \(\rho_{bb}\) is at least \(\rho^{LL}_{bb}\) by positivity in each channel. Evenness and the rest Ward cancellation give \(\rho_{Ab}=O_I(K^2)\). We conclude that
\[
\rho_{AA}(\Omega,K)-\frac{|\rho_{bA}(\Omega,K)|^2}{\rho_{bb}(\Omega,K)}
=\rho_{AA}(\Omega,0)+O_I(K^2).
\]
Shrink \(I\) about \(\Omega=3\) to make the right side uniformly bounded below by a positive constant for all sufficiently small nonzero \(K\).

## Matching a fixed energy band

For the real-frequency upper boundary of the retained Gaussian matter inverse, let \(g(K)>0\) multiply its spectral part. As long as the chosen interval \(I\) lies within the regulator or within the region of unchanged spectral density, \(\operatorname{Im}_{\mathrm H}D=-g(K)\rho/2\). Wherever the shift is eliminated, the Schur cut is \(-2\operatorname{Im}S=g(K)u^\dagger\rho u\) for \(u=(1,-D_{bb}^{-1}D_{bA})^{\mathsf T}\). The positive pivot ensures \(D_{bb}\ne0\). Completing the spectral square over the complex second component makes the preceding estimate uniform in the Hermitian contact terms. On the entire interval \(-2\operatorname{Im}S\ge C_I g(K)\) for some \(C_I>0\).

A metric-causal local mediator in the curl-derivative class has deweighted inverse cut of total mass at most \(1-c_A^2\), after division by \(2\pi K^2s\) at squared frequency \(s=\Omega^2\). Thus matching this fixed band for small \(K\) requires
\[
1-c_A^2\ \ge\
\frac{C_I g(K)}{2\pi K^2}
\int_{s\in I^2}\frac{ds}{s},
\]
where \(I^2=\{\Omega^2:\Omega\in I\}\). Using the full uniform Schur expansion gives the limiting necessary bound
\[
\limsup_{K\to0}\frac{g(K)}{K^2}
\le
\frac{\pi(1-c_A^2)}
{\displaystyle\int_I\rho_{AA}(\Omega,0)\,\frac{d\Omega}{\Omega}} .
\]
Thus \(g(K)=O(K^2)\) is necessary. Positive fixed normalization fails as \(K\) approaches zero, even for a band of bounded frequencies. The comparison concerns matching the inverse cut in the specified local mediator class. The reduced matter observable and a full interacting completion require their own locality analysis.

## Replay

The Python replay reuses the massive dispersions of the cutoff experiment. It integrates the light–light and heavy–light spectra at \(\Omega=3\) for decreasing positive momenta and compares the spectral Schur complement and scaled light–light pivot with their rest values. The proof uses analytic expansion and the Ward identity, while the replay checks their fixed-parameter consequences.

```text
python3 ch39-aether-spin-one-mediator-small-momentum.py
```
