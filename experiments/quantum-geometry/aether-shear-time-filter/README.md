# Spacetime shear readouts in the massless tensor limit

A material shear readout smeared in space and time has bounded free-vacuum variance in the weak-reference limit exactly when its test has zero restriction to the limiting rod dispersion. After this cancellation, the variance tends to a finite spectral integral on the transverse æther dispersion. Compactly supported tests can realize this distinction. [Equal-time shear covariance](https://github.com/the-omega-institute/trureturing-experiments/pull/1608) · [Research issue #1611](https://github.com/the-omega-institute/trureturing-experiments/issues/1611)

## Spectral weights

Keep the couplings of the retuned flat model fixed and write $\beta=\eta/M_P^2$. For either transverse polarization, the spatial material metric component with one index along $\mathbf k$ has Fourier value $-ik\chi$ in spatial-vector gauge, where $k=|\mathbf k|$. In unit kinetic coordinates the two oscillator coefficients and velocity mixing are
$$
 A=\tfrac35 k^2+\tfrac18\beta-g^2,\qquad
 B=\tfrac14 k^2+\tfrac12\beta,\qquad
 g^2=\frac{\beta k^2}{k^2+2\beta}.
$$
The squared frequencies $\ell_-<\ell_+$ are roots of $(A-\ell)(B-\ell)-g^2\ell=0$. Put $\omega_\pm=\sqrt{\ell_\pm}$. The rod resolvent has numerator $\nu^2+A$ and denominator $(\nu^2+\ell_-)(\nu^2+\ell_+)$. Its residues are $R_+=(\ell_+-A)/(\ell_+-\ell_-)$ and $R_-=1-R_+$. The shear weights in the positive-frequency covariance are
$$
 W_\pm=\frac{k^2+2\beta}{M_P^2\beta}\frac{R_\pm}{2\omega_\pm}.
$$
For each fixed $k>0$ and $\beta\downarrow0$, the roots approach the rod and æther dispersions $k/2$ and $\nu_A k$, respectively, where $\nu_A=\sqrt{3/5}$. Differentiating the root equation gives the first corrections
$$
 \ell_-=k^2/4-\tfrac3{14}\beta+O(\beta^2/k^2),\qquad
 \ell_+=3k^2/5+\tfrac{47}{56}\beta+O(\beta^2/k^2),\qquad
 R_+=\frac{240\beta}{49k^2}+O(\beta^2/k^4).
$$

## Smearing and the limit

Use $\widehat F$ for the Fourier transform of the real spacetime test in the material transverse-vector component. For two transverse polarizations use the squared Hermitian norm of the test after projection. Assume the spectral test and its first frequency derivative are bounded by arbitrary inverse powers of $1+k$, uniformly in frequency, as for Schwartz tests and bounded polarization projectors. The vacuum variance is
$$
 \operatorname{Var}_0 X(F)=
 \int\frac{d^3\mathbf k}{(2\pi)^3}
    \sum_{\pm}W_\pm\,|\widehat F(\omega_\pm,\mathbf k)|^2 .
$$
For $k\ge\sqrt\beta$, the dimensionless matrices vary smoothly with $\beta/k^2\in[0,1]$. The positive roots are uniformly separated in this normalization. The discriminant can vanish only for $g=0$ and $A=B$ simultaneously, and at $\beta/k^2=0$ the two limiting speeds are distinct. Consequently $W_+\le C/(M_P^2 k)$, $W_-\le Ck/(M_P^2\beta)$, and $|\omega_--k/2|\le C\beta/k$. For $0<k\le\sqrt\beta$, the dimensionless positive roots obtained by dividing by $\beta$ are uniformly bounded above and away from zero by their product and sum. Also $(k^2+2\beta)/(M_P^2\beta)\le3/M_P^2$. Both weights are therefore bounded by $C/(M_P^2\sqrt\beta)$ on this ball.

The estimates permit the limit
$$
 \lim_{\eta\downarrow0}\eta\operatorname{Var}_0 X(F)
 =\int\frac{d^3\mathbf k}{(2\pi)^3}\,k\,|\widehat F(k/2,\mathbf k)|^2.
$$
A nonzero restriction on a set of positive measure gives divergence as $\eta^{-1}$. When the restriction is zero almost everywhere, the frequency derivative bound gives $|\widehat F(\omega_-,\mathbf k)|\le C_N\beta k^{-1}(1+k)^{-N}$ outside the shrinking ball. There the integrated rod contribution is $O(\beta)$. Both contributions on the ball tend to zero by its three-dimensional volume. Dominated convergence for the remaining branch gives
$$
 \lim_{\eta\downarrow0}\operatorname{Var}_0 X(F)=
 \frac{120}{49M_P^2\nu_A}
 \int\frac{d^3\mathbf k}{(2\pi)^3}\,
       \frac{|\widehat F(\nu_A k,\mathbf k)|^2}{k}.
$$
Thus the shell condition is necessary and sufficient in this test class. The apparent $1/k$ in the limiting measure is locally integrable in three dimensions.

## A compact test retaining the æther response

Take a real compact smooth vector test $U$ on material spacetime, put $V=(\partial_t^2-\Delta/4)\operatorname{curl}U$, and use the symmetric tensor test $J_{ij}=\partial_{(i}V_{j)}$ against the spatial material metric. All these operations preserve compact support. The Fourier symbol is a transverse-vector shear test since $\mathbf k\cdot\widehat V=0$. The time filter multiplies the other test factors by $-\omega^2+k^2/4$. This vanishes at the rod dispersion and equals $-(3/5-1/4)k^2$ at the æther dispersion. For example, take $U$ to be a fixed nonzero vector times smooth compact time and space bumps of nonzero integral. Its curl supplies a nonzero transverse test on an open set of small nonzero momenta, so the surviving variance is strictly positive. [Free field equation and the shell restriction](https://arxiv.org/abs/1208.1428)

The finite limit pertains to this linear free readout with fixed coefficients and a prescribed time profile. Its applicability to interacting material metric observables remains open.

~~~sh
python3 ch39-aether-shear-time-filter.py
~~~
