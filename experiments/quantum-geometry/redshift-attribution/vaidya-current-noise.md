# A two-window field variance below the future vacuum

In a free outgoing chiral scalar field, a positive energy flux on every escaping ray can coexist with a measured quadrature variance below its future-vacuum value. For one ingoing thin shell, the two smooth temporal windows below give a predicted variance ratio of **0.9966089511**. A positive Glauber–Sudarshan mixture of coherent fields on the same future vacuum has ratio at least one. The experiment uses a prescribed classical geometry and a specified quantum test field. [Shell timing and mean-stress calibration](vaidya-chiral-stress.md)

## State, ray map and two-point function

In units of the initial geometrized mass, let an ingoing shell at advanced time zero change the exterior mass from $m=1$ to $M=2$. Assume a free, massless $1+1$ dimensional outgoing scalar with negligible backscatter. An escaping ray crosses at $r>4$. Choose stationary Schwarzschild retarded coordinates $u_a(r)=-2r-4a\log[(r-2a)/(2a)]$ on the two sides, $u=u_2(r)$ and $p(u)=u_1(r)$. The derivative is $p'=(r-4)/(r-2)$. The input is the vacuum defined by the initial retarded coordinate. The reference is the vacuum of positive frequencies in the future coordinate. Timing pulses determine the ray map independently of the field noise.

For $j=\partial_u\phi$, its vacuum Wightman function, in units of $\hbar/(4\pi)$, is $-1/(u-v-i0)^2$. The initial vacuum pulls back by $p$ with a factor $p'(u)p'(v)$. The smooth symmetric covariance difference at distinct points is

$$
K(u,v)=\frac{1}{(u-v)^2}-\frac{p'(u)p'(v)}{[p(u)-p(v)]^2}.
$$

Taylor expansion gives $K(u,u)=-\{p,u\}/6=(r^2-4.5r+4)/[6r^3(r-2)^2]>0$ throughout the escaping fan. This diagonal is proportional to the excess chiral energy density. Correlations between different rays enter a quadrature measurement. At the two crossing radii 6 and 7 the first diagonal is $0.000626929012346$ and $K_{22}-K_{12}^2/K_{11}=-1.75315950075\times10^{-6}$. The combination of point weights $(-K_{12}/K_{11},1)$ has negative excess. Replacing each point by a positive, unit-integral smooth bump of sufficiently small support preserves its sign by continuity. Each individual unsmeared vacuum variance is ultraviolet divergent. [Related conformal-coordinate field correlations](https://doi.org/10.1103/PhysRevD.70.125008)

## Finite windows and complete vacuum variance

For a center $c$ and half-width $w$, take $b_{c,w}(u)$ proportional to $w^{-1}\exp[-1/(1-((u-c)/w)^2)]$ inside $|u-c|<w$, and zero outside, normalized to unit integral. Use the real weight $f=b_{-94,90}-0.08\,b_{12,16}$ and measure $J_f=\int f j\,du$. These windows cover $(-184,-4)$ and $(-4,28)$ in the common future coordinate, with every derivative vanishing at their shared endpoint. Their smeared current commutator vanishes because it is proportional to the integral of one weight against the other's derivative. The profile is chosen for this particular ray map. It can be fixed before acquiring signal data.

Write $V_0,V_p$ for variances multiplied by $4\pi/\hbar$. For the unnormalized Fourier transform $\widehat f(k)=\int e^{-iku}f(u)\,du$, the complete vacuum fluctuation is

$$
V_0=\int_0^\infty k|\widehat f(k)|^2\,dk
=\frac12\int_{\mathbb R^2}\left[\frac{f(u)-f(v)}{u-v}\right]^2du\,dv.
$$

Plancherel's identity gives the second expression. In the initial affine coordinate evaluate the same full-line functional on $f\circ p^{-1}$ supported on the image of the windows and extended by zero outside. This gives $V_p$. Independently integrate $f(u)K(u,v)f(v)$ over the two windows for the excess. Both positive variances include the analytic contributions from the exterior of the integration interval.

| Quantity | Model prediction in initial-mass time units |
|---|---:|
| Full future-vacuum variance $V_0$ | $0.000447856981140$ |
| Full initial-vacuum variance $V_p$ | $0.000446338276221$ |
| Excess $V_p-V_0$ | $-0.000001518704920$ |
| Fractional deficit | $0.003391049$ |

With time units restored, the variances scale as inverse time squared and the ratio is dimensionless. Both integrals agree when the per-window quadrature order is doubled from 96 to 192. This is a numerical prediction for the displayed finite windows. For any positive Glauber–Sudarshan mixture, conditioning on the classical displacement gives the same variance $V_0$ and a shifted mean. Averaging adds the nonnegative variance of these means. A measured deficit therefore excludes this class for the filtered future-field mode.

## Detector and reference requirements

Use the same phase-resolved linear current readout for both windows, with a common phase reference, the stated relative gain, and the same filters for signal and reference. Form the signed sum on each realization **before** estimating its variance. Separate variance estimates from unpaired records lose the cross covariance. Energy counts or two local redshift readings alone do not supply this observable. Independently calibrate the affine clock origin and unit at both ends of the ray map, the future vacuum noise, the receiver bandwidth, and any cross-correlated readout noise. The support is finite in time and its Fourier transform has tails, so a physical band-limited detector must validate its realized mode.

With efficiency $\eta$ and uncorrelated vacuum incident on the unused detector port, the ratio becomes $1+\eta(V_p/V_0-1)$. At $\eta=0.8$ it is $0.9972871609$. A differential systematic uncertainty of $0.002713$ in this ratio would consume the whole signal. For an uncorrected comparison to the ideal vacuum, a thermal unused port of occupation $n_b$ adds $2(1-\eta)n_b$ in vacuum units. A matched measured reference instead shares that background when its statistics and gain are stable.

For scale, take $10^7$ independent Gaussian quadrature realizations per preparation, with the matched vacuum reference, vacuum loss at $\eta=0.8$ and negligible systematics. The one-sided 1% critical sample-variance ratio is $0.99852977$ from $F_{n-1,n-1}$. The predicted power is about $0.9755$. For a positive mixture of coherent displacements the same lower-tail test is conservative under independent vacuum readout noise: conditional on the displacements, the signal sample variance times $(n-1)/V_0$ in matched vacuum units is noncentral chi-squared, which can only reduce its lower tail. Detector drift and correlated trials would require different statistics.

Wilson and colleagues measured two-mode squeezing in microwave radiation by rapidly modulating a SQUID termination. Their drive, modes and detector characterize that circuit. The prediction here concerns the two windows fixed by the thin-shell ray map. No shell field data enter the calculation, and quantum fields on a classical background already give the effect. [Circuit measurement](https://doi.org/10.1038/nature10561) · [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1313)

Run the NumPy/SciPy replay with `python3 experiments/quantum-geometry/redshift-attribution/vaidya_current_noise.py`.
