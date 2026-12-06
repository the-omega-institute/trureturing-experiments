# A curvature-filtered variance and a fringe on the same quadrature

In a calibrated linear radiative mode, a positive ensemble of coherent waves can reproduce **all** first and second tidal moments of a one-quantum state. It then predicts a strictly larger first fringe than the one quantum at the half-fringe calibration. The difference can be tested with one bounded score sampled from one quadrature, including the independent Gaussian blank. This is a prediction for a receiver with quadrature readout. [One-fringe calibration and its geometry](tt-wave-fringe.md)

## Which curvature is measured?

Fix a freely falling receiver, its physical spatial triad and its clock. Consider a real, smooth finite-resolution filter of the linear tidal contraction $R^{(1)}_{\mu\nu\rho\sigma}u^\mu e_i^\nu u^\rho e_j^\sigma$ over its response region on a flat background. The linearized Riemann tensor is invariant under linearized coordinate gauge transformations there. In an orthonormal TT frame, with $c=1$, $R^{(1)}_{0i0j}=-\ddot h^{\rm TT}_{ij}/2$. Relative geodesic acceleration measures its contraction with a known separation. For long optical paths the full light-path response, its boundary motion and clock must be calibrated. A filter of curvature and a filter of strain generally differ by a frequency-dependent factor. Matching the complex mode on the occupied band requires incorporating this factor and the apparatus transfer. [Koop and Finn, physical response of light-time detectors](https://doi.org/10.1103/PhysRevD.90.062002)

A real linear filter yields a Hermitian quadrature of the modes in its support. Assume the same occupied input packet, the same orthogonal vacuum or independently characterized Gaussian noise, and the same calibrated transfer in the two preparations. In that packet every filter has a term $f a+\bar f a^\dagger$. First and unsymmetrized second moments depend only on $\langle a\rangle,\langle a^2\rangle,\langle a^\dagger a\rangle$ and the common commutator. The one-quantum values are $0,0,1$. The four equal coherent preparations $\alpha=(\pm1\pm i)/\sqrt2$ with independent signs give exactly these three values. This includes mean energy $\hbar\omega$ above vacuum in a monochromatic mode, or the common packet-averaged single-quantum energy. Terms from independent orthogonal modes agree. Nonlinear curvature, source-dependent backgrounds and unobserved changes of the wavepacket are outside this statement. Different filter pairs need independent preparations for incompatible observables.

## The first fringe at fixed second moment

Let $s$ be the squared transmission into the normalized receiver mode. At real coupling $r$, a positive coherent input has phase shift $X=2r\sqrt s\operatorname{Im}\alpha$, up to an irrelevant axis sign. Its normalized real fringe is $\mathbb E\cos X$ after dividing by the positive blank fringe. Matching the tidal moments gives $\mathbb E X=0$ and $\mathbb E X^2=v=2sr^2$. The one-quantum normalized fringe is $1-v/2$.

For $0<v<\pi^2$ the sharp classical lower bound is $\cos\sqrt v$. In fact $y\mapsto\cos\sqrt y$ is convex on $[0,\pi^2]$, since $\sin z-z\cos z\ge0$ for $0\le z\le\pi$. Continuing at $-1$ for larger $y$ gives a convex global minorant. Jensen's inequality gives the bound and the four diagonal preparations above attain it with $X=\pm\sqrt v$. Strictly $\cos\sqrt v>1-v/2$ for $v>0$ in this range. At the first raw half-fringe, put $t=sr^2$ and choose $(1-t)B=1/2$ for blank $B=\exp[-(1+2n)r^2/2]$, where $n$ is the added mean thermal occupation of the mode. Then $v=2t<1$. A classical model chosen to match this first fringe must change the relevant second moment or the independent-background model. Agreement of the covariances alone leaves the diagonal coherent preparation available.

## A bounded score from each quadrature sample

Suppose a phase-referenced linear quadrature transducer yields dimensionless $Y=X+Z$ under a positive drive, where $Z$ is independent centered Gaussian with known variance $\sigma^2=(1+2n)r^2$ and $B=e^{-\sigma^2/2}$. The first fringe is $\mathbb E\cos Y$. Filtering and scaling the same shot also permits recording its squared value. Unbounded heavy tails can defeat a sample-based upper bound on an unknown variance. The following alternative uses only bounded functions of that same shot.

Set $b=\sin(\sqrt v)/(2\sqrt v)$, $A=\cos\sqrt v+bv$ and $C=(A+1)/b$. The tangent inequality and the global lower bound $-1$ give $\cos X\ge A-b\min(X^2,C)$. Pick $\sqrt K=\sqrt C+5\sigma$ in this replay and calculate $\epsilon=\mathbb E[((\sqrt C+Z)^2-K)_+]$ from the calibrated blank. The distribution of $|x+Z|$ increases stochastically with $|x|$. For $|x|\le\sqrt C$ this bounds the clipping loss by $\epsilon$. For $|x|\ge\sqrt C$ the clipped second moment itself is at least its value at $\sqrt C$. Hence, uniformly,

$$\mathbb E[\min(Y^2,K)\mid X=x]\ge \sigma^2+\min(x^2,C)-\epsilon.$$

Every positive drive on this blank therefore satisfies $\mathbb E S\ge0$ for the directly observable score

$$S(Y)=\frac{\cos Y}{B}+b[\min(Y^2,K)-\sigma^2+\epsilon]-A.$$

For the one quantum, $\mathbb E Y^2=\sigma^2+v$ and $\mathbb E\cos Y/B=1-t$. Thus $\mathbb E S\le-g$, where $g=\cos\sqrt v-(1-t)-b\epsilon$. This operational test permits arbitrary positive source intensity distributions. For $g>0$, rejecting when the sample mean is below $-g/2$ gives both errors at most $\delta$ with $N\ge 2(2/B+bK)^2\log(1/\delta)/g^2$ independent trials. This conservative bound assumes known blank and gain; their measured uncertainties must be propagated into the score and decision threshold.

| Transmission $s$ | Thermal blank $n$ | Exact normalized fringe gap at equal covariance | Mean score, one quantum | Mean score, four-phase control |
|---:|---:|---:|---:|---:|
| 0.5 | 0 | 0.01618627 | −0.01618603 | $2.37\times10^{-7}$ |
| 0.1 | 0 | 0.00216255 | −0.00216213 | $4.17\times10^{-7}$ |
| 0.5 | 0.2 | 0.01194720 | −0.01194692 | $2.80\times10^{-7}$ |

The [replay](tt_tidal_moments.py) integrates the full one-quantum quadrature density and the two Gaussian components on the observed axis, including both clipping tails. At $s=1/2,n=0$ its design needs 8,508,588 trials for 5% error in either direction. A calibrated quadrature measurement permits both statistics on the same shot because they are functions of one record. A binary Ramsey port alone gives the fringe mean; it does not furnish that quadrature sample. Relating two distinct transducers requires a common complex filter and transfer calibration. Spatial mode collection, instrumental imprecision and backaction are real requirements. [Two-station angular acceptance](tt-two-stations.md)
