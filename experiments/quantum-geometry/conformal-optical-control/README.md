# Equal optical arrivals and unequal massive-particle transit times

Consider a transparent, static spherical star. Fix a synchronized array of exterior clocks, a central clock, and the exterior ADM mass. Two matter distributions below give identical arrival times and endpoint angles for every connecting light ray. A massive particle of the same locally measured launch energy traverses the second star more slowly. This gives a limit on inferring the interior source from clock redshifts and light-ray data alone. The experiment uses established conformal invariance of null geodesics and the energy-dependent Jacobi metric for massive particles. [Lorentzian scattering rigidity](https://arxiv.org/abs/2212.13213) · [The Jacobi metric for timelike geodesics](https://arxiv.org/abs/1508.06755)

## Explicit sources

Set $G=c=M=1$. Write the background line element as $-N^2dt^2+A^2dr^2+r^2 d\Omega^2$. Inside $R=8$ use the Einstein cluster with $m(r)=r^3/512$, $f=1-2m/r$, $A=f^{-1/2}$ and $N=f(R)^{3/4}f^{-1/4}$. Its density satisfies $8\pi\rho=6/512$. The radial pressure vanishes and $p_t/\rho=r^2/(1024f)\le1/12$. These follow from $m'=4\pi r^2\rho$, $N'/N=m/(r^2f)$ and radial stress conservation. At the surface the enclosed mass, induced metric and extrinsic curvature match the Schwarzschild exterior.

Form the second metric $g'=e^{2\phi}g$ with $\phi=10^{-4}u$. For $2\le r\le6$, put $x=(r-2)/4$ and $u=64x^3(1-x)^3$. Extend $u$ by zero. The two vanishing endpoint derivatives make this a $C^2$ bump with continuous stress corrections. In the deformed annulus the areal radius is $e^\phi r$. The time coordinate, static clocks and areal radii agree near the center and in the exterior. Set $T'=G[g']/(8\pi)$. This realizes another anisotropic material in Einstein gravity under the dominant energy condition (DEC). An equation of state, transparent matter with a specific microphysics, stability and preparation would require additional input. [Type-I stress and DEC](https://doi.org/10.1093/ptep/ptaa009)

The following finite estimate checks DEC at every radius. In the original orthonormal frame write $H_i=(\nabla^2\phi)_{ii}$ and $Q=(\partial_r\phi/A)^2$. The changes in the scaled densities $8\pi e^{2\phi}(\rho',p_r',p_t')$ relative to $8\pi(\rho,p_r,p_t)$ are

$$(-2H_r-4H_\theta-Q,\;-2H_t+4H_\theta+3Q,\;-2H_t+2H_r+2H_\theta+Q).$$

They follow by inserting the bump into the conformal transformation of the Einstein tensor. With $t=1-2x$, the derivatives of $u$ are $3t(1-t^2)^2$ and $-3(1-t^2)(1-5t^2)/2$. Their absolute maxima are $48/(25\sqrt5)<1$ and $3/2$. On the annulus, $f\le1$, $|N'/N|\le1/48$, $|A'/A|\le1/32$ and $1/r\le1/2$. For $\epsilon=10^{-4}$ these yield $|H_t|\le\epsilon/48$, $|H_r|\le(3/2+1/32)\epsilon$, $|H_\theta|\le\epsilon/2$ and $Q\le\epsilon^2$. Subtracting the largest pressure error and density error from $(6/512)(11/12)$ gives

$$8\pi e^{2\phi}\big(\rho'-\max(|p_r'|,|p_t'|)\big)\ge11790601/1200000000>0.$$

The stress outside the support coincides with the background, including zero stress in the exterior vacuum.

## Two readouts

For any static metric $-N^2dt^2+h$, the optical spatial metric is $h/N^2$. Multiplying the spacetime metric by $e^{2\phi}$ cancels this factor in the optical metric. Thus every connecting null trajectory, at any launch angle, has the same coordinate travel time and boundary direction. The recording clocks also have the same lapse at the common endpoints. This statement uses geometrical optics with negligible probe backreaction and calibrated propagation through transparent matter.

Send a radial test particle from one side at $D=10$ through the regular center to the opposite side at $D$. Fix the same conserved energy per unit rest energy, $E=N(D)\gamma_D=2$, with $\gamma_D$ measured in the static emitter frame. Along this transit $E>e^\phi N$. The full coordinate time and the reduced radial action per unit mass, with a common absolutely normalized Killing time, are

$$T_\phi=2\int_0^D\frac{A}{N}\frac{dr}{\sqrt{1-e^{2\phi}N^2/E^2}},\qquad
W_\phi=2\int_0^D\frac{A}{N}\sqrt{E^2-e^{2\phi}N^2}\,dr.$$

Therefore $T_\phi>T_0$ and $W_\phi<W_0$ because the bump is positive on an interval. A synchronized exterior clock records $N(D)(T_\phi-T_0)$. The action obeys $\partial_E(W_\phi-W_0)=T_\phi-T_0$. Interpreting the action difference as a phase requires a coherent massive probe, calibrated source/detector phases and a semiclassical fixed-energy approximation. A narrow-band wave packet then has the corresponding group delay. The purely gravitational prediction assumes negligible nongravitational forces during transit.

From the repository root, run

```sh
python3 experiments/quantum-geometry/conformal-optical-control/replay.py
```

The program uses exact rational arithmetic for the energy bound. For the finite perturbation it finds an exterior proper time difference of $9.1304931146\times10^{-5}\,GM/c^3$ and a reduced-action difference per unit mass of $-1.69876040357\times10^{-4}\,GM/c$. It compares 256 and 512 Simpson panels and checks the action derivative against the coordinate-time difference. These are predictions of the two explicit metrics. [Chapter 39 redshift attribution study](https://github.com/the-omega-institute/trureturing-experiments/issues/1009)
