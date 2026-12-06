# Can a lossless shell response agree with the logarithmic phase on a finite band?

The local model at a large ordinary null-shell crossing gives the positive-frequency phase $H_0(\xi)=(\xi/\xi_*)^{-i\gamma}$, $\gamma>0$. The Fourier coordinate $\xi$ is conjugate to a scaled mass difference. Suppose a proposed completion acts by convolution, has impulse support at nonnegative mass difference, and is contractive on the full line. With Fourier kernel $e^{-i\xi t}$ its transfer is bounded analytic in the lower half-plane. This support rule extends the local model in mass coordinates. Its connection to spacetime causality would require an independent argument. [Local shell scattering](https://github.com/the-omega-institute/trureturing-experiments/issues/1285) · [Classical two-shell dynamics](https://arxiv.org/abs/gr-qc/0112062)

## Exact and approximate positive-band data

Suppose the measured port agrees **exactly**, in complex amplitude, with $H_0$ on an open positive interval. The bounded analytic extension of $H_0$ uses $-\pi<\arg z<0$. Boundary uniqueness applied to the difference fixes the transfer in the half-plane. Its modulus on the negative real axis is $e^{-\pi\gamma}$. Additional fixed output ports cannot make this a full-line isometry if their transfers satisfy the same support and boundedness assumptions: every other amplitude in the measured input column must vanish on the positive interval where $|H_0|=1$, hence everywhere. This argument also works for a fixed separable space of ports by taking scalar components. The positive-frequency model itself is unitary. Frequency-dependent sets of open channels and additional transfers that violate the support condition fall outside this test. [Darlington synthesis and the local versus global embedding problem](https://arxiv.org/abs/1701.02210)

**Every finite precision on a compact positive band admits a full-line lossless rational approximation.** Normalize $\xi_*=1$ and take $1\le\xi\le2$ in the replay. Use the midpoint rule with $N$ nodes on the identity
$$
 \ln z=\int_0^1\frac{z-1}{z+(1-z)v}\,dv.
$$
Call the sum $L_N(z)$. Each integrand has nonpositive imaginary part in the lower half-plane, and $L_N$ is real on the real axis off its poles. For positive frequencies in the chosen band the integrand is convex in $v$ with second derivative between zero and two, so $0\le\ln\xi-L_N(\xi)\le1/(12N^2)$. The rational transfer
$$
 H_{N,m}=\left(\frac{1-i\gamma L_N/(2m)}{1+i\gamma L_N/(2m)}\right)^m
$$
is contractive in the lower half-plane and has unit modulus on the whole real axis, up to removable singularities. The error in phase, and hence the complex-amplitude error on the band, is at most $\gamma/(12N^2)+(\gamma\ln2)^3/(12m^2)$ by $0\le t-\arctan t\le t^3/3$. For $\gamma=6$, $N=24$, $m=120$, the certified upper bound is 0.001285 and the largest error in 513 sampled amplitudes is 0.000742. The exact continuation instead has negative-frequency modulus $6.51\times10^{-9}$. Finite-precision positive-band data alone cannot distinguish the two classes without a further resource constraint.

## Three measurements can count resonances if their location is calibrated

Consider a scalar lossless rational transfer with a constant direct phase, no propagation delay, and poles $-t_j+ip_j$ with $p_j>0$. Count pole multiplicities. Let $x=\ln(\xi/\xi_*)$ and $G(x)=-d\arg H/dx$. Narrow-packet displacements measure $G/\xi$; the readout must account for packet width and reference phase. Set $\xi_*=1$. Each factor $(\xi+t_j+ip_j)/(\xi+t_j-ip_j)$ contributes
$$
 g_j=\frac{2p_j e^x}{(e^x+t_j)^2+p_j^2},\qquad
 g_j''=g_j-3(t_j/p_j)g_j^2-2g_j^3 .
$$
For independently constrained $t_j\ge0$, summing and applying convexity of the cube gives $G''\le G-2G^3/n^2\le G$. Suppose $G$ reads $6\pm0.001$ at each of $\xi=4/5,1,5/4$. Set $h=\ln(5/4)$. On $[-h,h]$ compare $G$ with $5.999\cosh(x)/\cosh(h)$. A negative interior minimum of the difference contradicts $G''\le G$; the endpoints are nonnegative. Thus $G\ge L=5.999/\cosh h$. If $n\le8$ then $G''\le-(L^3/32-L)$, since $u-u^3/32$ decreases here. Integrating twice gives
$$
 G(0)-[G(-h)+G(h)]/2\ \ge\ (L^3/32-L)h^2/2>0.01026.
$$
The three readouts allow at most 0.002. **Nine poles are necessary and sufficient for these exact three target readings under the stated restrictions.** For sufficiency take $t=0$ for every pole. Use one width 1 and two copies of each reciprocal pair $p=e^{\pm v}$ for each of $\operatorname{sech} v=5/8\pm\delta$. Symmetry makes the endpoint values equal and the center stays 6. At $\delta=0$ the upper-end response is 6.001226; at 0.06 it is 5.998602. Continuity supplies an exact root. The endpoint formula for each pair is $2s\cosh h/(1+s^2\sinh^2 h)$, $s=\operatorname{sech} v$, so these signs also follow by rational arithmetic.

Relaxing the pole-location calibration changes the prediction. Use just two poles with $(t,p)=e^{\pm v}(\lambda,\sqrt{1-\lambda^2})$, $\cosh v=\sqrt{1-\lambda^2}/3-\lambda$. The center is 6 and the endpoints again agree. At $\lambda=-0.92$ and $-0.85$ the endpoint values straddle 6. This gives two resonances with positive real part that fit all three readings. An uncalibrated factor $e^{-i\tau\xi}$ contributes $\tau\xi$ to $G$ and also invalidates the rational degree bound. Counting the eight records of §39.13 gives no bound on the number or placement of dynamical poles. A source model would have to supply that extra identification.

Run `python3 shell_phase_completion.py` here. The experiment checks the rational approximants against the log phase on positive and negative frequencies and independently reads the nine- and two-pole delays by differentiating the phase of their full product. All readouts are synthetic. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1292)
