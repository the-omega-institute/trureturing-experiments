# A quadrupole packet at a distant tidal receiver

Take the conserved quadrupole source with STF orientation $e=\operatorname{diag}(1,-1,0)/\sqrt2$, carrier frequency 18.74 kHz, Gaussian duration $\tau=600/\omega_0$ and spatial width $a=0.1$ m. Place a freely falling receiver on the positive $z$ axis at distance $D$, with its differential tidal axis aligned with $e$. Two calculations use this geometry. The retarded solution predicts the mean curvature driven by a specified history of the source. The normalized free-field mode overlap predicts how much of a specified prepared packet a single calibrated angular and temporal sampler can select. [Conserved source and its radiative norm](https://github.com/the-omega-institute/trureturing-experiments/pull/1374)

## Free packet and arrival filter

Both source and receiver contribute the same two-polarization TT antenna pattern. After averaging over azimuth their product is $w(\mu)=1/4+3\mu^2/2+\mu^4/4$, $\mu=\hat{\mathbf k}\cdot\hat{\mathbf z}$. At frequency $\omega$, translation gives $e^{iy\mu}$ with $y=\omega D/c$. Normalizing by $\int_{-1}^1 w\,d\mu=8/5$ gives the angular overlap

$$ A(y)=\tfrac58\int_{-1}^1 w(\mu)e^{iy\mu}\,d\mu
=j_0(y)-\tfrac{10}{7}j_2(y)+\tfrac1{14}j_4(y). $$

This is the long-wavelength point-antenna angular integral. The arms or test separations must satisfy $\omega L/c\ll1$ over the effective band. A finite arm requires its actual angle-dependent complex transfer. Tidal response contributes additional powers of frequency that a calibrated temporal filter must account for. [Allen and Romano, angular overlap and finite detector separation](https://doi.org/10.1103/PhysRevD.59.102001)

Use the normalized differential **number** spectrum of the prescribed free packet, $p(\omega)\propto \omega^5\exp[-\tau^2(\omega-\omega_0)^2-(\omega a/c)^2]$, $\omega>0$. The negative-carrier lobe is negligible for $\omega_0\tau=600$. Suppose the receiver can select the same spectral envelope and include the known propagation phase for the arrival at $D/c$. Its complex overlap is $\Gamma=\int p(\omega)e^{-iy}A(y)d\omega$. Allowing all normalized complex temporal envelopes of this fixed angular antenna instead gives the upper bound $s_{\rm all}=\int p(\omega)|A(y)|^2d\omega$. Cauchy–Schwarz gives equality with spectral amplitude proportional to $\sqrt{p}\,A$ in the same phase convention as the input. This mathematical optimization grants complete spectral control and access to the entire time history.

| $D$ (km) | $y_0=\omega_0D/c$ | Arrival filter $|\Gamma|^2$ | All-time optimum $s_{\rm all}$ |
|---:|---:|---:|---:|
| 100 | 39.28 | 0.00401576 | 0.00402442 |
| 1,000 | 392.76 | $1.35770\times10^{-6}$ | $7.18535\times10^{-6}$ |
| 4,000 | 1571.05 | $6.31891\times10^{-7}$ | $1.26494\times10^{-6}$ |
| 10,000 | 3927.61 | $1.01288\times10^{-7}$ | $2.02576\times10^{-7}$ |

At 10,000 km the number $1.01288\times10^{-7}$ is the squared overlap for this chosen arrival filter on a normalized point antenna. A detector's calibrated optical or material conversion, arm lengths, orientation, noise and timing enter its own efficiency separately. For example, 4 km arms at this frequency have $\omega L/c\simeq\pi/2$ and require their finite-arm transfer. [Finite-arm two-station comparison](tt-two-stations.md)

## Retarded curvature from the controlled source

Use the weak-field retarded solution in Lorenz gauge outside a point quadrupole $q(t)e_{ij}$. Write $q(t)\propto e^{-i\omega t}$, $k=\omega/c$, $U=e^{ikD}/D$, $x^0=ct$, and define $E=e^{ij}R^{(1)}_{0i0j}$ in the receiver's orthonormal frame. For the convention $R^{(1)}_{0i0j}=(h_{0j,0i}+h_{0i,0j}-h_{00,ij}-h_{ij,00})/2$, inserting the conserved density, momentum and stress gives

$$E=-\frac{Gq}{c^2}\left[k^4 U+2k^2(e^2:\nabla\nabla)U+
\tfrac12(e:\nabla\nabla)^2U\right].$$

For example the trace-reversed perturbation has $\bar h_{00}=2Gq(e:\nabla\nabla)U/c^2$, $\bar h_{0i}=-2iGqk e_{ij}\partial_j U/c^2$ and $\bar h_{ij}=-2Gqk^2 e_{ij}U/c^2$. Trace reversal gives $h_{00}=\bar h_{00}/2$, and the trace term in $h_{ij}$ vanishes in its contraction with $e$. On axis the two derivative contractions are $U'/D$ and $2(U''/D^2-U'/D^3)$, respectively. Thus the real, causal response to a real source is obtained from the positive-frequency transfer and its conjugate,

$$E=-\frac{Gq\omega^4}{c^6D}e^{iy}H(y),\qquad
H(y)=1+\frac{2i}{y}-\frac{3}{y^2}-\frac{3i}{y^3}+\frac{3}{y^4}.$$

Multiplication by $-c^2R^i{}_{0j0}$ maps the separation vector into the relative tidal acceleration. The leading spherical radiation term scales as $D^{-1}$. Even at 100 km the source size is tiny compared with both distance and reduced wavelength, and $kD=39.28\gg1$. The exact local transfer differs from the leading radiation term by $|H-1|=0.05091$ in relative complex amplitude there, and by $0.0005092$ at 10,000 km. A percent-precision complex calibration at 100 km must include the finite-distance terms. The point-source approximation assumes $ka\ll1$ and $D\gg a$; the free-packet spectrum includes the finite Gaussian source form factor. The source and detector operate in linearized gravity. [Physical response to Riemann curvature](https://doi.org/10.1103/PhysRevD.90.062002)

Integrating the angular polynomial by parts yields the exact relation $A(y)=5\,\operatorname{Im}[e^{iy}H(y)]/(2y)$. Consequently the shifted free overlap contains $5[H-e^{-2iy}H^*]/(4iy)$. The two terms come from opposite angular endpoints. When $D/(c\tau)\gg1$, their waveforms concentrate near opposite times, and the prescribed arrival integral suppresses the oscillatory term. The all-time optimum includes both. The retarded Green function of the controlled source has only the outgoing $e^{iy}H$ factor. For a compactly switched local perturbation, local observables outside its future light cone cannot carry information about the switch. The Gaussian model has small temporal and spatial tails and no sharp onset. Backward continuation of a free outgoing packet describes an incoming wave focused before emission. Treating that continuation as a controllable early signal from the source would change the experiment.

A physically available projection with a finite observation window requires a specified window, bandwidth, noise and causal instrument response. The two free-mode endpoint terms alone do not give a universal factor-of-two limit for every causal instrument. The [replay](tt_retarded_tidal.py) tests the angular Bessel expansion against oscillatory quadrature, compares two spectral integration orders, and checks the retarded-transfer identity across the pulse frequencies.
