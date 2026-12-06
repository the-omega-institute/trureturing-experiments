# Can interference in a common support preserve the quadrupole branches?

Consider two identical 18.74 kHz quadrupoles at least 0.2 m apart on their common normal. For the bulk elastic support specified below, arbitrary coherent drive amplitudes leave a material-to-gravitational emission ratio at least **0.2587 times** the single-emitter ratio throughout the 1% band. A single guided output can have an exact cancellation. Opening a second propagation direction or an independent loss port changes the result. The emission ratio enters the three-branch visibility through the mean occupation of omitted modes. [Mechanical path record](https://github.com/the-omega-institute/trureturing-experiments/pull/1386) · [Experimental question](https://github.com/the-omega-institute/trureturing-experiments/issues/1389)

## Whole-space elastic and gravitational radiation

Use two translated copies of the same trace-free tensor $e=\operatorname{diag}(1,-1,0)/\sqrt2$, separated by $D$ along $z$. In a homogeneous isotropic unbounded elastic solid each contact transmits the force density $-d u(t)e_{ij}\partial_j f_a(\mathbf x)$, where $u$ is the mechanical coordinate, $d$ is the dipole moment per unit displacement and $f_a$ is a spherically symmetric normalized contact profile. The rate for one contact includes its on-shell form factor. The two source gravitational quadrupoles have the same tensor and specified single-source rate $\gamma_g$. These are weak, linear response channels with independently calibrated couplings. Boundary reflections, extra moving parts and a substrate that contributes appreciably to the measured total gravitational quadrupole require their actual kernels. [Far-field radiation from elastic moment tensors](https://academic.oup.com/gji/article/179/1/444/740692) · [Radiative gravitational overlap](tt-retarded-tidal.md)

For $\mathbf n$ a propagation direction and $\mu=n_z$, the force acts along $e\mathbf n$. The compressional power is proportional to $(\mathbf n^Te\mathbf n)^2$, the shear power to $|e\mathbf n|^2-(\mathbf n^Te\mathbf n)^2$. Projecting the independent gravitational response on the two transverse-traceless polarizations gives the third weight. The azimuthal averages are

$$w_L=(1-\mu^2)^2/4,\qquad w_T=(1-\mu^4)/4,\qquad w_g=2\mu^2+(1-\mu^2)^2/4.$$

Write $A_a(x)=\int_{-1}^1w_a(\mu)\cos(x\mu)d\mu/\int_{-1}^1w_a(\mu)d\mu$. At frequency $\omega$, with $x_a=\omega D/v_a$ and $v_g=c$, the energy-decay matrix in each channel has diagonals $\gamma_a$ and off-diagonals $\gamma_a A_a$. For a complex drive vector $b$, its occupation emission rate is the corresponding quadratic form in rotating-amplitude units. The symmetric and antisymmetric combinations give eigenvalues $\gamma_a(1\pm A_a)$.

Both elastic weights vanish at the endpoints and have total variation $1/2$. Integration by parts bounds $|A_L|\le15/(8x_L)$ and $|A_T|\le5/(4x_T)$. For $v_L=6000$ m/s, $v_T=3000$ m/s, $D\ge0.2$ m and $\omega\ge0.99\times2\pi\times18740$ per second, these are at most 0.482546 and 0.160849 respectively. The gravitational matrix has largest eigenvalue at most $2\gamma_g$. Thus for every drive producing gravitational radiation,

$$\frac{N_m(\omega)}{N_g(\omega)}
    \ge 0.258727\,\frac{\gamma_L(\omega)+\gamma_T(\omega)}{\gamma_g(\omega)}.$$

Here $N_a(\omega)$ denotes the spectral occupation density. The integrated bound uses the infimum of the single-source rate ratio over the occupied band or its integral weighted by the gravitational output. It permits frequency-dependent complex drive weights. A pulse with significant out-of-band response needs that part of the spectrum as well.

For point contacts, the far-field displacement amplitude contains $\omega d u/(4\pi\rho v_a^3 D_{\rm obs})$ times the appropriate projection. Multiplying its squared peak by $\rho v_a\omega^2/2$ and integrating over solid angle gives the radiated power. Dividing by $m\omega^2u_{\rm peak}^2/2$ gives $\gamma_L=\omega^2 d^2/(30\pi\rho m v_L^5)$ and $\gamma_T=\omega^2 d^2/(20\pi\rho m v_T^5)$. Their ratio $\gamma_T/\gamma_L=48$ sharpens the band-wide lower bound to **0.416293** times the one-contact ratio. For density 3000 kg/m³ and modal mass 1000 kg the single-contact damping is $3.090\times10^{-16}(d/\mathrm{N})^2$ per second. This contact law is a model input. A ring-down measurement of the actual contact or a calibrated radiation response fixes its strength.

At the central frequency, the two calibrated combinations give the following ratios divided by the one-source ratio. The minimum across the two columns is the optimum over all complex drives at each separation. Near the source the antisymmetric drive also cancels the gravitational far field, which accounts for its large ratios.

| Separation | Symmetric | Antisymmetric |
|---:|---:|---:|
| 0.2 m | 0.517355 | $5.9731\times10^8$ |
| 0.5 m | 0.496309 | $9.9736\times10^7$ |
| 1.0 m | 0.500072 | $2.4748\times10^7$ |
| 2.0 m | 0.500395 | $6.1830\times10^6$ |

## What changes in a guided support

An ideal one-output support with a fixed coupling row proportional to $(1,-1)$ admits a symmetric drive with zero emission into that channel. If the gravitational response remains approximately proportional to $(1,1)$, the drive still radiates. The cancellation requires the complete inaccessible coupling to have this null space. For material rate $\gamma_m$ per individual contact, a relative complex mismatch $\delta$ leaves the normalized symmetric drive with rate $\gamma_m|\delta|^2/2$. With gravitational rate $2\gamma_g$, collecting all the gravitational radiation, $N_g=1$ and target branch visibility $e^{-1}$, that error alone must satisfy $|\delta|\le\sqrt{8\gamma_g/(3\gamma_m)}$. At the illustrative $Q_m=10^9$ and $\gamma_g=2.11914\times10^{-32}$ per second, this gives $2.19\times10^{-14}$. Independent loss channels add their own positive contributions. A stationary common output with known frequency-dependent coupling permits matching the complex drive at each frequency.

A reciprocal one-dimensional support generally has two outputs, with relative propagation phases $e^{\pm i\omega D/v}$. For equal contacts the symmetric rate is $\gamma_m(1+\cos(\omega D/v))$. Take $D/v=3\pi/\omega_0$ so it vanishes at the carrier. At $v=3000$ m/s this gives $D=0.240128$ m. With Gaussian occupation spectrum proportional to $e^{-T^2(\omega-\omega_0)^2}$, the averaged ratio divided by $\gamma_m/\gamma_g$ is

$$\frac{1-e^{-(D/v)^2/(4T^2)}}{2}.$$

This expression uses frequency-independent single-contact rates across the occupied narrow band and the compact-source gravitational rate $2\gamma_g$. It is exact for the Gaussian detuning model, with exponentially small negative-frequency weight when $\omega_0T=600$. The coefficient is $3.08416\times10^{-5}$ for that pulse. At fixed emitted occupation, the idealized pulse would need $T\ge81.9$ years to meet the same $e^{-1}$ target with the illustrative damping rates. Phase and frequency stability over that interval are additional physical requirements. The angular continuum bound, the exactly rank-one output and the two-direction waveguide describe different supports and can be distinguished by independently measuring the complex radiation matrix across frequency.

Run `python3 experiments/quantum-geometry/interior-clock-mass/tt_shared_support.py` from the repository root. The replay projects the vector waves directly, integrates the two radiation eigenmodes at two quadrature resolutions and compares the finite-band waveguide cancellation with its Gaussian integral.
