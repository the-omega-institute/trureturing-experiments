# Read the radial mode through a center-reflected light echo

An exterior interferometer compares two optical paths. The signal path crosses a transparent spherical shell, reflects at its center, and returns to the emitter. A reference path supplies a calibrated phase. In the weak, linear optical model, four separate measurements on the same prepared ensemble test whether the shell's initial displacement and momentum have a common positive distribution evolving under the calibrated harmonic law. A superposition of two opposite radial displacements with a relative minus sign gives **−0.114398** for a score that must be nonnegative in that classical model. This proposal uses the existing stationary echo and radial well. [Static geometry and timing](../redshift-attribution/README.md) · [Radial Hamiltonian](sudden-ramsey.md)

## Response of a ray crossing a moving shell

Use units with the exterior Schwarzschild mass, light speed and gravitational constant equal to one. Let $f(r)=1-2/r$, $k=\sqrt{f(R)}$, and let the detector remain at $b=8$. Write $r_*=r+2\log(r/2-1)$. For emission at exterior time $t_0$, shell crossings at $t_1,t_2$ and reception at $t_3$, the null equations are
$$
t_1+r_*(R_1)=t_0+r_*(b),\quad
T(t_2)-T(t_1)=R_1+R_2,\quad
t_3-r_*(b)=t_2-r_*(R_2).
$$
Continuity of the shell proper time between the exterior and flat interior gives $dT/dt=\sqrt{f+(1-1/f)\dot R^2}$, using the moving radius in $f$. Linearize about rest at fixed launch time and exterior mass. Write $t_1,t_2$ in the following response for the unperturbed crossing times, $t_2-t_1=2R/k$. The first equation gives $\delta t_1=-\delta R_1/k^2$. Substitution in the interior interval and the last equation gives the detector's proper-time change
$$
\delta\tau=\sqrt{f(b)}\left[(k^{-1}-k^{-2})(\delta R_1+\delta R_2)
  -\frac{1}{k^2 R^2}\int_{t_1}^{t_2}\delta R(t)\,dt\right].
$$
Use $R(k)=2/(1-k^2)$ and a harmonic radius coordinate $x$ with $\delta R=R'(k)x$. The response to either quadrature is $D(\Omega)x((t_1+t_2)/2)$, where
$$
D(\Omega)=2\sqrt{f(b)}R'(k)\left[(k^{-1}-k^{-2})\cos(\Omega R/k)
-\frac{\operatorname{sinc}(\Omega R/k)}{k^3R}\right],\qquad \operatorname{sinc} z=\sin(z)/z .
$$
At zero frequency this is the derivative of the static round-trip time. The replay independently solves both crossing times and integrates the interior time along a prescribed timelike trajectory. Two artificial higher frequencies stress the retardation terms. The physical well-3 rate is $1.05062\times10^{-9}$, with $k=17/28$, $\tau=23.07639$ and $D=-26.12969$. An equilibrium of fixed material has zero first derivative of its ADM energy with displacement, which is consistent with holding the exterior mass fixed at this order.

## Four independently chosen settings

Let $\sigma_x=6.1630\times10^{-7}$ be the ground-state width of the registered well. In separate runs after the same herald, freely evolve the radial state to midpoint phase $\theta$. In the linear optical model the fringe measures the expectation of $e^{i\varpi D x(\theta)}$ for carrier angular frequency $\varpi$ in detector proper time. With $x(\theta)=\sigma_x(a e^{-i\theta}+a^\dagger e^{i\theta})$ this is the displacement characteristic function $\chi(\xi)$ with $\xi=i\varpi D\sigma_xe^{i\theta}$. Any state-independent time-ordering or propagation phase must be determined on an independent calibration before extracting its real part.

Set $d=\sqrt3$. Use $\xi=d,id,(1+i)d,(1-i)d$, reached with midpoint phases $\pi/2,\pi,3\pi/4,\pi/4$. The carrier frequencies in these units are 107556 for the edges and 152107 for the diagonals. For any common classical phase-space draw $z$, its four Fourier amplitudes imply
$$
B=1+\Re\chi(d)+\Re\chi(id)+\tfrac12\Re[\chi(d+id)+\chi(d-id)]\ \ge 0.
$$
Indeed this is the average of $|\sum_j e^{\xi_j\bar z-\bar\xi_j z}|^2/4$ at the four vertices $0,d,id,d+id$. The classical assertion uses the same heralded distribution for all four settings and the same sinusoidal motion. Each individual position distribution can be positive in a violating example.

For the normalized radial state $|A\rangle-|-A\rangle$ with real $A=1/2$ (normalization factor $[2(1-e^{-2A^2})]^{-1/2}$), the program integrates the quadrature probability density against the optical phase. It separately checks the vacuum and the equal incoherent mixture of the two packets. In the quasistatic nonlinear check the phase is $\varpi[\tau(k+x)-\tau(k)]$ with the original full static delay. The resulting scores are 1.49604739 for vacuum, 1.17931151 for the mixture and −0.11439825 for the odd superposition. Motional characteristic functions have been measured with state-dependent displacements of trapped ions. A gravity-sensitive optical echo requires its own transfer calibration. [Trapped-ion measurement](https://doi.org/10.1103/PhysRevLett.125.043602)

## What precision does the geometry test require?

The linear positive-distribution bound applies to the inferred four quadratures. If $|x|\le 8\sigma_x$, Taylor's theorem bounds the static nonlinear phase error by $\varpi\sup|\tau''| (8\sigma_x)^2/2$. Differentiating the static formula gives $\tau'=-4\sqrt{f(b)}(3k+1)/[k^2(1-k)(1+k)^2]$ and $\tau''/\tau'=3/(3k+1)-2/k+1/(1-k)-2/(1+k)$. The absolute derivative bounds on this interval give $\sup|\tau''|<230$ and a maximum phase error below 0.00043. Add twice the independently bounded outside-window probability to each visibility error. This covers the static curvature of the transfer. The four-setting sign survives if the sum of the two edge errors plus half the sum of the two diagonal errors is below 0.114398. This budget includes statistics, losses, conditioning, dynamic nonlinear response and calibration.

An optical realization needs a coherent reference arm, transparent shell, calibrated central reflection, negligible frequency-dependent propagation bias, and pulse duration compatible with both path overlap and angular timing. At $h=10^{-19}$ the larger carrier has energy at infinity $h\varpi\sqrt{f(b)}\simeq1.32\times10^{-14}$ in empty-shell mass units. The interferometer's own gravity, momentum exchange, material scattering and the reflector's mass require bounds. The derivation treats the ray as a probe and promotes its measured first-order phase to a linear coupling to the radial operator. An unknown setting-dependent force or optical response can invalidate the inference. The score tests a nonclassical radial state of the gravitating source through a relational light-travel time. Independent field degrees of freedom and a quantum law for the spacetime metric remain additional physical questions.

Run `python3 experiments/quantum-geometry/interior-clock-mass/radial_echo_phase.py` from the repository root. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1333)

## Gravity dependence and absolute scale

For a transparent shell, fixed center and fixed detector, the flat-spacetime echo is $2b/c$ at every radius. Restoring $m=GM_0/c^2$ in the weak-field, slow-motion static response gives $\partial_R\tau=-4m/(Rc)+O((m/R)^2/c)$ at fixed $R,b$. This gives a gravity-dependent calibration for a transparent shell. A moving material reflector or a radius-dependent refractive delay would require separate optical modeling.

The illustrative dimensionless parameters describe an extremely compact source. With $h=\hbar c/(GM_0^2)=10^{-19}$ its mass is about 68.8 kg and its equilibrium areal radius is $1.62\times10^{-25}$ m. The detector-frame carrier energies in the two settings are approximately 67 and 94 kJ **per quantum**. The echo calculation uses geometrical optics and an ideal reflector at those wavelengths. The model supplies neither such an apparatus nor its material properties.

Simply scaling up all masses and radii at fixed compactness, dimensionless inertia $I$ and radial frequency $\Omega$ does not lower these carrier energies. In seconds the delay per zero-point width is
$$
 \left|D\right|\frac{GM_0}{c^3}\sqrt{\frac{h}{2I\Omega}}
 =\frac{|D|}{\sqrt{2I\Omega}}\sqrt{\frac{\hbar G}{c^5}}
 \simeq 2.75\times 10^{-39}\ {\rm s}.
$$
The required local angular frequency is the specified $|\xi|$ divided by this delay. Changing the mechanical susceptibility or the interaction protocol would require a new calibration. [CODATA constants](https://physics.nist.gov/cuu/Constants/)
