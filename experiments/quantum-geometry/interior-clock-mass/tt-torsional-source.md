# Absolute strength of a finite torsional current source

A 0.302 kg cylinder twisting in opposite directions on two paths produces a magnetic quadrupole record of about $10^{-21}$ at an assumed peak engineering shear strain of $10^{-3}$. The record is the squared distance $N_\Delta=\|\alpha_+-\alpha_-\|^2$ of the outgoing coherent gravitational fields under the specified weak-field vacuum coupling. Its associated visibility factor is $\exp(-N_\Delta/2)$. Matching the branches to $\pm$ the single-source amplitude multiplies the single-source number by four. The [current-source response](tt-current-quadrupole.md) predicts a phase per unit record for a specified geometry. A torsional cylinder supplies an absolute source scale. Its axial tensor orientation and pulse have their own mutual transfer function.

## A bound for arbitrary profiles in a specified frequency band

Use a common inertial frame. At each time the nonrelativistic material on each path has nonnegative density, total mass at most $M$, and support inside the same ball of radius $a$. Write $E_b=\int\rho_b|v_b|^2/2$ for the kinetic energy on path $b$. The leading current quadrupole is $J_{ij}=\int \rho x_{\langle i}(\boldsymbol x\times\boldsymbol v)_{j\rangle}\,d^3x$. Because $\boldsymbol x$ is orthogonal to $\boldsymbol x\times\boldsymbol v$, the symmetric trace-free product has squared Frobenius norm $|\boldsymbol x|^2|\boldsymbol x\times\boldsymbol v|^2/2$. Cauchy–Schwarz gives $\|J_b\|^2\le Ma^4 E_b$ and $\|\Delta J\|^2\le 4Ma^4(E_++E_-)/2$.

Set $A=16G/(45c^7)$. The leading current-quadrupole power is $A\|J^{(3)}\|^2$. For real moments and $\widehat J(\nu)=\int J(t)e^{-i\nu t}\,dt$, divide the positive-frequency energy by $\hbar\nu$. For any measured band with angular upper edge $\nu_h$, Parseval gives
$$
N_{\Delta,\rm band}=\frac{A}{\pi\hbar}\int_{\rm band}\nu^5\|\widehat{\Delta J}(\nu)\|^2\,d\nu
\ \le\ \frac{4A}{\hbar}\nu_h^5Ma^4\int_I\frac{E_++E_-}{2}\,dt .
$$
Here the branch currents agree outside the time interval $I$; the size and energy inputs must cover every constituent whose branch-dependent current is included. The bound applies to the leading magnetic quadrupole contribution throughout the long-wavelength band. Electric multipoles, relativistic sources, and the conservative near field have separate dynamics. A sharply localized time dependence can have radiation above the chosen band. [Multipole normalization and source moments, Thorne (1980)](https://doi.org/10.1103/RevModPhys.52.299)

## A finite stress distribution with a known moment

Take a circular cylinder of radius $R$, length $L$, density $\rho$, and transverse sound speed $c_t$. Its axis is $-L/2\le z\le L/2$. A twist $q(t)\sin(hz)$ with $h=\pi/L$ gives azimuthal velocity $r\dot q\sin(hz)$ and free end traction. It has zero net linear and angular momentum. The effective moment of inertia is $I_{\rm eff}=MR^2/4$, and $J=B\dot q\,\mathrm{diag}(-1/2,-1/2,1)$ with $B=\rho R^4L^2/\pi$, from the integral of $zr^2\sin(hz)$. Thus $\kappa^2=3B^2/2$. At natural frequency $\omega=hc_t$, the ratio of mean radiated power to stored mechanical energy is $\Gamma_J=A\kappa^2\omega^6/I_{\rm eff}$. For any harmonic linear mechanical mode with energy $\int\rho|v_\omega|^2/2$ the same norm estimate gives $\Gamma_J\le AMa^4\omega^6/2$.

An independent calculation uses a symmetric stress perturbation with momentum density $p_\phi=\rho r\dot q\sin(hz)$ and momentum flux $T^{z\phi}=T^{\phi z}=\rho r\ddot q\cos(hz)/h$ in the local orthonormal cylindrical basis. These obey $\partial_t p_\phi+\partial_z T^{z\phi}=0$, have zero traction on the surface, and leave the energy density and trace unchanged to linear order. For a free oscillation the stress is the elastic shear momentum flux. For an envelope it includes the modeled distributed drive stress. Additional currents in a physical actuator or its supports would require their own budget.

At the carrier, for direction cosine $u$ to the axis, the Fourier cross-polarization contraction has magnitude $2\rho c_t^2(\pi R^4/2)(\omega/c)|q_0|(1-u^2)|F|$ for a single harmonic of peak angle $q_0$. The plus contraction vanishes. Direct radial and axial transforms give
$$
F=\frac{8J_2(v)}{v^2}\frac{\cos(\pi w/2)}{1-w^2},\quad
v=\nu R\sqrt{1-u^2}/c,\qquad w=\nu u/(hc).
$$
Use removable limits at the zeros of the denominators. The first factor is the normalized Fourier transform of the positive disk weight $R^2-r^2$ (integrate the transverse derivative by parts). The second is the normalized transform of $\cos(hz)$ on the rod. Their product is an average of $\cos(\boldsymbol k\cdot \boldsymbol x)$ over a symmetric positive weight. Thus $|F|\le1$ at all frequencies and $F\ge1-(\nu a/c)^2/2$. The angular integral of $G\omega^2|e_\times:\widehat T|^2/(8\pi c^5)$ for a harmonic stress amplitude reproduces the moment power to a factor $0.999999999985$ at the carrier. The same form factor multiplies each Fourier component of the prescribed momentum flux. The full finite-source power is bounded above by its leading magnetic result even outside the narrow comparison band, for this linear stress model.

## Sixty-four cycles with smooth switching

Use $R=0.020$ m, $\rho=3000$ kg/m³, $c_t=3000$ m/s, $f=18740$ Hz, $L=c_t/(2f)$, and $T=64/f$. Set $q=q_0\cos^8(\pi t/T)\cos(2\pi f t)$ for $|t|\le T/2$, zero elsewhere. Choose $q_0\pi R/L=10^{-3}$ for the single-branch strain. The speed is bounded by 3.19 m/s. The model assumes linear strain response and branch-independent resting density. It does not specify the preparation of a coherent superposition of these motions.

Define $m_{2j}=\int |q^{(j)}|^2dt$, computed exactly as a finite harmonic sum up to rounding. The all-frequency leading record is $4A\kappa^2m_7/\hbar$, where $m_7$ is the seventh absolute angular-frequency moment of $|\widehat q|^2$ with Parseval normalization. Log convexity of the positive moments gives $m_6\sqrt{m_6/m_4}\le m_7\le\sqrt{m_6m_8}$. The zero extension preserves the derivatives used here. A separate continuum Fourier integral uses the sinc transform of each finite-window harmonic.

| Quantity | Value |
|---|---:|
| Pulse duration | 3.415155 ms |
| Enclosing radius and mass | 0.0447405 m, 0.301754 kg |
| Single-mode energy damping rate | $1.38412\times10^{-47}$ s$^{-1}$ |
| Carrier energy scale $I_{\rm eff}\omega^2 q_0^2/2$ | 0.339473 J |
| Per-branch kinetic energy averaged over the window | 0.0333416 J |
| Leading record over all frequencies, moment bounds (outward displayed) | $[1.02029,1.02083]\times10^{-21}$ |
| Leading record within $f(1\pm0.01)$ | $4.66627\times10^{-22}$ |
| Arbitrary-profile band ceiling at the same size, mass and kinetic budget | $1.35444\times10^{-20}$ |

The finite-stress correction to the in-band number is bounded by a relative $[1.01\,\omega a/c]^2<3.2\times10^{-10}$. Achieving $N_{\Delta,\rm band}=0.2$ at this mass, radius, and duration requires at least $4.92\times10^{17}$ J in time-averaged **per-branch** kinetic energy, even allowing redistribution of the current. For the specific cylinder, scaling the pulse to $N_{\Delta,\mathrm{all}}=0.2$ would require a carrier energy scale above $6.65\times10^{19}$ J. The cylinder rest energy is $2.71\times10^{16}$ J. These comparisons rule out the proposed working point within the slow-motion model; a physical apparatus cannot be inferred by extrapolating linear elasticity past that regime. The dimensionless 0.2 is a comparison target. Converting a smaller record to a measurable joint phase or a statistical sensitivity requires a geometry, a noise model and a readout.

Run [the numerical replay](tt_torsional_source.py) with NumPy and SciPy. It integrates the three-dimensional current, checks conservation of total momenta, calculates the carrier flux directly from the finite shear stress, and compares positive-frequency quadrature with time-domain moment bounds.
