# A four-packet test of a local quantum model for distant shell crossings

Two orthogonal inputs of the same total ADM mass scatter into two monitored outgoing modes and a measured complement. A model motivated by the large-radius crossing of two spherical null shells predicts an interference phase of 2.21583 rad for the packets below. It also predicts absolute accepted probabilities of 0.32217 and 0.72581 for the two inputs. An order-one change to the model phase shifts all three predictions while preserving its leading classical action. These numbers are synthetic predictions for a specified quantum operator. [Inclusive shell-scattering protocol](null-shell-scattering.md) A [shell-subdivision test](shell-layer-composition.md) compares the phases of one encounter and two.

## Which part follows from general relativity?

Use geometrized masses, scaled by one common mass, and let $h$ denote Planck's constant in the corresponding action units. In four-dimensional asymptotically flat spacetime with a regular centre, fix the exterior mass $H$ and the intermediate masses $0<d,u<H$ before and after an ordinary crossing. For $s=d+u-H>0$ the radius is $R=2du/s>2H$. At fixed $H$, up to functions of $d$ alone and $u$ alone, the classical generating function is

$$
F(d,u)=2du+2(H^2-d^2-u^2)\log s,\qquad F_{du}=-4du/s^2 .
$$

Fix interior $d_0,u_0$ with $d_0+u_0=H$. Reflect the input coordinate, $d=d_0-\varepsilon x$, and write $u=u_0+\varepsilon y$ and $t=y-x$. Here $t$ is a rescaled mass difference. With $x,y$ bounded and $t$ in a compact subset of $(0,\infty)$, $R$ diverges as $1/\varepsilon$. The entire coefficient of $\log\varepsilon$ separates into input and output phases. After these and smooth one-variable terms are removed the action is $C\log t+O(\varepsilon)$, $C=4d_0u_0$. Its transformed mixed derivative is exactly $4du/t^2$. The rescaled Van Vleck half-density tends to $\sqrt C/t$. The geometric statement follows at fixed $h$ on these compact sets. A simultaneous semiclassical limit requires control of the action remainder divided by $h$ and of the quantum kernel and its tails. The calculation supplies no uniform remainder at $t=0$. [Kouletsis–Hájíček, Eq. (72)](https://arxiv.org/pdf/gr-qc/0112062#page=16)

For the convention $e^{+iF/h}$ the stationary relation is $p_{\rm out}=F_y=-F_x=p_{\rm in}=C/t$ **in the limiting variables after rephasing**. In the original chart the two mass-conjugate momenta have scales $-C/(\varepsilon t)$ and $+C/(\varepsilon t)$. Positive Fourier frequency $\xi=p/h$ therefore selects one orientation of relative launch and arrival times. An experimental port would need an asymptotic clock reference, a mass calibration and a controlled spectral phase ramp with a known sign. A reversed ramp supplies a sign control. Positive shell mass alone cannot select this subspace. The exact exterior-shell canonical theory leaves the quantization, including the choice of time, open. [Exact classical shifts and discussion, pp. 17–18](https://arxiv.org/pdf/2309.09905#page=18)

## A quantum assumption with an exact normalization

Put $\gamma=C/h>0$ and adopt the homogeneous, one-sided distribution $k_\gamma=t_+^{i\gamma-1}=(d/dt)t_+^{i\gamma}/(i\gamma)$. The derivative fixes the prescription at zero. An added delta function would break its exact homogeneity at this nonzero $\gamma$. Knowledge of the classical action on $t>0$ alone permits other boundary prescriptions. With $\widehat k(\xi)=\int e^{-i\xi t}k(t)\,dt$, the ordinary Laplace integral for positive real part of the exponent gives the following boundary value by analytic continuation for $\xi\ne0$.

$$
\widehat k_\gamma(\xi)=\Gamma(i\gamma)|\xi|^{-i\gamma}
e^{(\pi\gamma/2)\operatorname{sgn}\xi}.
$$

The two multiplier magnitudes have ratio $e^{\pi\gamma}$. Choosing exact unitarity on $L^2(\xi>0,d\xi)$ gives $U_\gamma(\xi)=(\xi/\xi_*)^{-i\gamma}$ up to an overall phase for a chosen reference $\xi_*>0$. The corresponding one-sided kernel normalization has modulus $\sqrt{\gamma(1-e^{-2\pi\gamma})/(2\pi)}$ by the gamma reflection formula. The leading Van Vleck coefficient is $\sqrt{\gamma/(2\pi)}$. A single scalar cannot set both frequency magnitudes to one. Neither this continuation nor the exact model normalization follows from the exterior classical action. These Fourier identities are classical results on homogeneous distributions. [Gel'fand–Shilov, vol. 1, chapter II](https://ikfia.ysn.ru/wp-content/uploads/2018/01/GelfandShilov_v1_1959ru.pdf#page=113)

## Orthogonal ports, absolute counts and a phase control

A positive-frequency sign test can use narrow carriers with two calibrated values of $\xi$. The predicted shift of the envelope centre is $-\partial_\xi\arg U_\gamma=\gamma/\xi$ in the reflected coordinates. Independent launch-delay and detector-clock scans would be required to identify this direction on the shells. A choice of Fourier convention by itself supplies no reading.

Use $\xi_*=1$, positive band $[1,5]$, width $L=4$, lattice spacing $D=2\pi/L$, and normalized packet amplitudes $\widehat\psi_j(\xi)=L^{-1/2}\mathbf1_{[1,5]}e^{-ijD\xi}$. Integration over one band proves $\langle\psi_j|\psi_k\rangle=\delta_{jk}$. The integers label an orthonormal basis of the band. Prepare inputs $j=0,1$. Measure the outgoing modes $k=2,3$ coherently and group all remaining modes as the complement. Their coordinate centres satisfy $t>0$ at all four corners. Their sinc tails extend to both signs and beyond every bounded chart. Applying the multiplier over this full band and using these extended modes are assumptions of the tangent model. Mapping them to finite physical mass packets would require measured preparation and detection errors, including those tails.

$$
A_{kj}=\frac{1}{4}\int_1^5 \exp[i(k-j)D\xi-i\gamma\log\xi]\,d\xi .
$$

Use $d_0=0.4$, $u_0=0.6$, $H=1$, $h=0.16$, giving $\gamma=6$. For the comparison, multiply by $\exp[-i\beta\log(\xi/\xi_*)]$ with $\beta=1/2$. Its order-one phase is a subleading freedom when $\gamma=C/h$ grows. Both operators are exactly unitary and share the same leading classical action. At $\gamma=6$ the extra phase is numerically resolved. The table gives unconditional probabilities for each individual input.

| Exponent | Input | Exit 2 | Exit 3 | Every other exit |
|---|---:|---:|---:|---:|
| 6 | 0 | 0.235501 | 0.086666 | 0.677833 |
| 6 | 1 | 0.490305 | 0.235501 | 0.274194 |
| 6.5 | 0 | 0.347486 | 0.116901 | 0.535614 |
| 6.5 | 1 | 0.370045 | 0.347486 | 0.282469 |

For input 0, exit 2 separates these specified models by 0.111985 in unconditional probability. A combined absolute error bound below 0.05599 per model yields disjoint intervals. Larger uncertainties in the physical preparation or coupling would enter this same comparison.

With $z_k=\overline{A_{k0}}A_{k1}$, the phase $\arg(z_3\bar z_2)$ is 2.215828 or 2.443552 rad. The margins $\epsilon_0\epsilon_1-|z_2+z_3|^2$ are 0.108354 and 0.092824, respectively. The four output probabilities at input phases $0,\pi/2,\pi,3\pi/2$ recover each complex fringe. Coordinate-centre evaluation would instead give $\gamma\log(4/3)=1.72609$ rad for the first model. Coherent integration across these finite packets is measurable. [Two-exit inequality and phase convention](null-shell-scattering.md)

Run the [standard-library replay](far_crossing_packets.py) with `python3 experiments/quantum-geometry/interior-clock-mass/far_crossing_packets.py`. It uses the prior experiment's exact classical action and readout. A 4096-panel Simpson integral computes the finite-band amplitudes. An independent 512-point unitary Fourier grid measures each superposed input at every exit, including the complement. It reproduces the complex fringes and each missing probability to within $6\times10^{-5}$. The two-arm model supplies a target for a calibrated transfer measurement. Deriving such a transfer with error bounds from a four-dimensional quantum theory at fixed $H$, or observing it in a shell experiment, remains open in the sources checked. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1285)
