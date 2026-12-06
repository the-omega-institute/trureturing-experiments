# Visibility cost of closing one line in a broadband shell

A clock pulse can return a selected mechanical resonance to its starting orbit and still leave distinct mechanical states in the two clock branches. The residual displacement suppresses the single-clock Ramsey fringe when the mechanical modes are traced out. The following example computes a visibility threshold for a target two-clock phase. All frequencies, couplings and spectra here are model inputs. [Closed-mode phase and force convention](closed-force.md)

## Which modes can close?

Let $s=t/T\in[0,1]$, $\nu=\omega T$, and let $y$ be the real force difference waveform with $|y|\le1$. Its response is $Y(z)=\int_0^1 y(s)e^{izs}\,ds$. This is entire by differentiation under the integral on compact subsets of the complex plane. Closing both conditional quadratures of every coupled positive-frequency mode requires $Y$ to vanish at every such frequency. If they have a finite accumulation point, the identity theorem gives $Y\equiv0$, and Fourier uniqueness gives $y=0$ almost everywhere. A discrete set accumulating only at infinity can admit a common return. For example, a constant pulse closes at every positive integer multiple of $2\pi$.

For independent thermal modes initially uncorrelated with the clocks, write the force coupling per unit branch difference as $\hbar y(t/T)(\lambda_k a_k^\dagger+\bar\lambda_k a_k)$ in the Schrödinger picture. The interaction-picture displacement is $-iT\lambda_k Y(\omega_kT)$. A thermal mode of mean occupancy $\bar n_k$ contributes a factor $\exp[-(2\bar n_k+1)|\Delta\alpha_k|^2/2]$ to the fringe magnitude. Thus a Ramsey experiment on one clock with the other clock in a fixed level has normalized visibility

$$
V=e^{-\Gamma},\qquad \Gamma=\tfrac12\int |Y(\nu)|^2\,d\mu(\nu),\qquad
\mu=\sum_k T^2(2\bar n_k+1)|\lambda_k|^2\delta_{\omega_kT}.
$$

Here $\lambda_k$ has units $\mathrm{s}^{-1}$. For a continuous thermal-weighted spectral density $J(\omega)$ per angular frequency, $\sum_k(2\bar n_k+1)|\lambda_k|^2\delta_{\omega_k}$ becomes $J(\omega)d\omega$, so $d\mu=T J(\nu/T)d\nu$. The measure is dimensionless. If its support has a finite accumulation point, a zero integral would force the continuous $Y$ to vanish on that support. Every nonzero pulse therefore has positive loss on a band of positive density, including at vacuum occupancy. This uses a stationary thermal covariance and linear conditional forces. The thermal factor and Fourier filtering follow the independent-boson dephasing calculation. [Viola and Lloyd, *Dynamical suppression of decoherence in two-state quantum systems*](https://doi.org/10.1103/PhysRevA.58.2733)

## A phase target and two Ramsey measurements

Use one design mode at $\omega_0T=2\pi$ with mass-normalized force differences satisfying $T^3 f_A f_B/\hbar=1$. Each clock can select the real four-quarter pulse $(c+d,c-d,c+d,c-d)$, with $|c|+|d|\le1$. Write $r=(c,d)$ and use the two shapes $u=1$ and $v=(+1,-1,+1,-1)$. Their half-period repetition closes the design mode exactly. Its conditional phase is $\phi_0=r_A^\top H r_B$. Reflection about the midpoint makes $u$ even and $v$ odd, so their symmetric oscillator cross term vanishes. Integrating the forced trajectory through the four quarters gives

$$
H=\frac{1}{4\pi^2}\operatorname{diag}(1,1-4/\pi).
$$

As an example of a specified spectator spectrum, take $d\mu=d\nu/\pi$ on $[\pi,3\pi]$, zero elsewhere, for each clock. Define $G_{ij}=\tfrac12\int\operatorname{Re}(\bar Y_iY_j)d\mu$ on the two shapes. After removing the common midpoint phase, $Y_u$ is real and $Y_v$ imaginary, so $G$ too is diagonal. Its entries are strictly positive by the support argument. They are approximately $0.0786983$ and $0.0655551$. For the constant unit pulse the selected line returns exactly, while a single clock retains only $e^{-G_{11}}\simeq0.92432$ of its fringe visibility. For example $|Y_u(\pi)|=2/\pi$.

For a specified design-mode phase magnitude $|\phi_0|\ge\phi_*$, put $L=\|G^{-1/2}HG^{-1/2}\|_2$. Cauchy–Schwarz and the arithmetic–geometric mean inequality give

$$
-\log(V_A V_B)=r_A^\top G r_A+r_B^\top G r_B\ge 2\phi_*/L .
$$

The product combines **two single-clock Ramsey visibilities** measured with the partner held in a fixed level. A joint two-clock coherence can have different loss because the displacements can interfere. The dominant ratio is $|H_{11}|/G_{11}\simeq0.321866$. For $\phi_*=0.01$ rad the sum of log losses must exceed $0.06213$ and the visibility product must be below $0.93976$. Choosing $c_A=c_B=\sqrt{0.01/H_{11}}$ and $d_A=d_B=0$ attains the unrounded infimum. The midpoint quadrature uses 8192 panels. From $|Y|\le1$, $|Y'|\le1/2$, $|Y''|\le1/3$ one gets $|(|Y|^2)''|\le7/6$, giving absolute discretization error below $2.9\times10^{-8}$ per diagonal Gram entry.

Application to a shell requires a calibrated design-mode frequency and force product, single-clock estimates of the thermal displacement spectra over the band, and reference fringe visibilities for dividing out preparation and readout contrast. A calibrated spectral **lower bound** suffices for the inequality. Coherent phase from spectator modes or a direct clock interaction adds to the total measured phase. A total phase alone does not establish the design-mode contribution used here. The quantitative optimization covers the two specified pulse shapes. The exact-closure obstruction covers all bounded finite pulses.

Run `python3 experiments/quantum-geometry/interior-clock-mass/broadband_visibility.py` to replay the closed trajectory, band calculation and attainable two-clock threshold. [Experiment registration](https://github.com/the-omega-institute/trureturing-experiments/issues/1054)
