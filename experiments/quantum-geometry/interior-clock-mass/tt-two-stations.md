# How much of a one-sided gravitational wavepacket do two stations sample?

Use two identical, freely falling, equal-arm Michelsons in parallel $xy$ planes with arms of length $L=4$ km. Their centers are separated along $z$ by $B=L$. For the central angular frequency $\omega_0 L/c=\pi/2$ (18.74 kHz), translation changes the relative station phase by opposite quarter turns for the two normal propagation directions. Coherent combination rejects one of two pre-isolated directions. In free space the same stations receive the other sky directions as well. Even the optimal central-frequency combination places only $0.0001670$ of its squared response in the specified cone. [Single-station mirror symmetry and one-quantum four-fringe test](https://github.com/the-omega-institute/trureturing-experiments/pull/1343)

## A measured directional null for a pair of isolated modes

For $t=\cos\theta$, put $x=\omega L/c$. Use a wave convention in which translation multiplies the complex amplitude by $e^{ixt}$. In the individually certified two-mode model, both incident modes have matched polarizations and mirror-related station couplings, including polarization transport. The station weights $(1,-i)$ give $1-i e^{ixt}$. At $x=\pi/2$, the two normal plane-wave amplitudes are $2$ and $0$. Exchanging the sign of the quadrature selects the other direction.

Over $|\omega/\omega_0-1|\le0.01$ and either mirrored cone of half-angle $0.01$ rad, $\big|x\,|t|-\pi/2\big|\le\Delta=(\pi/2)(1-0.99\cos 0.01)$. At each mirror pair the rejected-to-passed **power** ratio is at most $\tan^2(\Delta/2)=6.23\times10^{-5}$. The same bound holds for integrated response powers of mirror-matched profiles. A complex amplitude integrated against an arbitrarily oscillatory packet can cancel even in the passed port. Certification of a particular temporal, angular and polarization mode requires its complex overlap. A complex relative gain error bounded by $\epsilon$ changes the power-ratio ceiling to $[(2\sin(\Delta/2)+\epsilon)/(2\cos(\Delta/2)-\epsilon)]^2$ for a positive denominator. Relative timing error adds at most $\omega_{\max}|\delta t|$ to the phase budget. These tolerances are design values.

## The complete vacuum response

For an arm with direction cosine $\mu$, integrate the optical phase on its outward and return paths. After dropping a direction-independent phase, the round-trip transfer is $D_x(\mu)=\int_0^1 e^{ix\mu s}\cos[x(1-s)]\,ds$. Define $K_\lambda=D_x(n_x)e^\lambda_{xx}-D_x(n_y)e^\lambda_{yy}$ for the two TT polarizations. Contraction with their polarization sum gives the power $P=\sum_\lambda|K_\lambda|^2$. For sky directions $S$, compute

$$G_S(x)=\int_S P(\mathbf n,x)
\begin{pmatrix}1&e^{ixt}\\e^{-ixt}&1\end{pmatrix}d\Omega.$$

At each frequency the largest fraction in the forward cap is the largest generalized eigenvalue of $(G_{\rm cap},G_{\rm sky})$. Indeed a station combination $w$ has fraction $w^\dagger G_{\rm cap}w/(w^\dagger G_{\rm sky}w)$. Cauchy–Schwarz bounds its squared overlap with any unit packet supported there by that fraction. Equality requires the input to match the restricted complex response across both polarizations. A prescribed single-polarization packet can achieve less. The same eigenvalue also bounds the total fraction of one packet available in the entire span of both kernels: the squared norm of its orthogonal projection is the maximum squared overlap with a unit vector in that span. Splitting that projection across two reported channels cannot increase its norm. [Rakhmanov, Romano and Whelan, round-trip response, Eq. 14](https://arxiv.org/pdf/0808.3805#page=4)

| $\omega/\omega_0$ | Forward fraction with $(1,-i)$ | Optimal forward fraction |
|---|---:|---:|
| 0.99 | 0.000133496 | 0.000167284 |
| 1.00 | 0.000133700 | 0.000166984 |
| 1.01 | 0.000133889 | 0.000166680 |

A conservative analytical ceiling covers **every** frequency in the band, including arbitrary frequency-dependent station weights. Write $x_- =0.99\pi/2$, $x_+=1.01\pi/2$, $t_0=0.92$ and $\operatorname{sinc}x=\sin x/x$. The unweighted differential polarization vector has norm between $2|t|$ and $2$. Each arm's polarization vector has norm $1-n_i^2\le1$. Since $|D_x(\mu)-D_x(0)|\le x|\mu|/2$, the norm $\sqrt P$ in either polar cap $|t|\ge t_0$ is at least

$$m=2t_0\operatorname{sinc}(x_+)-x_+\sqrt{(1-t_0^2)/2}>0.$$

Within the narrow forward cone it is at most $M=2\operatorname{sinc}(x_-)+x_+\sin(0.01)/\sqrt2$. Mirror points have the same $P$. Their combined station-power factor is at least $2(1-|\cos(xt)|)\|w\|^2$, while the single-point factor is at most $2\|w\|^2$. With $b=\max(|\cos(x_-t_0)|,|\cos(x_+)|)$, taking only those mirrored caps in the denominator gives

$$\eta\le\frac{2 M^2(1-\cos 0.01)}{2(1-t_0)m^2(1-b)}<0.002359.$$

Multiplying each per-frequency inequality by the nonnegative spectral measure and integrating proves the same ceiling for a broadband port. Additional out-of-band vacuum coupling can only increase its denominator. For an actual synthesized kernel that differs from the nominal kernel by at most $\delta$ times its total Hilbert norm, the triangle inequality bounds the actual fraction by $[(\sqrt\eta+\delta)/(1-\delta)]^2$ for $\delta<1$. This requires an independent bound on the complete kernel error, including stray modes.

## What a port would measure

For one quantum in the incident packet with vacuum in orthogonal modes, reduction to the normalized port gives one quantum with probability equal to its squared overlap; otherwise the port is in vacuum. Below $1/2$ its Wigner density is nonnegative. The fixed two-station geometry therefore admits a positive phase-space description of this port even after the mirror-pair null has been demonstrated. An ideal, separately calibrated projection onto the complete prepared packet gives unit overlap and the four-fringe prediction $1-2/e-3/e^2=-0.141765$. Realizing that projection requires additional directional mode selectivity or independently established exclusion of orthogonal vacuum couplings. Increasing either station's overall optical power leaves the fraction unchanged.

The calculation grants coherent complex control of both station amplitudes. A reversible implementation could couple one stored probe coherently to two calibrated field displacements, then recombine its branches and read their relative phase. The Weyl product gives the characteristic function of the sum, with a calculable scalar commutator phase. Relative phase, causal timing, optical transfer and coherence must survive this sequence. Independent single-station fringe averages alone do not determine this joint characteristic function. Joint local readout is sufficient only if the implemented joint observable and its backaction yield the same characteristic function. A classical injected-wave null tests phasing; certification of a one-quantum source and the full vacuum coupling is a separate experiment.

Run the [two-station replay](tt_two_stations.py) with Python, NumPy and SciPy. It checks the complex arm transfer against direct path integration, compares angular quadrature resolutions and optimizes both complex station weights.
