# A passive tidal link and its material noise

Two matched longitudinal resonators at 18.74 kHz and idealized separation 10,000 km give a one-excitation transmission of $7.07\times10^{-81}$ in the first pass of this model. The coupling is obtained from the retarded tidal response and the radiative linewidth. The receiver also acquires material noise during the absorption window. At coherence amplitude 0.8 and a $Q$ of $10^7$, even a vacuum-prepared receiver needs an internal reservoir occupation below about $1.15\times10^{-77}$ for the single-rail entanglement test. These are parameters of a flat-space, narrowband, weak-field model with one mode per station.

## Gauge-invariant calibration

Let the separation be along $z$ and both longitudinal axes along $x$. Normalize the symmetric trace-free tensor to $e=\mathrm{diag}(2,-1,-1)/\sqrt6$. An on-shell unit direction $\boldsymbol n$ has polarization sum $(3/2)(1-n_x^2)^2$. Its azimuthal average at $\mu=n_z$ is
$$w(\mu)=9/16+3\mu^2/8+9\mu^4/16,\qquad \int_{-1}^1 w(\mu)d\mu=8/5.$$
For $y=\omega D/c$ define the dimensionless outgoing transfer
$$Z(y)=\frac58 e^{iy}\sum_{j=0}^4\frac{i^j w^{(j)}(1)}{y^{j+1}}
=\frac{15}{16y}e^{iy}\left(1+\frac{2i}{y}-\frac5{y^2}-\frac{9i}{y^3}+\frac9{y^4}\right).$$
Endpoint integration gives $2\,\operatorname{Im} Z=(5/8)\int_{-1}^1w(\mu)\cos(y\mu)d\mu$. This tests the normalization against the angular overlap including both endpoints.

The contracted curvature for a conserved electric quadrupole uses the retarded Green function $U=e^{ikD}/D$ and the differential operator $k^4+2k^2(e^2:\nabla\nabla)+(e:\nabla\nabla)^2/2$, with $k=\omega/c$. In coordinates $k\boldsymbol x$ the replay evaluates these spatial derivatives directly, independently of the angular polynomial. In the radiation zone the curvature per quadrupole amplitude is $-G\omega^4 U(e^{\rm TT}:e^{\rm TT})/c^6$, and $e^{\rm TT}:e^{\rm TT}=3/4$. The receiver coupling energy is $c^2Q^{ij}R_{0i0j}/2$. A mode with quadrupole operator $q_{\rm zpf}(a+a^\dagger)e$ has radiative energy linewidth $\gamma_g=2G\omega^5q_{\rm zpf}^2/(5\hbar c^5)$ by the STF quadrupole power. Together these give the off-diagonal envelope coefficient $-i\sqrt{\gamma_{gA}\gamma_{gB}}Z$ up to a local sign convention. Use $|Z|$ for transmission. The model below uses this coefficient in a band where it acts as a carrier transfer and delay, with $|Z|\le1$. The phase across the band and switching corrections must be included when this approximation fails. [Retarded curvature and the angular integral](tt-retarded-tidal.md) · [Quadrupole flux convention](https://doi.org/10.1103/RevModPhys.52.299)

## Signal and noise over the first causal window

Use source coupling from 0 to $T$ and receiver coupling from $D/c$ to $D/c+T$, with $T\le D/c$. This switching excludes a second pass between coupled stations. After removing the carrier delay align the two local windows to $[0,T]$. Take both modes resonant. Use loaded *energy* linewidths $\Gamma_j=\gamma_{gj}+\gamma_{mj}$ from radiation and material damping. Start the receiver mode in vacuum immediately before opening its window. Let the internal material reservoirs have independent thermal occupations $N_A,N_B$ and use vacuum in the incident radiative channel. In the rotating wave and Markov approximations, an initial A amplitude drives B through
$$
D_T=\int_0^T e^{-\Gamma_A s/2-\Gamma_B(T-s)/2}ds,\qquad
\eta=|Z|^2\gamma_{gA}\gamma_{gB}|D_T|^2 .
$$
The passive equations use vacuum fluctuations that preserve the output commutator. The material bath additions can be computed with normally ordered covariance, for which vacuum terms give zero. At constant rates the received mean occupation of the blank is
$$
n=N_B\frac{\gamma_{mB}}{\Gamma_B}(1-e^{-\Gamma_BT})
 + N_A\gamma_{mA}|Z|^2\gamma_{gA}\gamma_{gB}\int_0^T |D_s|^2ds.
$$
A nonvacuum receiver preparation adds its initial occupation times $e^{-\Gamma_BT}$. The source term comes from each bath impulse reaching B through the same causal transfer that carries the signal. A common initial phase damping factor $\lambda$ for the vacuum and one-quantum source encoding is included before the passive link. For the resulting phase-insensitive single-mode model, apply the exact criterion $|\lambda|^2\eta>n(1+n-\eta)$. [Input–output cascade](https://doi.org/10.1103/PhysRevLett.70.2269) · [Single-rail calculation](tt-single-rail-thermal.md) · [Frozen finite-block classification](https://github.com/the-omega-institute/trureturing/blob/b866be820b0d7dc5dbf49114d2023fcca0504876/D5/S3/Quantum/QuantumChannels/FockAttenuator/ThermalSingleRail.lean#L136)

The same calculation bounds arbitrary prescribed passive switching in this model. Define
$$
F_A=\int_0^T \gamma_{gA}(s)e^{-\int_0^s\Gamma_A(u)du}ds,\qquad
F_B=\int_0^T \gamma_{gB}(s)e^{-\int_s^T\Gamma_B(u)du}ds .
$$
These are the squared temporal kernel norms. Cauchy–Schwarz gives $\eta\le |Z|^2F_AF_B$. If $\gamma_{gB}(s)\le r\gamma_{mB}(s)$ whenever the receiver couples, then $F_B\le r\,n_B/N_B$ for $N_B>0$, where $n_B$ denotes only the receiver bath term. Since $n\ge n_B$, any $N_B\ge |Z|^2rF_A$ forces $n\ge\eta$, and the thermal single-rail criterion fails for all $|\lambda|\le1$. The premises concern all passive controls during the absorption, including any control that changes the intrinsic linewidth.

## Distinct duration optima

For equal $\Gamma$ and a vacuum source bath let $x=\Gamma T$, $A=|Z|^2\gamma_{gA}\gamma_{gB}/\Gamma^2$ and $B=N_B\gamma_{mB}/\Gamma$. Then $\eta=A x^2 e^{-x}$ and $n=B(1-e^{-x})$. Without a window constraint the transmitted probability peaks at $x=2$. For $B>0$, the ratio $\eta/n$ peaks at the unique positive solution of $2(1-e^{-x})=x$, namely $x=1.593624260040$. The peak ratio is $0.647610237892\,A/B$. A maximum allowed time truncates each optimizing $x$ at $\Gamma D/c$.

For finite attenuation and input dephasing the quantity to minimize is $\Theta=n(1+n-\eta)/\eta$. For $A,B>0$,
$$
\frac{\Theta(x)}{B}=
\frac{(e^x-1)+B(e^x+e^{-x}-2)}{A x^2}-1+e^{-x}.
$$
The fraction before multiplication by $1/A$ is $1/x+\int_0^1(1-t)[(1+B)e^{tx}+B e^{-tx}]dt$. This identity follows from the integral Taylor remainder. The expression is strictly convex on $x>0$ and diverges at each endpoint of the positive half-line. Thus the exact dephased optimum is the unique zero of $\Theta'$ or the time cutoff, whichever comes first. At $A=0.45,B=0.08$ it occurs at $x\simeq1.67640$ without a cutoff. For $|\lambda|=1$ the entanglement feasibility condition reduces to $\eta>n$ and the ratio optimum decides its feasibility.

## Absolute scale for a stated resonator

Use two free-free uniform cylindrical rods of density $8570$ kg/m³, longitudinal sound speed $5000$ m/s, length $L=c_s/(2f)$, and radius $L/5$. Treat the longitudinal fundamental as $X\sin(\pi s/L)$ on the centered axis, neglecting transverse elastic displacements. The direct mass integral gives the STF amplitude per displacement $q'=\sqrt{2/3}\,4ML/\pi^2$ and the effective mass is $M/2$. Use the leading mass-quadrupole radiation formula $\gamma_g=G\omega^4 (q')^2/[5c^5(M/2)]$. This idealization leaves supports, other modes, actual bath spectra and the strength of the switch to be calibrated. [Resonant-mass single-quantum coupling](https://doi.org/10.1038/s41467-024-51420-8)

| Benchmark parameter | Value |
|---|---:|
| Frequency | 18.74 kHz |
| Mass of either rod | 2.55683 kg |
| Radiative energy linewidth of either rod | $1.056\times10^{-35}$ s$^{-1}$ |
| Material quality factor of either rod, assumed | $10^7$ |
| Separation and chosen first-pass time | 10,000 km, 33.3564 ms |
| Squared normalized retarded transfer $|Z|^2$ | $5.698\times10^{-8}$ |
| Power transmission $\eta$ | $7.0654\times10^{-81}$ |
| Received occupation threshold at $\lvert\lambda\rvert=0.8$ | $4.5219\times10^{-81}$ |
| Receiver material reservoir occupation threshold, optimistic | $1.1515\times10^{-77}$ |
| Equivalent Bose equilibrium temperature at 18.74 kHz | 5.08 nK |

Take the source bath in vacuum for this budget. Since $\Gamma D/c\simeq0.000393$, the exact objective at the quoted noise threshold decreases up to the allowed endpoint. Adding the source bath or a receiver population raises the noise in this model. In the short-window radiation-zone limit, $T=D/c$ cancels the leading inverse-distance factor in the signal amplitude against the allowed integration time. At fixed oscillator parameters the receiver noise still grows with the allowed time until thermal loading saturates. The gated model assumes preparation and transfer into and out of the resonant quadrupole modes with negligible interaction outside each window. It idealizes the gate edges at the envelope scale. A realization would require a calibrated gate bandwidth and control of coherent paths other than the tidal interaction.

Run the [replay](tt_passive_tidal_link.py) with NumPy and SciPy. It checks the retarded transfer by evaluating both curvature derivatives and the independent angular integral. It integrates the causal amplitudes and material covariance with equal and unequal linewidths, checks the passive bound, and reproduces the duration optima and absolute scale.
