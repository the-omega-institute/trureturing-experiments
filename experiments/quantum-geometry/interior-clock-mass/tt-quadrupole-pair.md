# Can two radiating quadrupoles entangle their path qubits?

Prepare two independent two-path sources in $|+\rangle_A|+\rangle_B$. At each site the bit 1 turns on a conserved, trace-free quadrupole pulse and bit 0 leaves it off. Use the same real waveform and orientation $\operatorname{diag}(1,-1,0)/\sqrt2$ at both sites, along their common $z$ separation $D$. In the point-quadrupole limit of linearized gravity, the predicted answer changes with distance. At a carrier of 18.74 kHz, a 1% half-bandwidth and mean vacuum emission $N=0.2$ for each driven source alone, the two-path-qubit partial transpose has lowest eigenvalue $-0.113345$ at 2.546 km and $+0.002273$ at 100 km. At the latter geometry every drive strength of this waveform yields a separable endpoint.

For the scalar world operator of §39.13, use four components of the eight-component seed with a fixed product interpretation and four zeros. The output on this product input is $(1-\eta)|++\rangle\langle++|+\eta I_4/4$, which is separable for every allowed $\eta$. The following result adds a specific physical coupling that can be falsified by joint local readout. The same measured entanglement could also arise through another intersite quantum interaction. [Conserved quadrupole and emission normalization](tt-conserved-emitter.md) · [Retarded curvature and radiation overlap](tt-retarded-tidal.md) · [Gravitationally mediated entanglement and radiative records](https://doi.org/10.1103/PhysRevD.105.086001)

## Phase and emission from the same two currents

Assume prescribed weak sources small relative to both $D$ and the reduced wavelength, a common incoming vacuum, coherent control of each local source history, and no unobserved path-dependent material records. Remove local phases. Put $y=\omega D/c$, $H=1+2i/y-3/y^2-3i/y^3+3/y^4$. For the point source the projected local curvature in the remote freely falling frame has Fourier response $E_B=-G\omega^4q_Ae^{iy}H/(c^6D)$, with $E=e^{ij}R_{0i0j}$. The far-field emitted number measure for a single source is $dN=G\omega^5|\widetilde q|^2d\omega/(5\pi\hbar c^5)$ on positive frequencies. Use the probability measure $p=dN/N$ and define

$$K+iA=\int p(\omega)\frac{5}{2y}e^{iy}H(y).$$

For this reciprocal excitation the branch-dependent mixed phase is $\Phi=NK$ up to an overall sign convention. The local tidal energy is $c^2q E/2$, obtained by integrating the Fermi-frame quadratic potential against the conserved density. The quadratic on-shell source action takes half the sum of the two retarded cross terms. The identical simultaneous waveforms make the two terms equal, leaving $-c^2\int q_B E_A\,dt/(2\hbar)$ for the phase in this convention. Parseval's formula for real $q$ gives the real part above. Removing either source, or changing only a deterministic local phase, gives zero mixed phase. The imaginary part follows independently from the full-sky overlap of radiation emitted at the two sites. Its angular weight is $\tfrac58(\tfrac14+\tfrac32\mu^2+\tfrac14\mu^4)$ integrated against $\cos(y\mu)$ over $[-1,1]$. Thus the two outgoing one-particle amplitudes have equal squared norm $N$ and real inner product $NA$. The near-field terms in $H$ are essential when $y$ is of order one.

## Exact partial-transpose decision

With path bits $a,b\in\{0,1\}$ the asymptotic field tag is coherent with amplitude $a\alpha_A+b\alpha_B$. Tracing the entire outgoing field gives
$$\rho_{ab,rs}=\tfrac14 e^{iNK(ab-rs)}
\exp\!\left[-\tfrac N2((a-r)^2+(b-s)^2+2A(a-r)(b-s))\right].$$
Write $u=e^{-N/2}$, $B_\pm=e^{-N(1\pm A)}$ and $\varphi=NK/2$. After local phase rotations, the partial transpose splits in sums and differences of complementary bit strings. Four times its even block has diagonals $1+B_-,1+B_+$ and off-diagonal modulus $2u|\cos\varphi|$. This block is positive since $(1+B_-)(1+B_+)\ge(1+u^2)^2$. The odd block has diagonals $1-B_-,1-B_+$ and off-diagonal modulus $2u|\sin\varphi|$. A negative eigenvalue in that block is necessary and sufficient for two-qubit entanglement. Its determinant gives

$$\sin^2(NK/2)>\sinh[N(1-A)/2]\sinh[N(1+A)/2].$$

Because $|\sin t|\le |t|$ and $\sinh t\ge t$ for $t\ge0$, entanglement requires $K^2+A^2>1$. Conversely, if that condition holds, the order-$N^2$ term makes the inequality strict for all sufficiently small positive $N$. This is an existence test across pulse strengths. At any specified strength the sine and hyperbolic sines decide. For finite bandwidth average the complex kernel before taking its modulus. This experiment assumes mutually overlapping drives and reciprocal propagation. An experiment made of two strictly ordered, single controlled displacements has different dynamics. [Two-qubit partial transpose criterion](https://doi.org/10.1016/S0375-9601(96)00706-2) · [Ordered simple-generated interactions](https://arxiv.org/abs/1803.11214)

## A distance threshold and a finite bandwidth replay

For a monochromatic limit the strength-existence test reduces to $5|H|/(2y)>1$. Putting $t=y^2$, the permitted region has $4t^5-25t^4+50t^3-75t^2+225t-225<0$. Its Sturm chain has signs $(-,+,+,-,-,+)$ at 0 and $(+,+,+,-,+,+)$ at positive infinity, giving exactly one positive root. Thus $0<y<1.161970040\ldots$ in the point-source model, also requiring the finite physical source to be much smaller than $D$. At 18.74 kHz the monochromatic threshold is 2.95846 km. A band wholly above the threshold fails the existence test by the triangle inequality. Bands straddling it require the complex average.

The numerical examples use a compact number spectrum proportional to $\cos^2(\pi s/2)$ for $|s|\le1$, with $\omega/\omega_0=1+0.01s$. The corresponding real pulse has time tails. Waveform timing, compact-switch approximations and any measured spectral leakage change the averages, especially the low-frequency near-field phase.

| Distance (km) | $K$ | $A$ | Magnitude of the averaged kernel | Lowest eigenvalue, $N=0.2$ |
|---:|---:|---:|---:|---:|
| 2.546 | 3.455616 | 0.752919 | 3.536689 | −0.113345190 |
| 2.928 | 0.860501 | 0.679347 | 1.096346 | −0.004429150 |
| 3.055 | 0.409626 | 0.653254 | 0.771061 | +0.003598089 |
| 100.000 | −0.003565 | 0.062873 | 0.062974 | +0.002272869 |

The [replay](tt_quadrupole_pair.py) obtains $A$ by angular integration, $K$ from the retarded transfer and all four partial-transpose eigenvalues from explicit coherent field tags. It checks the complete spectrum against the block formula at six distances and five drive strengths. The two-mode representation in the matrix calculation exactly realizes the Gram matrix of the full radiation tags for this pair of currents.

A laboratory test would independently prepare the two path superpositions and calibrate the branch-conditioned quadrupole and full emitted number. Local Pauli measurements in independent path bases determine the two-qubit density. A prespecified eigenvector $v$ of the predicted negative partial transpose defines the witness $(|v\rangle\langle v|)^{T_B}$ with nonnegative expectation on every separable state. At the first table setting its ideal expectation is $-0.113345190$. Statistical and calibrated systematic uncertainties enter the witness interval. Verifying the individual sources, phase control, nongravitational cross couplings, and records retained by actuators is required before interpreting a measured joint witness as gravitational. The near-field run tests the constrained and radiative weak-field solution together. These calculations give model predictions and use no physical two-qubit data.
