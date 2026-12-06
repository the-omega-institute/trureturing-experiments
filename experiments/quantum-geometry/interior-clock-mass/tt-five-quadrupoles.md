# Which quadrupole waveforms can entangle two path probes?

Place two freely falling path probes a distance $D$ apart in weak linearized gravity on a flat background. Each probe starts in an equal path superposition and independently switches its prescribed, conserved, symmetric trace-free (STF) quadrupole between zero and a real tensor history. For the vacuum field and this reciprocal, linear, path-preserving interaction, **any** two histories whose positive-frequency support satisfies $\omega D/c\ge2.667063301$ leave the two paths separable. This is a sharp worst-polarization spectral cutoff. The transverse polarization used in the [equal-waveform benchmark](https://github.com/the-omega-institute/trureturing-experiments/pull/1408) has its own lower cutoff.

## An exact test for unequal pulses

In branch $(i,j)\in\{0,1\}^2$ the field receives the displacement $D(i\alpha_1+j\alpha_2)$ and the branch receives phase $\exp(i\Phi ij)$, after absorbing local deterministic phases. This definition of $\Phi$ includes time ordering in the displacement convention. Write $N_k=\|\alpha_k\|^2$ and $C=\langle\alpha_1,\alpha_2\rangle=a+ib$. Trace out the field and partially transpose the second probe. The Weyl phase in element $(ij,kl)$ now contributes $\exp[ib(kl-ij)]$, which a diagonal unitary removes. Centering the path labels by single-qubit phases leaves even and odd two-dimensional blocks under simultaneous bit reversal. In $4\rho^{T_2}$ their determinants are

$$(1-e^{-N_1})(1-e^{-N_2})\ \pm\
2e^{-(N_1+N_2)/2}(\cosh a-\cos\Phi).$$

The diagonal entries of the blocks are nonnegative since $2|a|\le N_1+N_2$. The even block is positive. The two-qubit state is entangled exactly when the odd determinant is negative, or

$$\sin^2(\Phi/2)+\sinh^2(a/2)>\sinh(N_1/2)\sinh(N_2/2).$$

Scaling the two drive amplitudes by $\sqrt t$ scales all of $\Phi,a,N_1,N_2$ by $t$. Some $t>0$ produces entanglement exactly when $\Phi^2+a^2>N_1N_2$. Sufficiency follows by expansion at zero. For necessity, the positive power series for $\sinh$ and Cauchy–Schwarz give $\sinh(tN_1/2)\sinh(tN_2/2)\ge\sinh^2(t\sqrt{N_1N_2}/2)$. Use $|\sin x|\le |x|$ and monotonicity of $\sinh^2 z-z^2$ for $z\ge0$. Equality at the threshold yields a positive partial transpose for all common scalings. A zero drive produces no coupling. [Vacuum fluctuations and entanglement of gravitationally coupled superpositions](https://arxiv.org/abs/2308.03093)

## Five STF components

Choose the separation axis as $z$. An orthonormal real STF basis consists of the axial diagonal $(-1,-1,2)/\sqrt6$, the symmetric $xz,yz$ pairs, the diagonal $(1,-1,0)/\sqrt2$ and the symmetric $xy$ pair. A symmetric off-diagonal pair has entries $1/\sqrt2$. The five basis elements respectively carry $|m|=0,1,1,2,2$. Rotation and reflection about the axis diagonalize the reciprocal vacuum kernel in this basis. The TT polarization sum contracted with basis tensors $e,f$ is $2e:f-4(e\mathbf n)\cdot(f\mathbf n)+(\mathbf n^Te\mathbf n)(\mathbf n^Tf\mathbf n)$. Its azimuthal average for the three diagonal sectors at $\mu=n_z$ is

$$w_0=\tfrac32(1-\mu^2)^2,\qquad
w_1=1-\mu^4,\qquad
w_2=2\mu^2+\tfrac14(1-\mu^2)^2.$$

Each weight integrates to $8/5$ from $-1$ to $1$. At $y=\omega D/c$ the imaginary part of the normalized retarded transfer is the radiation-record overlap $(5/8)\int_{-1}^1 w_m(\mu)\cos(y\mu)\,d\mu$. The full transfer in the outgoing convention is

$$ Z_m(y)=\tfrac54 e^{iy}\sum_{k=0}^4 w_m^{(k)}(1)i^k/y^{k+1}.$$

To verify its **real part** as well, set $k=\omega/c=1$ in length units and $U=e^{iy}/y$. Contracting the retarded linearized curvature of the second conserved quadrupole with the first gives $Z=(5/2)[(e:f)U+2(e f):\nabla\nabla U+(e:\nabla\nabla)(f:\nabla\nabla)U/2]$. The middle contraction uses the symmetric part of $ef$. Each spatial derivative acts on the radial Green function before evaluation on axis. The replay compares the derivative expression and a two-polarization angular integral over all 25 tensor pairs. Conservation includes the density and momentum terms as well as the spatial stress. [Gauge-invariant tidal response and retarded normalization](tt-retarded-tidal.md) · [Conserved source](tt-conserved-emitter.md)

Absorb the single-source number weight proportional to $\omega^5$ in the positive-frequency amplitudes $F_{ij}(\omega)$ of source $i$ in basis component $j$. Then $N_i=\int\sum_j|F_{ij}|^2d\omega$. The real vacuum overlap weights $\operatorname{Re}(\bar F_{1j}F_{2j})$ by $\operatorname{Im}Z_{m_j}$. The mutual phase weights the same quantity by $\operatorname{Re}Z_{m_j}$. Indeed, the retarded effective action includes both source orderings with a factor of one half. For a reciprocal transfer their sum picks out the real product of the two source histories. With the branch-phase sign of the equal-waveform convention,

$$\Phi+ia=\int_0^\infty\sum_j Z_{m_j}(\omega D/c)
                      \operatorname{Re}(\bar F_{1j}F_{2j})\,d\omega.$$

This expression accommodates different spectra, delays and time-dependent orientations. A relative time shift contributes its frequency-dependent phase to the product. The formula assumes both reciprocal orderings and the specified initially uncorrelated vacuum, with freely prescribed currents. Arbitrary material forces, pre-existing interactions or a noisy field modify the influence on the paths.

## Spectral distance and the limit of the transverse cutoff

The triangle and Cauchy–Schwarz inequalities bound $|\Phi+ia|$ by $\sqrt{N_1N_2}$ times the essential supremum of $|Z_m|$ over their common spectral support and occupied components. Setting $u=y^{-2}$, the equation $|Z_m|=1$ gives the three polynomials below, each written as $16(|Z_m|^2-1)$. Each has exactly one positive root by an exact rational Sturm count. At $u=0$ they are negative.

| $|m|$ | Polynomial in $u$ | Cutoff $y$ | $|Z_m(2)|$ |
|---:|---|---:|---:|
| 0 | $32400u^5+10800u^4+3600u^3-16$ | 2.6670633001 | 2.851294936 |
| 1 | $14400u^5-1200u^3+400u^2-16$ | 2.0811803642 | 1.126734774 |
| 2 | $900u^5-900u^4+300u^3-200u^2+100u-16$ | 1.1619700397 | 0.953637157 |

Thus the universal lower edge for a no-entanglement band is the axial root. At frequencies strictly below it, matching real-quadrature spectra concentrated near the chosen frequency in the axial sector can exceed unit gain. Sufficiently weak common scaling then yields entanglement. For a **specified** pair, the integrated test decides whether that opportunity survives. For example, in $1.98\le y\le2.02$ take $F_1=0.18$ and $F_2=0.25(1+0.3x)e^{0.41iy}$ in one sector, $x=(y-2)/0.02$, with spectral measure $dx/2$. The same two shapes give a minimum partial-transpose eigenvalue of $-0.00983768$ in the axial sector and $+0.00017941$ in the transverse sector. The [replay](tt_five_quadrupoles.py) constructs and partially transposes each complete four-path density, including its imaginary overlap.

These boundaries involve the complete retarded response, including induction and near-field terms. They concern pointlike sources, with their size small relative to $D$ and the wavelengths used. A strict band restriction allows time-extended waveforms. A nonzero pulse switched within a compact time interval has spectral tails. To claim a bound for such a pulse, include their contribution to the integrated response, particularly the low-frequency terms with $Z_m=O(y^{-5})$. For ordinary bounded quadrupole spectra the single-source weight $\omega^5$ cancels that leading singularity in the mutual numerator. Confining most of the emitted number to a band alone gives no uniform control of the weighted tails. These are model predictions for initially separable paths and accessible final path measurements.
