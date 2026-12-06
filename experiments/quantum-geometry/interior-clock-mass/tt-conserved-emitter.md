# The source and collection cost of a phase-controlled quadrupole burst

A smooth conserved stress can produce, in linearized general relativity, a quadrupolar packet with mean radiated occupation one at 18.74 kHz. For the pulse below the required peak trace-free mass quadrupole is $0.0136811$ kg m². The complete source emits into both hemispheres. At most $6.25\times10^{-5}$ of its mean occupation can enter a cone of half-angle 0.01 rad. Increasing the drive until that cone contains one quantum on average exposes nearly orthogonal three-branch records to the uncollected sky. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1372) · [Three-branch readout](https://github.com/the-omega-institute/trureturing-experiments/issues/1370)

## A specified stress and its domain of validity

Use $x^0=ct$, Cartesian Minkowski coordinates and $f_R=(2\pi R^2)^{-3/2}\exp[-|\mathbf x|^2/(2R^2)]$. Choose $e_{ij}=\operatorname{diag}(1,-1,0)/\sqrt2$, $e:e=1$, and $I_{ij}=e_{ij}q(t)$. Add the following symmetric perturbation to a static rest energy $T^{00}_{\rm bg}=Mc^2 f_{2R}$:

$$\delta T^{00}=\tfrac12 c^2 I_{ij}\partial_i\partial_j f_R,\quad
\delta T^{0i}=-\tfrac12 c\dot I_{ij}\partial_j f_R,\quad
\delta T^{ij}=\tfrac12\ddot I_{ij}f_R.$$

Direct differentiation gives $\partial_\mu T^{\mu\nu}=0$. Two integrations by parts give the trace-free mass quadrupole $I_{ij}$. The perturbation adds zero total mass, mass dipole and momentum. It tends to zero in both time directions. Prescribing this stress treats the controls as part of the source at leading order. Gravitational radiation reaction enters beyond the prescribed flat-space continuity equation.

For the dominant energy condition a sufficient pointwise condition in this frame is $T^{00}\ge 2|T^{0i}|+\|T^{ij}\|_{\rm op}$, where the first norm is Euclidean. This bounds the spatial energy flux of every future timelike observer by its time component. Using $f_R/f_{2R}=8\exp[-3|\mathbf x|^2/(8R^2)]$, a sufficient static mass is

$$M\ge \frac{32\sup|q|}{3eR^2}
       +\frac{16\sup|\dot q|}{\sqrt{3e}\,cR}
       +\frac{4\sup|\ddot q|}{c^2}.$$

Use $q_\phi=Q\exp[-t^2/(2T^2)]\cos(\omega_0t-\phi)$ with $T\omega_0=600$, $R=0.1$ m and $\omega_0=2\pi\times18{,}740$ per second. Then $T=5.096$ ms, $|\dot q|\le Q(\omega_0+1/T)$ and $|\ddot q|\le Q(\omega_0+1/T)^2$. The example with one quantum requires a sufficient rest mass of 5.369 kg. Choosing $M=1000$ kg gives $2GM/(Rc^2)=1.49\times10^{-23}$. The smooth tails, pressure prescription and externally specified phases define an effective source. A mechanical actuator, its quantum control, its initial and final states and its other radiative channels still require a dynamical model.

## Coherent displacement, temporal waveform and angular support

A prescribed conserved source linearly coupled to the free TT field produces a coherent displacement from vacuum. The on-shell stress has angular factor $e_{ij}$ projected transverse-traceless to the ray and spatial Fourier factor $\exp[-(\omega R/c)^2/2]$. With $\widetilde q(\omega)=\int q(t)e^{i\omega t}dt$, the full-sky energy and mean occupation follow from the quadrupole energy normalization $G\int |q^{(3)}|^2dt/(5c^5)$ with that spatial form factor:

$$E=\frac{G}{5\pi c^5}\int_0^\infty \omega^6 |\widetilde q|^2 e^{-(\omega R/c)^2}d\omega,\qquad
N=\frac{G}{5\pi\hbar c^5}\int_0^\infty \omega^5 |\widetilde q|^2 e^{-(\omega R/c)^2}d\omega.$$

These formulas assume weak linear propagation, far-zone power collection and vacuum in the incident radiation field. The form factor follows here from the explicit spatial stress at every frequency. The replay integrates the spectrum, then independently integrates the squared third time derivative of the Gaussian-smoothed far waveform. It gives $N=1$ at $Q=0.01368113$ kg m² and $E=1.2417342\times10^{-29}$ J to the precision displayed. [Conserved classical sources and graviton emission](https://arxiv.org/abs/1806.07471) · [Quantum radiation and quadrupole normalization](https://doi.org/10.1103/PhysRevD.96.084014)

On positive frequencies $\widetilde q_\phi$ is proportional to $e^{i\phi}e^{-(\omega-\omega_0)^2 T^2/2}+e^{-i\phi}e^{-(\omega+\omega_0)^2 T^2/2}$. Thus a carrier-phase change rotates almost the entire normalized packet by a common phase. With $a=\omega_0 T$ the counter-rotating lobe has squared spectral norm at most $T^{-6}e^{-a^2}$ after removing common constants, since $\int_0^\infty x^5 e^{-x^2}dx=1$. The main lobe has norm squared at least $2T^{-6}(a-1)^5\exp[-1-((\omega_0+1/T)R/c)^2]$, using $|(\omega-\omega_0)T|\le1$. Their amplitude-norm ratio is below $10^{-78179}$. Integrating both Gaussian tails with the $\omega^5$ weight bounds the main lobe's occupation outside the 1% band by $5.50\times10^{-17}$ of its total. The Gaussian has infinite temporal support. Truncation or apparatus noise changes these bounds and must be included for an implemented pulse.

For $\mathbf n$ a unit ray, the two-polarization power is $P=2-4\mathbf n^T e^2\mathbf n+(\mathbf n^T e\mathbf n)^2$. With $\mu=n_z$ this is $2\mu^2+(1-\mu^2)^2\cos^2(2\varphi)/2$. Its sky integral is $16\pi/5$, and $P\le2$. The fraction in any cone of half-angle $\theta$ therefore obeys $f\le(5/4)(1-\cos\theta)$. Integration about the strongest axis gives $f=0.00006249635$ at $\theta=0.01$. Any one normalized output mode confined to that cone captures at most this fraction by Cauchy–Schwarz. A receiver with a broader angular response requires its own complex overlap calculation.

## What leaves the receiver when the drive is increased

Consider three branches whose full-sky coherent amplitudes are $\sqrt N e^{i(\phi+2\pi j/3)}F$, with a unit packet $F$. A mode projection retaining fraction $f$ leaves pairwise branch overlap of magnitude

$$L=\exp[-3N(1-f)/2]$$

in the uncollected field. This follows directly from the coherent-state inner product. Suppose the three source amplitudes have equal branches and preserve their control coherence, the control is projected on Fourier outcomes $k=0,1,2$, and $\phi$ is averaged uniformly. Accept with $w_0=(1+v\cos3\phi)/2$ and $w_1=w_2=1/2$, $|v|\le1$. The outcome probabilities before this selection are independent of $\phi$, so the total acceptance is 1/2. Erasing the branch coherences before the Fourier measurement gives a positive mixture of coherent received fields, with the same total acceptance.

In the normalized difference of the two accepted states, each ordered off-diagonal pair has coefficient of modulus $|v\cos3\phi|L/9$. Indeed the sum of the Fourier characters from the three equal acceptance weights vanishes for $j\ne l$, leaving $w_0-1/2$. Each received coherent-state dyad has trace norm one. Summing the six dyads, averaging $|\cos3\phi|$, and dividing by two for trace distance gives

$$D(\rho_{\rm accepted},\rho_{\rm classical})\le \frac{2|v|}{3\pi}\,e^{-3N(1-f)/2}.$$

For a 0.01 rad cone even the favorable angular ceiling requires $N\ge16000.13$ to put one quantum there on average. At that brightness $L<10^{-10422}$ in the phase-rotated packet model. The counter-rotating lobe produces a still smaller perturbation for this finite example. For a different apparatus, distortion, overlap with unobserved matter, relative source phases, control readout, pulse preparation and the true collection mode must be measured independently. A prescribed ordinary classical stress alone produces a coherent field. The postselected distinction requires a source that can retain and recombine quantum control of its different stresses.

Run `python3 experiments/quantum-geometry/interior-clock-mass/tt_conserved_emitter.py` from the repository root to check local conservation, the pulse normalization, angular integration and visibility bound.
