# Four redshift readings and a two-clock test of joint pinching

Three exterior clock rates predict a fourth in a spherical thin-shell model. If four such branches can also be held coherently, their energies set a two-clock conditional phase. At a half-turn, the rational seed of §39.13 admits two different entanglement predictions at exactly the same calibrated single-clock contrast. [Chapter §39.13](https://github.com/the-omega-institute/trureturing-books/blob/b4aa6459f82770f283271bdb2289ec222e58df17/books/quantum-geometry/zh/ch39-s43-world-operator-complementarity-and-quantum-gravity-closure.md)

## Calibrating the gravitational phase

Use $G=c=1$ in the static energy junction. Hold the outermost shell at fixed areal radius $R$. One independent control sets the enclosed Schwarzschild mass to $m_a$ and another sets the proper mass of the outer shell to $\mu_b$. On the ordinary untrapped branch the four exterior rates relative to infinity are
$$
z_{ab}=\sqrt{1-2M_{ab}/R}=\sqrt{1-2m_a/R}-\mu_b/R>0.
$$
Consequently $z_{11}=z_{10}+z_{01}-z_{00}$. Restoring $M_{ab}=R(1-z_{ab}^2)/2$ gives the mixed geometrized mass
$$
D_M=M_{11}-M_{10}-M_{01}+M_{00}=-R(z_{10}-z_{00})(z_{01}-z_{00}).
$$
Take $R=10$, $m_a=1.3875,1.472$ and $\mu_b=0.5,0.7$. The rates $z_{00},z_{10},z_{01}$ are 0.80, 0.79, 0.78. The predicted fourth rate is 0.77 and the mixed mass is $-1/500$ in the same length units as $R$. The replay independently calculates all four exterior masses from the junction. Static realizations require appropriate stresses. The prediction assumes the interventions operate independently across the four configurations. [Thin-shell energy calculation](https://pure.mpg.de/rest/items/item_153136/component/file_153135/content) · [Finite-gap derivation](https://github.com/the-omega-institute/trureturing-experiments/issues/1076#issuecomment-7452905224)

To predict a phase, add a common external holding time $T$ and a coherent branch-diagonal Hamiltonian with these complete energy eigenvalues. In SI the mixed energy is $D_E=c^4D_M/G$ for $D_M$ in metres, giving $\phi=-D_ET/\hbar$. Local phase references remove the two single-clock phases. The energy accounting includes supports and the work store. If all four stationary **total** energies are tuned to coincide, free holding generates zero conditional phase. An uncalibrated direct interaction can also contribute to $D_E$.

## Three measurements at one half-turn

Start both logical qubits in $|+\rangle$ and choose an odd half-turn $\phi=\pi\bmod 2\pi$. The locally phase-corrected state is $|g\rangle=(1,1,1,-1)/2$, which can be embedded into the eight slots with four zeros. Write $s=1-\eta$ for the single-clock coherence retention, calibrated with the other clock held fixed. The chapter's joint pinching on four labels multiplies every off-diagonal entry by $s$. Independent local dephasing multiplies an entry by $s$ for each bit on which the two labels differ. At this half-turn the seed is exactly real and rational.

The graph state has commuting stabilizers $X_AZ_B$, $Z_AX_B$ and $Y_AY_B$. Its projector is one fourth of their sum plus the identity. Measuring the three local Pauli correlations gives the fidelity $F$, with $F>1/2$ witnessing entanglement. Here both channels produce a mixture diagonal in a maximally entangled graph basis. For $0\le s\le1$, $F$ is its largest weight, and the smallest eigenvalue of the partial transpose is $1/2-F$. Positivity of the partial transpose is sufficient for separability for these two qubits. The replay directly forms both density matrices, transposes the second qubit and checks all four eigenvector equations. [Two-qubit separability theorem](https://arxiv.org/abs/quant-ph/9605038)

| Model at $s=3/8$ | $\langle XZ\rangle$ | $\langle ZX\rangle$ | $\langle YY\rangle$ | $F$ | Smallest partial-transpose eigenvalue |
|---|---:|---:|---:|---:|---:|
| Joint pinching | $3/8$ | $3/8$ | $3/8$ | $17/32$ | $-1/32$ |
| Independent local dephasing | $3/8$ | $3/8$ | $9/64$ | $121/256$ | $7/256$ |

More generally, joint pinching yields $F=(1+3s)/4$ and independent dephasing yields $F=(1+s)^2/4$. For $1/3<s\le\sqrt2-1$ the first state is entangled and the second is separable. At $s=3/8$ the predicted difference in $YY$ is $15/64$. Fitting the two single-clock fringes alone cannot discriminate the channels. A correlated classical random phase can realize joint pinching, so identifying the channel also requires separate evidence before assigning its cause to gravity. The shell example, coherence time, and retention are model inputs. No laboratory counts are used here.

Run `python3 experiments/quantum-geometry/interior-clock-mass/four_branch_pinching.py` from the repository root. [Experiment registration](https://github.com/the-omega-institute/trureturing-experiments/issues/1078)

A separate mechanical calibration predicts six fringe magnitudes and constrains what an independent, unobserved environment can add. [Shell records and phase-sensitive tests](shell-record.md)
