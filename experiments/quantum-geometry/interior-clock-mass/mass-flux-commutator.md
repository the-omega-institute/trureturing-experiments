# Can a mass detector measure a chiral stress commutator?

Two pulse orders on a gravitational probe could test a stronger assumption than mean Bondi mass loss. Suppose the mass loss equals the outgoing stress **as an operator**, and the independently characterized radiation sector is one chiral conformal field on a line. Two modulations of the same compact window then give a signed response independent of the prepared state. The numerical example below is synthetic. Implementing the required gravitational controls and identifying this radiation sector are open experimental inputs. [First-order mass test](https://github.com/the-omega-institute/trureturing-experiments/pull/1311) · [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1316)

## Which mass and which stress?

Use increasing retarded Bondi time $u$, unit light speed, and geometric mass $m=G M_B$. Classically, in spherical symmetry with no news, the outgoing luminosity is $\mathcal F(u)=\lim_{r\to\infty}\int r^2 T^{(4)}_{uu}\,d\Omega$, and $-m'=G\mathcal F$. A finite-radius clock requires a separately calibrated conversion to this mass and time coordinate. For this test assume the outgoing luminosity has the normalization and algebra of the physical chiral stress $T$ of central charge $c$. Angular modes, scattering and the radial reduction of a four-dimensional field can change this identification. [Outgoing Vaidya solution, Eq. (2.2) and following equations](https://doi.org/10.1007/JHEP08(2015)096)

For compactly supported real $f$, define the mass observable $X_f=\int\hat m f'\,du$. The proposed quantum law gives $X_f=G T(f)$ with $T(f)=\int T(u)f(u)\,du$. A constant mass offset drops out. Products below require a common domain on which the smeared operator identity and commutators hold. Knowing the means for a finite set of states leaves those products undetermined.

## Sign and coefficient

Take $[A,B]=AB-BA$. In the real-line stress transformation, a flow $V_s(u)=u+s f(u)+O(s^2)$ acts by conjugation with generator $+iT(f)/\hbar$. Its derivative on the stress is $2f'T+fT'-(c\hbar/24\pi)f'''I$. Smearing with $g$ and integrating by parts gives

$$
[T(f),T(g)]
=i\hbar T(fg'-f'g)+\frac{ic\hbar^2}{24\pi}\int f'''g\,du\,I .
$$

The sign specifies both the light-ray orientation and the pulse order. [Fewster and Hollands, Eqs. (3.19), (3.38)–(3.41)](https://arxiv.org/pdf/math-ph/0412028#page=14)

Let $f_k=w\cos(ku)$ and $g_k=w\sin(ku)$ for real $w\in C^\infty_c$ and $k>0$. Their bracket is $kw^2$. Pointwise, $f_k'''g_k-g_k'''f_k=k^3w^2-3kww''$. Three integrations by parts make the integral of the left side twice $\int f_k'''g_k$. Consequently the Hermitian normalized commutator is

$$
R_k=\frac{[X_{f_k},X_{g_k}]}{ik}
=\hbar G^2 T(w^2)+\frac{c\hbar^2G^2}{48\pi}
\left(3\int (w')^2 du+k^2\int w^2du\right)I .
$$

On the **same** state and with the **same** window, the term containing the flux and the window-derivative term cancel. For $k_2>k_1>0$ the model predicts

$$
D=R_{k_2}-R_{k_1}=\frac{c\hbar^2G^2}{48\pi}(k_2^2-k_1^2)\int w^2du\,I .
$$

With dimensionless $w$ and $[u]=L$, $[G\hbar]=L^2$, so $D$ has units $L^3$. Reversing the commutator order reverses its sign. Subtracting two normalized states, even one of them the vacuum, gives $\mathrm{Tr}[(\rho-\sigma)D]=0$. A first-order difference of measured luminosities and mass profiles can therefore pass without testing this signal.

## What a gravitational interferometer would have to measure

Let $U_f(a)=e^{iaX_f}$, with calibrated inverse-length coupling $a$. On one ancilla arm apply the operator product $W_k=U_{f_k}(a)U_{g_k}(b)U_{f_k}(-a)U_{g_k}(-b)$ (rightmost operation first). Use an idle reference arm and read both ancilla quadratures. On suitable smooth states the mixed derivative at $a=b=0$ gives $-\partial_a\partial_b\,\mathrm{Im}\langle W_k\rangle/k=\langle R_k\rangle$. This converts the phase, including an identity term, to a relative phase. Leading finite-strength corrections after division by $ab$ are of order $|a|+|b|$ when the required higher moments exist. Vary both strengths, interchange the pulse order, and calibrate the apparatus phase with the gravitational coupling off. If the errors on the two estimates of $\langle R_k\rangle$ are bounded by $e_1,e_2$, the difference has error at most $e_1+e_2$, including the extrapolation and independent calibration errors.

For these overlapping smearing functions each of the four unitary operations needs access to the same mass degrees of freedom. Sequential passive records of one outgoing pulse only supply classical numbers. A physical realization must demonstrate the coherent coupling, both inverse operations, control of time-ordering corrections and a reproducible phase reference. Shooting four different outgoing pulses requires a justified map to the same operators. Independent geometry calibration must bound direct coupling to the radiation. A matter interferometer probing $T$ alone would recover the same central term without a mass measurement.

For a shared commuting stochastic mass record all four phase factors commute in each realization and $W_k=I$. A nonzero calibrated response excludes that representation. Active interventions on a classical dynamical system may change the state used by later operations and generate order-sensitive phases. Detector dynamics, memory and direct matter couplings require their own bounds. A matter-sector central term alone also leaves open gravitational or boundary contributions to the full constraint algebra. Kuchař, Romano and Varadarajan exhibited an anomaly-free quantization in a specific two-dimensional dilaton model. The algebra of relational mass observables in four-dimensional gravity remains an independent input here. [Dirac constraint quantization of a dilatonic model of gravitational collapse, Eqs. (120)–(129)](https://arxiv.org/pdf/gr-qc/9608011#page=26)

Bousso and collaborators showed that fluctuations obstruct an absolute Bondi-mass measurement at arbitrarily large radius in a fixed finite retarded-time interval. Their thought experiment observes the sphere after the emitted radiation has passed. Here the mass smearing has zero integral weight, $\int f'=0$, and probes a change during the passage of the flux. A viable finite-radius mass detector still needs a calculation of its noise, transfer and coherent control in this limit. [Asymptotic charges cannot be measured in finite time, Secs. I and III](https://arxiv.org/pdf/1709.08632)

## An eight-dimensional control

In finite dimension the trace of every commutator is zero. The difference $D$ formed from finite mass matrices has zero trace and cannot equal $dI$ on all eight clock levels for $d\ne0$. If its compression to a rank-$p$ code has operator-norm error at most $\epsilon$ from $dI$, the complementary trace differs from $-pd$ by at most $p\epsilon$. A theory in which the observables act on additional field modes uses a larger space for this trace argument. For a concrete illustration the eight-level truncated lowering operator gives $[a,a^\dagger]=\operatorname{diag}(1,1,1,1,1,1,1,-7)$. The seven lowest levels have exactly the desired scalar compression. A related frozen proof establishes the polynomial Fock **mode** commutator at $c=1$. Its Hilbert-space and observable inputs differ from a gravitational detector. [Frozen polynomial-Fock result](https://github.com/the-omega-institute/trureturing/blob/25e075e876729ecae216e2398700514d76879af2/Golden/Frozen/state/D5/S3/VertexAlgebra/PolynomialFockVirasoroCentral.lean.json)

## Replay

Run `python3 experiments/quantum-geometry/interior-clock-mass/mass_flux_commutator.py` from the repository root. With $u$ measured in one fixed unit, $c=\hbar=G=1$, $k_1=1$, $k_2=3$ and $w=\exp(1-1/(1-u^2))$ on $|u|<1$ (zero outside), the program integrates the original differentiated test functions. A second calculation uses their undifferentiated Fourier coefficients on $[-\pi,\pi]$. The functions vanish near the ends so this periodization evaluates the same integrals. The Fourier and direct results for $\int f'''g$ agree within $6\times10^{-10}$ with the stated discretization.

| Synthetic constant stress mean | $\langle R_1\rangle$ | $\langle R_3\rangle$ | Difference |
|---:|---:|---:|---:|
| 0 | 0.066730790388 | 0.118900762827 | 0.052169972439 |
| 2 | 2.033492416213 | 2.085662388652 | 0.052169972439 |

The replay also checks the reversed order, the zero state difference and the finite-clock trace. These computations test the coefficient and controls. Obtaining a physical confidence interval requires measured phase and calibration errors.
