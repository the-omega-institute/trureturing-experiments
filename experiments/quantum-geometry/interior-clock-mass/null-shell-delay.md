# Can finite-radius clocks read the energy exchanged by two crossing light shells?

The world-operator construction in §39.13 assigns clock phases to source histories. A gravitational model of such a source must also predict what happens when a change propagates. In this experiment two transparent spherical null shells meet outside all horizons. We keep their energies and the total mass fixed, vary the arrival time of the incoming shell, and infer the energy transferred at the crossing from clocks outside the crossing radius. Three runs predict the fourth frequency ratio. All runs below are synthetic.

## Four vacuum masses and an observable exchange

Use $G=c=1$. Before crossing, the innermost vacuum has mass $M-e$, the region between the shells has mass $M$, and the exterior has ADM mass $M+i$. Take $0<e\le M$, $i>0$. Fix these three masses across the entire timing sweep. Write $f_m(R)=1-2m/R$. The Dray–'t Hooft–Redmount junction law at crossing radius $r>2(M+i)$ gives

$$
 f_M(r) f_{m_{\rm after}}(r)=f_{M-e}(r) f_{M+i}(r),\qquad
 m_{\rm after}=B+E,\quad B=M+i-e,\quad E=\frac{2ei}{r-2M}.
$$

After crossing, the ingoing shell carries $i+E$ and the outgoing shell carries $e-E>0$. The exterior ADM mass stays $M+i$. Calibrate the additive baseline $B$ before fitting, for example from the exterior mass and the initial outgoing shell's mass jump $e$. The two energies need no on/off switches. A baseline inferred freely from the same three points consumes an extra fit parameter. [Classical transparent shell junction and solution space](https://arxiv.org/abs/gr-qc/0112060)

Place two test stations at fixed areal radii $R_1<R_2$, both outside the largest crossing. After the outgoing shell has passed both stations, send a brief radial signal from the inner station. The ingoing shell must remain below the light path and no later radiation from the interior may reach the stations during the comparison. In this common vacuum region the receiving to emitting proper-frequency ratio gives

$$
 z^2=\frac{1-2m_{\rm after}/R_1}{1-2m_{\rm after}/R_2},\qquad
 m_{\rm after}=\frac{1-z^2}{2(1/R_1-z^2/R_2)}.
$$

Invert each frequency ratio before subtracting $B$. A difference of raw frequencies also responds to the nonlinear redshift of an additive mass. Only test stations and weak signals are assumed. Timing, orbital motion, and probe backreaction would need independent error budgets for physical clocks.

## Three delays fit a fourth

In the initial intershell vacuum use one Schwarzschild time $t$ and $dr_*/dr=1/f_M$. Keep the outgoing label $u=t-r_*$ fixed by identical preparation. The incoming label $v=t+r_*$ varies. At crossing $w=(v-u)/2=r_*(r)$. At the inner station $R_1$ record the instant the inward shell arrives. Up to that event the station must lie in the initial intershell region during the timed segment. In separate runs align its clock zero to the same preparation event there. The incoming shell passes the station before the collision. Differences of its raw readings obey $\Delta\tau_1/2=\alpha\Delta w$ with $\alpha=\sqrt{1-2M/R_1}$. The outgoing launch time and every fixed tortoise offset cancel. An unrelated exterior arrival timestamp does not supply this calibration.

Let $x=1/E$, $P=2ei$, so that $r=2M+Px$. Integration gives the measured relation

$$
 \Delta\tau_1/2=A\,\Delta x+D\,\ln(x_{j+1}/x_j),\qquad
 A=\alpha P,\quad D=2\alpha M .
$$

For increasing $x_1<x_2<x_3$, let $t_j=\Delta\tau_1/(2\Delta x)$ and $k_j=\Delta\ln x/\Delta x$ on the adjacent intervals. Strict concavity of the logarithm gives $k_1>k_2$. Therefore $D=(t_1-t_2)/(k_1-k_2)$ and $A=t_1-Dk_1$ are unique. For $A,D>0$, the measured fourth proper-time difference determines a unique $x_4>x_3$, hence a frequency ratio. Predicting it needs neither an absolute clock zero nor the prior value of $\alpha$. To test the inferred masses against the prepared ones, compare the two stations' frequency ratio in the initial common vacuum as well. Its inversion gives an independently surveyed $M$ and $\alpha$. A lone proper-time scale measures $2M\sqrt{1-2M/R_1}$, which can take the same value at two different masses inside $0<M<R_1/2$.

## Numerical readout

Run `python3 null_shell_delay.py` here. The forward calculation integrates radial null propagation by Simpson quadrature and matches the four lapse factors at the collision. The inverse receives the three training frequency ratios, the four timing readings, the baseline and the station radii. The script checks the fourth ratio and the reconstructed masses in three geometries. For $M=1$, $e=1/8$, $i=1/4$, $(R_1,R_2)=(16,20)$, the generating crossing radii are 4, 5, 8 and 12. The first three inferred transfers are $1/32,1/48,1/96$. The fourth prediction is $E_4=1/160$ and $z_4=0.9839264942$. A linear-in-$x$ travel time calibrated at the first and third runs predicts $E_4=0.006763172$. Its predicted frequency ratio differs by $8.29\times10^{-6}$. These readouts would discriminate the timing laws only if the combined calibration and readout errors resolve that difference.

This comparison can test classical source propagation at fixed ADM mass. Inferring quantum coherence across source branches additionally requires an interferometric preparation, a common readout, and a dynamical prediction for the branch phases and distinguishability of the emitted radiation. The mass junction specifies only the classical exchange. [Two-shell canonical observables](https://arxiv.org/abs/gr-qc/0112062)

## Recovering the baseline from the sweep

If the initial energy jump cannot be calibrated, record one additional training run. Write the proper half-time in terms of the post-crossing mass $m$ as

$$
 T(m)=K+\frac{A}{m-B}-D\ln\frac{m-B}{m_{\rm ref}},
 \qquad m>B,\quad A,D>0.
$$

Here $K$ absorbs the clock zero and the choice of reference mass. **Four distinct masses identify all four parameters on exact model-compatible data.** To see why, compare two fits with $B'>B$. Put $h=B'-B$ and $x=m-B'>0$. Multiply their derivative difference (unprimed minus primed) by $(x+h)^2$. The result is
$$
 (D'-D)x+C+\frac{2hA'+h^2D'}{x}+\frac{h^2A'}{x^2},
$$
where $C$ is constant. Its second derivative is positive, so it has at most two zeros. By Rolle's theorem the curves can meet at most three times. With the same baseline, multiplying their derivative difference by $(m-B)^2$ gives an affine function, so distinct fits again cannot share four points. Three observations do leave freedom in $B$: vary $B$ a little and refit $A,D,K$ by the secant equations above. Their positivity persists near any strictly positive fit. When $D$ is independently calibrated, the displayed expression is strictly decreasing and three points suffice. With only two points one may again vary $B$ and refit $A,K$.

Run `python3 null_shell_baseline.py`. The replay adds a crossing at radius 10 to the first example. Using four training ratios and half-times, it searches a sign-changing baseline bracket $[1.11,1.13]$, recovers $B=1.125$ and predicts the fifth ratio $0.983926494215$. With an independent $D$ and three training ratios it predicts the fourth ratio $0.983901252163$. These exact identifiability statements do not bound the effect of noise. Perturbing each of the four training ratios by either sign of $10^{-7}$ shifted the inferred baseline by up to $2.23\times10^{-4}$ and the predicted fifth ratio by up to $3.54\times10^{-7}$ in the 16 trials. The clock times were held fixed. These are the tested corners of the error box. [Unknown-baseline experiment](https://github.com/the-omega-institute/trureturing-experiments/issues/1279)

For a proposed quantum scattering phase, three calibrated group displacements can exclude an eight-pole transfer with restricted resonance locations. [Full-line completion and pole count](shell-phase-completion.md)
