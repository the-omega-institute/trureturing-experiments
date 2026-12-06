# What happens when the clock adds mass to the shell experiment?

The eight equilibria of the §39.13 model all have the same mass at infinity when the interior is empty. A central source with nonzero energy changes the binding energy of the shell. Its first-order effect reproduces the redshift used by the test-clock model. Its second-order effect depends strongly on whether the shell can move. [Eight-branch source and clock](../world-operator-shell-clock.md)

## Energy measured at infinity

Give the central, spherical, nonradiating source an independently calibrated mass μ, in units of the empty-system ADM mass. The vacuum annulus between its surface and the outer shell is Schwarzschild with inner mass μ. Use geometrized units, the ordinary outward junction branch, and the same shell isentrope at every load. Set R(k)=2/(1−k²), kⱼ=1/2+j/28, u(k)=∏ⱼ(k−kⱼ), and m(k)=2/(1+k)+u(k)². Here k labels areal radius. For a momentarily stationary shell with exterior ADM mass E, the two positive junction roots satisfy

$$
\sqrt{1-2\mu/R}-\sqrt{1-2E/R}=m/R,
\qquad
E(k,\mu)=\mu+m\sqrt{1-2\mu/R}-\frac{m^2}{2R}.
$$

The usual static redshift factor between the inner Schwarzschild time and time at infinity is the ratio of exterior to interior square roots at the shell. At fixed R and fixed shell material this ratio is exactly ∂E/∂μ. A clock inside the central source can also have its own gravitational redshift. Relating its proper transition frequency to a change in μ requires a model or separate calibration of that source. At μ=0 the annulus extends to an empty flat core, and ∂E/∂μ=kⱼ on each equilibrium. [Two-sided thin-shell junction](https://doi.org/10.1103/PhysRevD.66.084021) · [Radial shell stability](https://doi.org/10.1119/10.0000026)

## Fixed radius and a freely equilibrated radius

At fixed kⱼ the second derivative with respect to μ at zero load is −m/R². This compares momentarily stationary data at the same radius. Holding that radius during interrogation would require accounting for the support and its energy.

For a free shell let Kⱼ(μ) label the nearby radial minimum, and let eⱼ(μ)=E(Kⱼ(μ),μ). At zero load the static energy is 1+ku²−u⁴/(2R), so its curvature in k at root j is Cⱼ=2kⱼu′(kⱼ)²>0. The implicit function theorem gives a nearby smooth stable branch under sufficiently small loading. At the first and last roots the material formula is used on an open neighborhood of the endpoint. Its strict material inequalities extend there by continuity. The mixed derivative Eₖμ=1 at the root, since 1−m/R=k−u²/R. Differentiating Eₖ(Kⱼ,μ)=0 and then the stationary energy gives

$$
K_j'(0)=-1/C_j,\qquad e_j'(0)=k_j,\qquad
\chi_j=e_j''(0)=-m_j/R_j^2-1/C_j.
$$

For this engineered material the middle wells are particularly shallow. On branch 3, the fixed-radius curvature is −0.124021 and the equilibrated curvature is about −7.23047×10¹⁵ in these dimensionless coordinates. This large coefficient limits the range of the expansion. It belongs to this material law. With μ=10⁻²², the dimensionless radius parameter on branch 3 shifts by about −7.23×10⁻⁷, a small fraction of the 1/28 spacing. Across all eight wells the replay compares the predicted second derivatives with stationary energies computed at 0, μ and 2μ. The largest relative discrepancy is below 0.000035. The numerical solver uses 85 decimal digits, solves for the exterior root of the original junction, and uses centered differences and bisection to locate each minimum.

## Two observables

* The eight empty-shell exterior masses coincide. At a common positive load, branches 7 and 0 differ by μ/4 to first order. For μ=10⁻²² the numerical mass difference divided by μ is 0.250000000119. Exterior orbital or clock measurements with a common calibrated radius can in principle sense this mass splitting. Preparing the two systems at the same total ADM energy would require an additional compensating energy distribution, whose geometry must also be included.
* Suppose that two energy levels of the source have inner masses 0 and μ in this ideal expansion, that each branch can be prepared coherently at its respective stationary equilibrium, and that evolution during the hold assigns phase exp(−i E M₀c²t/ℏ) using a common time at infinity. M₀ is the empty-system mass used to normalize E and μ. At the test-clock revival time 8T=56πℏ/(μ M₀c²), the positive-energy phase angle for the transition on branch 3 relative to branch 0 was 6π. The equilibrated energies change that angle by 28π(χ₃−χ₀)μ+O(μ²), or **−0.0000635389 radians** from the direct energy difference at the chosen load. A radius–clock interference measurement can probe this phase if the preparation, supporting controls, reference, and recombination contribute known phases and all energy records remain coherent. A material clock with ground-state mass μ₀>0 needs the two loaded equilibria at μ₀ and μ₀+δμ and a frequency calibration there. Energy supplied by a drive or compensation at infinity enters the phase budget.

These calculations establish a classical gravitational response and one conditional quantum phase prediction. An energy minimum specifies a stationary configuration. Preparing it from a different minimum, following it while changing the load, suppressing radial excitations and maintaining coherence require additional mechanics. The size of the central mass, distinguishability of the exterior fields and achievable phase sensitivity in a physical apparatus remain experimental inputs.

Run `python3 experiments/quantum-geometry/interior-clock-mass/replay.py` from the repository root. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1023)

A rapid clock pulse starts radial motion. The [sudden-loading Ramsey experiment](sudden-ramsey.md) predicts the clock contrast in a selected well and tests its return after a radial period.

Two clocks coupled to this mode can acquire a conditional phase after their radial trajectories close. The [two-clock pulse experiment](two-clock-phase.md) compares two sign patterns against a reproducible direct interaction.

For several supported shells, two redshift-matched energy transfers have a direct quadratic ADM cross energy set by their shared radial intervals. [Four-level transfer replay](shell-transfer-overlap.md)

Two finite-radius clocks can also infer the energy exchanged by crossing spherical null shells. Holding both shell energies fixed, three arrival times predict the frequency ratio on a fourth run. [Crossing light shells](null-shell-delay.md)

At future null infinity, a coherently controlled mass detector could test whether mass loss obeys the full outgoing stress algebra. Two frequencies isolate its state-independent contribution. [Two-frequency mass commutator](mass-flux-commutator.md)
