# One shell equation of state gives two central clock rates

Can two spherical configurations with the same external gravitational field serve as the branches of the two-path clock channel in §39.13? One ideal shell material admits two radially stable static radii with the same ADM mass. A central clock accumulates different proper times in the two configurations. The shell mechanics is classical general relativity. A joint quantum gate requires an additional operation that coherently controls the two radii.

## Shell mechanics

Use geometrized units with the selected ADM mass as unit, so that $G=c=M=1$. The model has a single timelike spherical shell, a vacuum Minkowski interior and a vacuum Schwarzschild exterior, on the ordinary exterior branch. Write $R(k)=2/(1-k^2)$. At a static endpoint $k$ is the redshift factor of any stationary interior clock relative to infinity. Inside, the line element is $ds^2=-k^2dt^2+dr^2+r^2d\Omega^2$. Exterior observers at a common areal radius beyond the larger shell measure the same metric. An observer between the two shell radii sees Schwarzschild tidal curvature for the smaller shell and flat vacuum for the larger shell. [Matching of the interior and exterior metrics](https://arxiv.org/pdf/gr-qc/0211045#page=10)

Let $m$ be the shell's integrated proper energy in mass units. The radial junction equation and the conservation equation for a shell without external flux give
$$
 E=m(R)\sqrt{1+\dot R^2}-\frac{m(R)^2}{2R},\qquad
 \sigma=\frac{m}{4\pi R^2},\qquad p=-\frac{m'(R)}{8\pi R}.
$$
Here $E$ is the conserved ADM mass along an actual motion, the dot uses shell proper time and $p$ is tangential surface pressure. At fixed particle number and entropy, the last equation expresses $dm=-p\,d(4\pi R^2)$. The prescribed $m(R)$ gives a single material law on this isentrope. Along the interpolating curve $k$ parameterizes area. Its interpretation as the static lapse for $E=1$ applies at the two equilibria. [Martinez, Section II](https://doi.org/10.1103/PhysRevD.53.7062) · [LeMaitre and Poisson, Section III](https://doi.org/10.1119/10.0000026)

On a neighborhood of $1/2\le k\le3/4$, choose
$$
 a=1/2,\qquad b=3/4,\qquad
 u=(k-a)(k-b),\qquad m(k)=\frac{2}{1+k}+u^2 .
$$
The static energy $E_0=m-m^2/(2R)$ satisfies the exact identity
$$
 E_0-1=u^2\left(k-\frac{u^2}{2R}\right).
$$
Throughout the interval $u^2\le1/4096$, $R\ge8/3$, hence the bracket is positive. Both endpoints are strict local minima of the smooth extension, with $d^2E_0/dk^2=2k(b-a)^2>0$. Since $dR/dk>0$, the minima are strict in the physical radius as well. At small radial speed the kinetic contribution to $E$ is $m\dot R^2/2+O(\dot R^4)$ with $m>0$. Each minimum therefore supports stable small spherical oscillations on this isentrope. A continuous radial transition has to reach at least the midpoint excess $655321/4294967296$ in ADM units. An exactly stationary shell of energy one stays at its chosen radius. Driving, tunnelling, dissipation and nonspherical perturbations require further dynamics.

| $k=d\tau/dt_\infty$ | $R$ | $m$ | $p/\sigma$ | $dp/d\sigma$ |
| --- | --- | --- | --- | --- |
| $1/2$ | $8/3$ | $4/3$ | $1/4$ | $287/512$ |
| $3/4$ | $32/7$ | $8/7$ | $1/12$ | $69637/479232$ |

The endpoint proper masses differ by $4/21$, with different gravitational binding energies at the same ADM mass. Holding the integrated proper mass fixed would remove this pair. The fixed particle number allows its local internal energy to change through area work.

To check the whole density interval, set $S=4\pi\sigma=m(1-k^2)^2/4$ and $P=4\pi p=-m_k(1-k^2)^3/(16k)$. The replay proves simultaneous positivity of $S-P,P,-P_k,P_k-S_k$. Thus $S_k<P_k<0$, so $p$ is a single-valued function of $\sigma$, satisfies the strict dominant energy condition and has $0<dp/d\sigma<1$. This derivative gives the local adiabatic squared sound speed in units of $c^2$. At fixed particle number the surface particle density is proportional to $R^{-2}$, giving the same single isentrope. Strict inequalities extend slightly beyond each endpoint by continuity.

Removing the deformation gives an equilibrium continuum of energy one. Direct differentiation of the preceding expressions then gives the reference slope
$$
 \frac{dp_0}{d\sigma_0}=\frac{(1-k)(1+2k+3k^2)}{4k^2(1+3k)} .
$$
Its numerator is positive on the selected interval. The denominator exceeds it by $15k^3+3k^2-k-1$, an increasing polynomial whose value at $k=1/2$ is $9/8$. The deformation splits this continuum into the two minima while preserving strict material inequalities.

For an exact sign certificate put $k=(a+bx)/(1+x)$. Multiplication by $(1+x)^{16}(1+k)^3k^2$ turns each quantity into a polynomial of degree at most 16 in $x$. Indeed the first factor clears the change of variable, and $(1+k)^3k^2$ clears the denominators of the four expressions in $k$, leaving degree at most 16. Forward differences recover every monomial coefficient from rational values. All coefficients of all four polynomials are positive. This proves the inequalities for $x\ge0$, and the replay evaluates the outer endpoint separately.

## The measured clock channel

Let an ideal test clock at rest at the center have energies $0,\hbar\omega$, with negligible stress-energy. Hold the branch at a static endpoint for the same asymptotic time $T$. The excited-state phase relative to the ground state is $-\omega kT$, so the two branches differ by $-\omega T/4$. Comparing a central clock with an external reference measures $k$. Two freely falling instruments wholly inside a single flat interior require that external comparison to resolve the constant lapse.

Under coherent branch control the evolution in branch $j$ is $U_j=\mathrm{diag}(1,e^{-i\omega k_jT})$. If the clock starts with excited population $w$, tracing it out multiplies the shell coherence $|a\rangle\langle b|$ by $1-w+w e^{i\omega T/4}$. For a balanced clock the visibility is $|\cos(\omega T/8)|$. Up to a calibrated branch phase this gives the two-path scalar pinching channel at each hold time, with retention equal to that visibility. In particular, at $T=8\pi/(3\omega)$ the retention is one half. At $T=4\pi/\omega$ the joint matrix is exactly $mathrm{diag}(1,1,1,-1)$ in the ordered radius/clock basis, and a balanced shell and clock acquire one ebit of entanglement. At $8\pi/\omega$ the coherence revives. A fixed classical mixture of the two radii yields the same reduced clock ensemble for the same populations. A joint graph-state fidelity greater than one half on a prepared $|++\rangle$, for example, would distinguish the coherent gate from a separable mixture. It requires coherent preparation, comparison and recombination of the radius branches, together with control of relative phases and environmental records. The material model supplies none of those experimental operations.

Aharonov, Anandan, Popescu and Vaidman already proposed controlling interior time evolution with a spherical shell of variable radius. Proper-time interference and quantum clocks coupled through redshift also have prior treatments. The construction here supplies one explicit, locally causal radial material law, two equal-energy stable endpoints and their §39.13 coherence channel. A loop-quantized collapsing **null** shell is a different source with different matter dynamics. The present timelike pressure-supported shell uses classical junction conditions. [Shell-controlled time evolution](https://doi.org/10.1103/PhysRevLett.64.2965) · [Proper-time interference](https://doi.org/10.1038/ncomms1498) · [Entanglement of clocks](https://doi.org/10.1073/pnas.1616427114) · [Loop-quantized null shell](https://doi.org/10.1088/0264-9381/33/18/18LT01)

Run the exact, standard-library replay from the repository root.

```sh
python3 experiments/quantum-geometry/replay/bistable_shell_clock.py
```
