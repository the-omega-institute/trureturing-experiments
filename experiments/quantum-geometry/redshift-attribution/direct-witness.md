# Three local settings for a mixed eight-level clock

At the calibrated interaction time the shell label $i$ produces a cyclic clock shift by $i$ in the Fourier basis. Prepare the uniform shell and a clock with energy probabilities $w=(9,1,1,1,1,1,1,1)/16$. Its initial state is $(1-\nu)\operatorname{diag}(w)+\nu|\sqrt w\rangle\langle\sqrt w|$, $0\le\nu\le1$. Tracing out the Gaussian timing marker gives the overlaps $r_{ij}$ in the [shell timing model](README.md). The following score certifies shell–clock entanglement from local measurements on both systems under trusted calibrations.

Before selecting a measurement setting, apply the same heralded clock-energy filter $F_{nn}=\sqrt{\min(w)/w_n}$. Every controlled phase commutes with $F$. The success probability is $8\min(w)=1/2$ for this model. On success the state in the Fourier shift basis is

$$\rho_s=\frac18\sum_{i,j,h}r_{ij}q_h |i,h+i\rangle\langle j,h+j|,\qquad q_h=(1-\nu)/8+\nu\,\mathbf1_{h=0},$$

with clock indices modulo eight. All expectations below include the success flag, giving the unnormalized state $\rho=\rho_s/2$. The separability bound applies for any success probability and any separable source because local filtering preserves separability, including for unnormalized states.

## Count the outcomes

Both parties use the fixed pairs $(0,1),(2,3),(4,5),(6,7)$. In setting $X$ each party resolves the pair and measures its symmetric/antisymmetric superpositions. In $Y$ use $(|i\rangle\pm i|j\rangle)/\sqrt2$. For either setting, multiply the two signs when both pair labels agree and record zero otherwise. Denote the resulting means by $C_X,C_Y$. In setting $Z$ read both indices and record one when the labels are different endpoints of the same pair, zero otherwise. Call its mean $P_Z$. A declared pre-setting filter failure scores zero in every setting. Keep every attempt in its assigned sample count, including failures.

The score is $S=(C_X-C_Y)/2-P_Z$. In pair $(i,j)$ the first term extracts $2\operatorname{Re}\rho_{ii,jj}$. The diagonals of the corresponding block of the partial transpose are $p_{ij}$ and $p_{ji}$. Positivity of this block implies $2\operatorname{Re}\rho_{ii,jj}\le2\sqrt{p_{ij}p_{ji}}\le p_{ij}+p_{ji}$. Summing the four inequalities yields $S\le0$ for every separable source. Thus a positive lower confidence bound certifies entanglement. The construction uses the positive-partial-transpose criterion. [Peres, Phys. Rev. Lett. 77, 1413 (1996)](https://doi.org/10.1103/PhysRevLett.77.1413)

For the real positive overlaps in the calibrated echo model, the all-attempt prediction is

$$S=\sum_{(i,j)}\frac{(1+7\nu)r_{ij}-(1-\nu)}{64}.$$

Independent phase calibration can select the measured quadratures for complex overlaps. Fix the pairs and phases before the counted trials, or select them using separate training data. For a prespecified list of $K$ analyses applied to the same trials, use a simultaneous bound, for example a per-analysis error rate of $\alpha/K$.

## Finite trial count and loss

Assume independent repeated preparations and trusted local measurement bases. Randomly assign a balanced schedule with $n$ attempts per setting independently of preparations and hidden outcomes. For $N=3n$, Hoeffding's inequality gives a one-sided statistical allowance $w=3\sqrt{\log(1/\alpha)/(2N)}$. Each of the three means, including its coefficient in $S$, has outcome range of width one. If each calibrated raw mean can be biased by at most $e$, use the lower bound $\widehat S-w-2e$. A pre-setting loss flag is common to all bases. If a declared-success detection is erased after setting selection, assign its worst possible contribution for certification: a missing $X$ product gets $-1$, a missing $Y$ product gets $+1$, and an unresolved $Z$ coincidence gets one. This conservative rule assumes an erasure of an otherwise calibrated outcome. Setting-dependent state preparation or arbitrary measurement errors require independent bounds. [Hoeffding, JASA 58, 13–30 (1963)](https://doi.org/10.1080/01621459.1963.10500830)

At marker width $\sigma=0.6\,GM/c^3$ and $\nu=1/2$, direct local Born probabilities give $C_X=0.2043011123$, $C_Y=-0.2043011123$, $P_Z=0.03125$, hence $S=0.1730511123$. With ideal readout and no extra erasures, 601 attempted trials per setting give $w=0.08646889$ at $\alpha=0.05$. The predicted score exceeds $2w$, so the modeled detection probability is at least 95% while the separable false-positive rate is at most 5%. This is a model-based power calculation. Experimental certification uses observed counts and calibration uncertainties.

Run the finite-dimensional Born calculation from the repository root.

```sh
python3 experiments/quantum-geometry/redshift-attribution/direct_witness.py
```
