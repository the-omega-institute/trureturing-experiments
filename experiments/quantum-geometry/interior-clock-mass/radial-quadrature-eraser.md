# Can a measurement erase the released shell's radial record?

Yes, for the harmonic support model when both logical bits produce the same force. Measure a specified quadrature of each accessible radial mode and apply local clock phases from the results. With ideal measurements this restores the complete two-clock state that the conditional phase would have produced. For the softest example below, restoring a detectable witness also requires retuning the hold. At that operating point the required vacuum homodyne efficiency exceeds **99.928%**.

## Which component to read

Let $n=a+b$ for the two logical occupations. After the hold, apart from a common free evolution and calibrated one-body phases, branch $a,b$ carries $e^{i\Theta ab}\prod_j D_j(n\alpha_j)$. Write $D_j(n\alpha_j)=e^{inG_j}$ with $G_j=-i(\alpha_j c_j^\dagger-\alpha_j^*c_j)$ for mode annihilator $c_j$. For $\alpha_j\ne0$, $X_j=G_j/(\sqrt2|\alpha_j|)$ is a quadrature with vacuum variance $1/2$. It is conjugate to the displacement direction. Its distribution is unchanged by any of the branch displacements. [Shell forces, phases and timing](released-shell-clock.md)

Take an arbitrary initial state of the modes independent of the clock input, including correlations between modes. The $G_j$ commute. At joint readout $g_j$ the clock acquires the factor $e^{in\sum_j g_j}$. The outcome distribution is identical on all branches. Two local phase corrections, one per logical bit, remove this factor and preserve $\Theta$. Accept every readout. In the Bell-source protocol the R bit copies the source energy bit, so its frame can also carry the source-side correction after the $X_A$ herald. Equivalently the calculation follows by taking the partial trace in the joint spectral measure of the generators. No Gaussian or ground-state assumption enters ideal recovery. Reading the displacement-parallel quadrature instead gives distinct branch distributions. For vacuum input its real shifted wavefunctions give maximum averaged unit-gap overlap $e^{-\sum_j|\alpha_j|^2/2}$ even with phase feedback. [Continuous-variable erasure by homodyne and feedforward](https://arxiv.org/abs/1007.0314) · [Classical feedback from environment measurements](https://arxiv.org/abs/quant-ph/0403092)

## Resolution is a property of the measured phase

Only the sum $G=\sum G_j$ modulo $2\pi$ is needed for integer occupations. Suppose an otherwise ideal meter reports $G+e$, with independent additive error in radians. Feedback leaves the gap-$k$ multiplier $\mathbb E e^{-ike}$, including $k=2$ between 00 and 11. Centered Gaussian error with variance $\sigma^2$ gives $V^{k^2}$ with $V=e^{-\sigma^2/2}$. Variances of independent local readout errors add after conversion to phase units. A known bias can be removed beforehand.

For source and receiver equatorial contrasts $p=3/8,\ q=1/2$, at the retuned $\Theta=\pi$ the partial-transpose test is
$$
D_-=(1-pq)(1-pqV^4)-V^2(p+q)^2<0 .
$$
The sharp Gaussian budget is $-\log V<0.0526593885$, or $\sigma<0.324528546$ rad. For a deterministic error bound $|e|\le w\le\pi/2$, Gaussian moments do not follow. Instead the three graph-state stabilizers $XZ,ZX,YY$ on the corrected herald have means $p\,\mathbb E\cos e,\ q\,\mathbb E\cos e,\ pq\,\mathbb E\cos^2e$. Consequently the graph fidelity is at least $(1+(p+q)\cos w+pq\cos^2w)/4$. Ten uniform bins for the **total wrapped phase**, reporting each midpoint, guarantee fidelity at least $0.500442449$ even for an unknown radial distribution. Nine bins give only $0.496949427$ by this fidelity guarantee. The binning assumes the analog quadrature has been acquired accurately enough to respect the bound on total error. [Herald and its three settings](one-hold-herald.md)

## Calibrating homodyne loss

A lossy detector mixes $X$ with an independent vacuum quadrature $X_v$, reporting $Y=\sqrt{\eta}X+\sqrt{1-\eta}X_v$. The per-mode vacuum loss exponent without monitoring is $L=|\alpha|^2/2$. For arbitrary support inputs and $\eta>0$ the calibrated feedback estimate $Y/\sqrt{\eta}$ leaves only independent vacuum noise and gives $L_{\rm res}=L(1-\eta)/\eta$. For a **known centered thermal** support with $\operatorname{Var}X=\nu/2$, $\nu=2\bar n+1$, the conditional mean estimate is $gY$ with
$$
g=\frac{\sqrt{\eta}\nu}{\eta\nu+1-\eta},\qquad
L_{\rm res}=L\,\frac{\nu(1-\eta)}{\eta\nu+1-\eta}.
$$
Here the residual conditional variance is the same for every $Y$. Correcting the conditional mean simultaneously aligns every single- and double-gap phasor. For vacuum, $g=\sqrt{\eta}$ and $L_{\rm res}=(1-\eta)L$. Sum exponents for independent thermal modes and independent loss ports. Correlated thermal modes require their calibrated joint covariance for optimal estimation. Unmonitored independent electronic noise after the selected gain contributes its own phase variance divided by two. A discarded trial or an unspecified mechanical transducer efficiency alone gives no calibrated quadrature noise model. [Related feedback with inefficient detection](https://doi.org/10.1103/PhysRevLett.113.020407)

## Retuning the released-shell example

Use the same two stable modes, shell radii, fixed compensated comoving loads, external hold time $T=2\pi/0.15$ and unloaded ground state as in the released-shell experiment. At fixed frequencies both the coherent angle and the raw exponent are proportional to $\lambda=h^2/\hbar$. At the original loading even perfect record correction leaves $D_->0$ at each of the three frequency ratios below because the conditional angle is unsuitable. Use the smallest positive $\lambda$ giving $\Theta=\pi$ for each ratio. For equal vacuum detector efficiencies the exact negativity threshold at this angle is $\eta>1-0.0526593885/L$. [Released-shell calibration](released-shell-clock.md)

| $\omega_1/\omega_2$ | Retuned $\lambda$ | Unmonitored $L=-\log V$ | Critical $\eta$ | $D_-$ at $\eta=0.9995$ |
| ---: | ---: | ---: | ---: | ---: |
| 0.5 | 0.002350909624 | 0.961715912 | 0.9452443410 | −0.104440049 |
| 0.1 | 0.001479202691 | 7.222928191 | 0.9927094127 | −0.097773703 |
| 0.01 | 0.001451240487 | 73.217876709 | 0.9992807851 | −0.030662255 |

The softest row uses $0.172052418$ times the original $\lambda$ and gives unmonitored $V=1.59\times10^{-32}$. The independent clock contrasts and the source herald must still be calibrated. The threshold assumes phase-sensitive clock tomography and the stated Gaussian vacuum-loss model. It is specific to this retuning and this detection criterion.

The radar eraser measures an optical timing record. The qutrit recovery study sends a quantum record to a joint decoder. Here each accessible radial generator can be measured locally and only the classical results need reach the clock analyzers. A delocalized normal mode may require coherent joint transduction. Sensing a mechanical quadrature still requires quantum-sensitive transduction, local phase references, timing, adequate dynamic range, and a measured noise floor. A probe visiting both clocks coherently can supply an alternative quantum link. Tomographic choices and unconditional retention must be independent of the records, with delayed feedforward or stored clock outcomes interpreted causally. Squeezing, nonlinear response, branch-dependent changes of mode frequencies or missing modes require a model for the actual conditional unitaries. A nongravitational conditional force with the same displacements and phase reproduces these results. No gravity-mediated erasure measurement enters the calculation. [Radar record and feedback](../redshift-attribution/eraser.md) · [Qutrit record](../world-operator-qutrit-record/README.md)

Run *python3 experiments/quantum-geometry/interior-clock-mass/radial_quadrature_eraser.py*. The program integrates detected and lost quadratures for vacuum, thermal and non-Gaussian states, verifies both logical gaps and obtains the retuned table from the released-shell modes. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1246)

A propagating gravitational wave has a separate transverse-traceless degree of freedom. The [optical four-fringe calculation](tt-wave-fringe.md) derives its coupling from the action and round-trip light travel times.
