# Two timing measurements with the same radius information

In the eight-radius experiment the shell controls the arrival time of a reflected radar pulse. A record of that time can reduce the shell–clock interference needed for an entanglement test. Two instruments can give exactly the same time histograms and have measurably different effects on this interference. [Geometry and two-basis measurements](README.md)

## A bound from the time record

Let $p_j(y)$ be the calibrated probability density of the retained timing outcome for a localized shell preparation $j$. Assume the radar and any feedback preserve each path population for every input, keep every outcome and introduce no independent operation on the clock. The conditional channel is diagonal in the path basis. In a Kraus representation for each recorded $y$, collect its coefficients on path $j$ into a vector $v_j(y)$, with squared norm $p_j(y)$. Include unread fields and any additional measured outcomes used for phase correction in these vectors. Then the shell coherence multiplier obeys
$$
 |R_{ij}|=\left|\int\langle v_j(y),v_i(y)\rangle dy\right|
 \le \int\sqrt{p_i(y)p_j(y)}\,dy .
$$
The right side is the classical Bhattacharyya coefficient. The bound applies to a deterministic instrument on arbitrary input amplitudes. It measures coherence remaining with the clock after the defined operation. It permits a record about the geometric path and makes no reference to an underlying gravitational theory. [Quantitative erasure](https://doi.org/10.1016/S0030-4018%2899%2900718-X) · [Environment-assisted correction](https://arxiv.org/abs/quant-ph/0209025)

## Attaining the bound for every pair at once

Use a coherent transform-limited Gaussian envelope $f_j(t)=\sqrt{g_{\sigma^2}(t-\tau_j)}$, with $g_v$ the centered normal density of variance $v$. Times are in $GM/c^3$. Carrier phases are known and calibrated. Let the meter register $y$ with Kraus multiplier $\sqrt{g_{a^2}(y-t)}$. The radar remains available for a conjugate-frequency measurement. Write $W^2=\sigma^2+a^2$, $v=\sigma^2 a^2/W^2$ and $\lambda=a^2/W^2$. With Fourier convention $\langle\omega|t\rangle=e^{-i\omega t}/\sqrt{2\pi}$, the joint amplitude for $y,\omega$ on path $j$ is
$$
 \sqrt{g_{W^2}(y-\tau_j)g_{1/(4v)}(\omega)}
 \exp[-i\omega(\lambda\tau_j+(1-\lambda)y)] .
$$
This follows by completing the square in the product of the two Gaussian amplitudes. The frequency has the same distribution for all paths and all recorded times. Apply the diagonal shell phase $e^{+i\omega\lambda\tau_j}$ to path $j$, conditioned on the measured angular frequency. The remaining phase is common. Summing every outcome produces
$$
 R_{ij}^{\rm coherent}=\exp[-(\tau_i-\tau_j)^2/(8W^2)] .
$$
This attains the record bound simultaneously for all 64 entries. It requires a quantum instrument that preserves the outgoing radar mode, a calibrated phase reference, coherent addressability of the shell paths, and enough time for the measurement record to reach the controller before shell recombination. Identifying the occupied shell path would itself change the instrument.

A second procedure sharply detects $t$, then independently adds normal noise of variance $a^2$ to report $y$. It gives exactly the same $p_j(y)$. Its irreversibly recorded fine time limits every coherence to the overlap for width $\sigma$. For these real positive envelopes it achieves $R_{ij}^{\rm blur}=\exp[-(\tau_i-\tau_j)^2/(8\sigma^2)]$ even before the blur. A timing histogram alone supplies an upper bound on coherence. Determining which instrument was implemented requires reading the interference. Experiments with optical modes have demonstrated Gaussian erasure and active phase correction. Building the corresponding coherent source, timing meter and phase controller for a shell remains an experimental requirement. [Gaussian optical eraser](https://doi.org/10.1103/PhysRevLett.93.100403) · [Time-resolved optical feedback](https://doi.org/10.1103/PhysRevLett.112.103602)

## Joint outcomes and imperfections

Take $\sigma=0.4$, $a=\sqrt{0.84}$ and use the eight geometric delays of the earlier model. Both procedures have $W=1$. Reporting the closest arrival-time mean correctly guesses the radius with probability 0.44470613 for equal priors. At half pinching with the specified pure eight-level clock, the two complementary matching probabilities sum to $25/32+\sum_{ij}R_{ij}/64$. The coherent procedure predicts **1.30817441** and sharp detection followed by blur predicts **1.02652869**. The separable upper bound is $9/8=1.125$. Falling below it leaves the state's separability undecided. This is a prospective comparison requiring all trials and calibrated joint measurements.

For an independent Gaussian angular-frequency error of variance $d^2$, feeding back the raw meter value multiplies each coherence by $\exp[-\lambda^2(\tau_i-\tau_j)^2d^2/2]$. The effective inverse width squared is $W^{-2}+4\lambda^2d^2$. In the worked example the witness remains above $9/8$ for $d<0.82145542$ in reciprocal time units, before other errors. With the stated Gaussian prior and known additive error law, the conditional mean is a better frequency estimate. Its residual variance is $(4v+d^{-2})^{-1}$. A frequency-independent carrier phase, calibration drift, chirp or branch-dependent loss requires its own treatment. For a calibrated input mixture $\nu|\chi\rangle\langle\chi|+(1-\nu)\operatorname{diag}(w)$ the complementary clock term changes from $25/32$ to $1/8+21\nu/32$. At corrected width one this witness needs $\nu>0.72087709$.

Run `python3 experiments/quantum-geometry/redshift-attribution/eraser.py` from the repository root. The replay directly Fourier integrates the conditional amplitudes and integrates the recorded probability overlaps. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1020)
