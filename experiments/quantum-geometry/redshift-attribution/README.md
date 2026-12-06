# Which part of a shell–clock signal can be attributed to gravity?

The eight-radius shell model predicts center-to-infinity clock rates and shell–clock entanglement. Attribution requires that the rate measured by a material clock agree with geometry measured independently. A radar echo provides one such comparison and also changes the interference experiment if it distinguishes shell radii. [Shell and clock calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/998)

[Eight radial records in two windows](radial-concentration.md) tests a calibrated area and Fourier readout in one fixed-mass shell sector.

## A terrestrial calibration with available data

Five ensembles of strontium-87 distributed over a 1 cm array provided ten pair comparisons. Zheng and colleagues released corrected gradients for fourteen blinded measurement runs. In units of $10^{-19}$/cm, inverse-variance weighting gives a mean of $-12.362409$ with standard error $0.680959$. The scatter has $\chi^2=15.1004$ for 13 degrees of freedom. Following the paper's scaling by $\sqrt{\chi^2/13}$ gives $0.733911$. Combining this in quadrature with the reported systematic error $2.5$, the mean lies about 0.56 total standard deviations below the expected $-10.9$ in the authors' sign convention. A through-origin fit to the four separation bins gives $-11.931498$. These bins regroup the same fourteen runs. Treating their plotted errors as diagonal would give a conditional error of $0.561679$. The paper reports $2.6$ for the full uncertainty of its second analysis. [Published study](https://doi.org/10.1038/s41467-023-40629-8)

The two opposite-spin transitions cancel first-order Zeeman shifts. Temperature modulation tests a thermal systematic. Table 1 gives the second-order Zeeman, blackbody and lattice shifts as $-95.3,-15.7,-11.8$ in the same units, whose subtraction changes the uncorrected $-135.2$ to $-12.4$. A calculation from Figure 3 alone requires the external systematic budget. The data describe one atomic species in Earth's field. Inverting its clock readings to infer heights already assumes a redshift law. Replication of a shell-induced signal requires independent information about the source configurations and control of correlated disturbances. An example with independent geodetic inputs is the 450 m Tokyo Skytree comparison. [Tokyo clock and geodetic experiment](https://doi.org/10.1038/s41566-020-0619-8)

The unchanged 958-byte [Fig3.csv](Fig3.csv) is the authors' processed Figure 3 table from *NatComm_Redshift_ProcessData*, by Xin Zheng, Jonathan Dolde, Matthew C. Cambria, Hong Ming Lim and Shimon Kolkowitz. The replay verifies the content hash, units and run IDs. It performs no ellipse fits to raw atomic detections. [Dataset version 8184043](https://doi.org/10.5281/zenodo.8184043) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

## Clock and geometry cross-comparison

Measure two calibrated transitions $a=A,B$ at shell geometries $j=1,2$. Reverse the sign $s=\pm1$ of an independently controlled perturbation. For an unwrapped phase normalized by transition gap and interrogation time, write $y_{ja}^s=k_j+u_j+d_{ja}+s b_{ja}$. Here $k$ is the predicted clock rate, $u$ a common fractional shift and $d$ a transition-dependent even shift. A contrast $D_a=(y_{2a}^++y_{2a}^--y_{1a}^+-y_{1a}^-)/2$ cancels the odd shift. If every reading has simultaneous error at most $e$, the contrast error is at most $2e$ and the species difference error is at most $4e$. An independently calibrated nuisance with responses $c_A,c_B$ times an unknown common amplitude difference cancels in $(c_BD_A-c_AD_B)/(c_B-c_A)$ for distinct responses. The worst-case error becomes $2e(|c_A|+|c_B|)/|c_B-c_A|$. The signs and responses of the perturbations must be measured.

An unrestricted universal coherent coupling places an exact limit on attribution. The part of the joint Hamiltonian acting on the clock is $\sum_j |j\rangle\langle j|\otimes (k_j+u_j)H_C$. Replacing $k_j$ by $k_j+f_j$ and $u_j$ by $u_j-f_j$ preserves the full generator for the same other interactions. Every protocol using the same preparations, controls and measurements on this system and independent ancillary systems then has the same outcome probabilities. Even a successful entanglement test can be reproduced by this coherent alternative. An external geometry calibration gives an error-bounded comparison with the GR prediction. If the geometry prediction for $k_2-k_1$ has error $g$ and the even nuisance difference has bound $b$, the observed discrepancy plus $2e+g+b$ bounds the remaining common shift under standard gravitational coupling. A universal interaction also affecting the geometric probe needs its own independent constraint.

## Measuring a shell's geometry by radar

Use $GM/c^2$ and $GM/c^3$ as length and time units. Hold a detector at known areal radius $b=8$, outside each of the eight shells of exterior mass one. Assume a transparent static shell, negligible probe backreaction, vacuum radial optical paths, an instantaneous reflection at the center and calibrated propagation and detector phases. For each $k=1/2+j/28$, the shell radius is $R=2/(1-k^2)$. A radial null ray takes coordinate time $\int_R^b dr/(1-2/r)$ outside and $R/k$ inside. Converting the round trip to the exterior detector's proper time gives
$$
\tau(R)=2\sqrt{1-2/b}\left[b-R+2\log\frac{b-2}{R-2}+\frac{R}{k}\right].
$$
The derivative of the bracket, multiplied by $k^3$, is $(3k+1)(k-1)/2<0$. Hence the echo time identifies the radius in this thin-shell family given $M,b$ and the stated optical model. The eight predicted times decrease from 26.086618 to 19.430848. Static measurements made only in the common exterior vacuum are independent of the shell radius. The echo crosses its interior.

For a same-run geometry probe, use a pure outgoing timing marker with Gaussian intensity of standard deviation $\sigma$ in detector proper time. If only the delay varies, discarding the radar record multiplies the shell density's $(i,j)$ block by $r_{ij}=\exp[-(\tau_i-\tau_j)^2/(8\sigma^2)]$ after any known carrier phase is removed. Use the uniform shell input and the pure clock with level weights $9/16,1/16,\ldots,1/16$ of the earlier experiment. At the calibration time let $|\chi_i\rangle$ be the conditional clock vector. The shell–clock joint state after radar is $\sum_{ij}r_{ij}|i\rangle\langle j|\otimes|\chi_i\rangle\langle\chi_j|/8$. In the matched shell Fourier and clock energy measurements each off-diagonal shell term contributes the same phase-corrected weight to the match. In the complementary measurement the shell is measured in its position label and only the diagonal blocks contribute. Thus
$$
 C_Z=\sum_{ij} r_{ij}/64,\qquad C_X=25/32.
$$
The separability bound $C_Z+C_X\le9/8$ gives a unique detection threshold $\sigma>0.58676267$ in units of $GM/c^3$. At widths 0.1 and 1 the sums are 0.90625446 and 1.30817441 respectively. Measuring the arrival time and reporting the nearest predicted mean correctly identifies the geometry with probability 0.63397336 at the threshold, for eight equally probable geometries. This follows by integrating each Gaussian up to its nearest midpoint boundaries. Independent calibration runs avoid this same-run dephasing but require reproducible preparation.

Even below the witness threshold the ideal Gaussian model retains some entanglement. Partial transpose on the shell exchanges shell indices in the joint state. For $i\ne j$, choose unit $x$ along the component of $\chi_j$ orthogonal to $\chi_i$, and $y$ along the component of $\chi_i$ orthogonal to $\chi_j$. On the span of $|i,x\rangle,|j,y\rangle$ the compressed partial transpose has zero diagonal and off-diagonal modulus $|r_{ij}|(1-|\langle\chi_i|\chi_j\rangle|^2)/8=3|r_{ij}|/32$. Its negative eigenvalue certifies entanglement for every nonzero coherence in this model. At very small widths the certified negative expectation can be exponentially small. Loss, shell motion, bandwidth, optical response and competing path-dependent interactions enter any physical implementation. No coherent shell or radar measurement is present in the strontium data.


A locally heralded energy filter and three product measurement settings give a [direct mixed-clock entanglement score](direct-witness.md), with a finite sample bound normalized to all attempted trials.

## A geometry ambiguity even with the central clock and its echo

Allow two concentric spherical shells with flat core, an intermediate vacuum Schwarzschild mass $m$, and exterior mass one. Let $a,B$ be the inner and outer areal radii. Write $f_m(r)=1-2m/r$, $A=\sqrt{f_1(B)/f_m(B)}$, and $k=A\sqrt{f_m(a)}$. In the annulus the time coefficient is $-A^2 f_m(r)$, in the flat core it is $-k^2$. Consequently the echo bracket is now $L_1(B,b)+L_m(a,B)/A+a/k$, where $L_m(x,y)=y-x+2m\log[(y-2m)/(x-2m)]$. The leading detector factor remains $2\sqrt{f_1(b)}$.

Take $m=1/2,a=3,B=6$. This gives $k^2=8/15$ and $\tau(8)=19.56766308$. Now fix $m=1/4$ and solve the same lapse equation at every $B$ by $a(B)=2m/[1-k^2/A^2]$. From $B=5$ to $11/2$ the inner radius decreases from $5/2$ to $21/10$. The second echo changes continuously from $19.68997754$ to $19.39594822$. These values bracket the first echo, so an exact match exists. Numerical bisection yields $B\simeq5.21178005$ and $a\simeq2.29796723$. Each shell has positive surface energy and meets the dominant energy condition. For a static ordinary shell separating smaller and larger masses, the Israel junction conditions give $p/\sigma=(1/(uv)-1)/4$, where $u,v$ are the two local square roots of $f$ at its radius. Here every product exceeds $1/5$ over the full bracket. These are admissible static equilibria. Their matter laws and stability under perturbations are additional inputs. [Thin-shell junction conditions](https://doi.org/10.1119/10.0000026)

Both metrics give the same central redshift and radial center-echo time for **every static exterior detector outside both configurations**. Moving a detector farther out adds the same exterior light-travel time before converting to its proper time. The curvature at areal radius 4 is different: both candidates are vacuum there, and their Kretschmann scalars $48m^2/4^6$ differ by a factor of four. An independently calibrated tidal measurement in the annulus breaks this ambiguity. Thus a single-shell radius can be identified by a radial echo under the single-shell source assumption. A more general radial source distribution requires additional geometrical information.

Run `python3 experiments/quantum-geometry/redshift-attribution/replay.py` from the repository root. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1009)

[Two timing measurements with identical radius information](eraser.md) compares coherent frequency feedback and classical time blur using the same shell delays.

An eight-level clock measures seven harmonics of one fluctuating proper time. Their [minimum timing spread and tail fraction](lapse-spread.md) can be compared with an independent lapse calibration.

For a supported clock outside an emitter, the same seven harmonics give a [sharp budget in radiated Bondi mass](vaidya-budget.md) for consecutive interrogations.

A calibrated Vaidya arrival-time map predicts a [chiral test-field flux and a finite-sample energy bound](vaidya-chiral-stress.md) across an ingoing mass pulse.

Comparing clocks at three meetings in [flat spacetime with an accelerated reference](accelerated-clock.md) reproduces a moving-shell fringe and identifies where to measure tidal curvature independently.

A [center-reflected echo from a moving shell](../interior-clock-mass/radial-echo-phase.md) samples its radial quadratures. Four independently chosen optical settings test whether those quadratures admit one positive distribution.
