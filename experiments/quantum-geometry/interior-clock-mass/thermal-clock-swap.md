# Clock purity and final occupation of a thermal oscillator

Prepare two pure uniform four-label clocks, pass them through the proposed device and retain both outputs. Assume the entire system undergoing unitary evolution consists of these clocks and a single oscillator initially independent of them, with known number weights $p_n=(1-q)q^n$, $q=e^{-\beta\hbar\omega}$. Equivalently, any additional apparatus ends in a known decoupled pure state. Two readouts on the same preparation and interaction are enough for a cold-oscillator rejection test. One estimates the SWAP of the **entire retained pair** across independent identical repetitions. Its mean is the pair purity $P$. The other measures unconditional final occupation $N$, or the bounded number observable $C=\min(n,5)$. The energy above the vacuum is $\hbar\omega\,\langle n\rangle$ for the calibrated final Hamiltonian. [Direct SWAP measurement](https://arxiv.org/abs/quant-ph/0203016) · [Pure-oscillator resource calculation](https://github.com/the-omega-institute/trureturing-experiments/issues/1110#issuecomment-7455445555)

## Cold bound for an arbitrary unitary

If $q\le1/4$, then the input contains a subnormalized vacuum contribution of trace $a=3/4$. The pure joint state evolved from this contribution has clock marginal $X$ and oscillator marginal $S$ with the same nonzero spectrum. The full clock marginal is $X+Y$, with $Y\ge0$ and $\operatorname{tr}Y=1-a$. Thus
$$
P\ge\operatorname{tr}S^2+\frac{(1-a)^2}{16}.
$$
Here 16 is the dimension of the retained pair. Let $x_n=\langle n|S|n\rangle$ and $u_n=(5-n)_+/20$. Dephasing cannot increase purity. Squaring $x_n-u_n$ and summing gives
$$
\operatorname{tr}S^2\ge 2\sum_n u_n x_n-\sum_n u_n^2
\ge\frac{5a-\langle C\rangle}{10}-\frac{11}{80}.
$$
The second inequality uses $\sum_n x_n=a$ and the positivity of the rest of the unconditional oscillator output. Consequently either $\langle n\rangle\le1$ or $\langle C\rangle\le1$ implies $P\ge181/1280=0.14140625$. The triangular distribution $(5,4,3,2,1)/20$ saturates the vacuum-component inequality for truncated occupation one, while the full thermal output has additional spectral constraints. The full bound is a sufficient rejection certificate.

Fresh independent pinching at retention $s=3/8$ gives single-clock eigenvalues $(17,5,5,5)/32$. The product target has $P_*=(91/256)^2=8281/65536\simeq0.12635803$, leaving a gap of **0.01504822**. With simultaneous one-sided confidence limits, an oscillator upper bound $\langle C\rangle\le1.03$ and a SWAP upper bound $P\le P_*+0.005$ still violate the certificate. For independent interleaved trials the outcomes lie in $[-1,1]$ for SWAP and $[0,5]$ for $C$. For either observable of range $b$ with $m$ samples, the sample mean plus $b\sqrt{\log(1/\alpha)/(2m)}$ is a one-sided Hoeffding bound. Allocate the confidence error across both measurements and the input-temperature calibration. Bounding the full mean from finite occupation samples requires tail control. Recording $C$ avoids that requirement for this witness. No clock or calorimetry data were collected.

If the full target spectrum $\lambda_1\ge\cdots\ge\lambda_{16}$ is independently verified, the same vacuum component gives an energy test using additional information. The population of $S$ in the lowest $k$ oscillator levels is at most the sum of its $k$ largest eigenvalues, at most $\sum_{i=1}^k\lambda_i$ because $X$ is dominated by the full clock marginal. Summing the remaining nonnegative tails gives
$$
\langle n\rangle\ge\sum_{k=1}^{15}\left(a-\sum_{i=1}^k\lambda_i\right)_+ .
$$
For the complete fresh product spectrum at $s=3/8$ this is $1599/1024\simeq1.56152$. A SWAP measurement alone supplies only one spectral moment.

## A hot number-controlled phase program

An oscillator's initial thermal randomness can dephase a clock with exactly zero change in its energy distribution. Each of the two four-label channels is an average over four diagonal Walsh phase masks with probabilities $(1+3s,1-s,1-s,1-s)/4$. For two independent applications take the product distribution over 16 mask pairs. It is possible to assign thermal number states to those pairs exactly whenever $q\ge15/16$. At step $n$ the remaining weight is $q^n$. At least one of the 16 desired bins has an unfilled weight of at least $q^n/16\ge p_n$. Assign $n$ to a largest remaining bin and repeat. Each deficit tends to zero with the remaining thermal tail. This temperature threshold suffices for the construction.

Condition a diagonal unitary on $n$, applying the indicated first and second masks to their respective clock registers. This realizes all matrix elements of the product channel, and the oscillator marginal remains thermal. At $q=15/16$ its initial and final mean occupations are both 15. The replay verifies the exact target mixture on all 256 clock matrix elements and bounds its 256-number truncation error by $(15/16)^{256}<6.7\times10^{-8}$. Realizing arbitrary number-dependent masks calls for calibrated control. This example permits a joint unitary on the two retained registers, equivalently two programmed mask operations at their designated times. Requiring the same autonomous interaction at every use imposes an additional condition.

The cold test relies on absolute final occupation or its bounded surrogate, independently certified initial vacuum weight, identical protocols for both readouts, and the absence of discarded environmental records. Passing the inequality permits other oscillator histories. Other initial baths, extra modes and records require their own resource accounting.

Run `python3 experiments/quantum-geometry/interior-clock-mass/thermal_clock_swap.py`. [Experiment registration](https://github.com/the-omega-institute/trureturing-experiments/issues/1142)
