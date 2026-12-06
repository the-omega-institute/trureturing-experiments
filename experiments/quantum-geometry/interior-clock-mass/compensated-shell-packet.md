# What can one calibration packet tell us about coherent shell scattering?

In the large-crossing limit of the two-shell model, a proposed local scattering map multiplies a positive-frequency wavefunction by $S_0(\xi)=(\xi/\xi_*)^{-i\gamma}$. This experiment asks how to test that proposal even if an unobserved system acquires a record. It assumes a nondegenerate frequency coordinate and conservation of **every** frequency projection for **every** input in the modeled space. In the shell application $\xi$ is Fourier conjugate to a scaled intermediate mass coordinate. Interpreting a measured mass or clock as this Fourier readout requires its own calibration. The classical junction alone supplies neither the quantum measurement nor the phase compensation. [Classical two-shell canonical map](https://arxiv.org/abs/gr-qc/0112062) · [Local scattering proposal](https://github.com/the-omega-institute/trureturing-experiments/issues/1285)

## Measure the spread after undoing the candidate phase

Write a trace-preserving channel's Stinespring isometry as $V$. Frequency conservation gives $V^*(P\otimes1)V=P$ for each frequency projection. Because $P$ is a projection and $V$ an isometry, $(P\otimes1)V=VP$. Thus $V$ multiplies a scalar input at each frequency by a unit environment vector $v(\xi)$, almost everywhere. Prepare a known, normalized, real envelope $f$ multiplied by $S_0^*$. Its joint output is $f(\xi)w(\xi)$ with $w=S_0^*v$. Include all outgoing systems in the channel or its environment. Postselection on a successful detector changes this model. [Stinespring channel representation](https://arxiv.org/abs/quant-ph/0605009)

Extend the positive-frequency amplitude by zero and measure its Fourier conjugate $X$ with kernel $e^{i\xi X}/\sqrt{2\pi}$. This is a normalized POVM on the positive-frequency space. Work in conjugate units with $\hbar=1$. Use $f$ vanishing at the support boundaries. A finite full second moment gives $fw\in H^1$. On each interior band where $f$ is bounded away from zero, $w$ has an absolutely continuous representative. Plancherel and $\operatorname{Re}\langle w,w'\rangle=0$ give
$$
 Q=\langle X^2\rangle_{\rm out}-\int |f'|^2\,d\xi
   =\int |f|^2\,\|w'\|^2\,d\xi .
$$
The integral on the right runs over the illuminated support. Use the raw second moment about the calibrated origin. If the instrument reports a variance, add the squared mean. Both a wrong group displacement and an unobserved frequency record can contribute to $Q$.

## A sharp bound for every input on a smaller band

For a connected interior band $J$ define $R=\int_J |f|^{-2}\,d\xi<\infty$. The largest difference of any output-event probability, allowing a reference entangled with the shell, is the half diamond distance $D_J$ from the proposed channel restricted to inputs on $J$. Then
$$
 D_J\le \sin\!\left(\min\{\sqrt{QR}/2,\pi/2\}\right).
$$

Indeed the real unit-sphere arc traced by $w$ has length $L\le\sqrt{QR}$ on $J$ by Cauchy–Schwarz. If $L<\pi$, choose its arc-length midpoint $e$. Every point on the curve satisfies $\operatorname{Re}\langle e,w(\xi)\rangle\ge\cos(L/2)$. Apply the two dilations to any purified band-limited input, using the fixed extra vector $e$ for the ideal channel. Their overlap is the input's frequency average of $\langle e,w\rangle$. Contractivity under the environment trace now gives the bound. At $Q=0$ every coherent readout on $J$ agrees with the candidate. The bound for a specified upper budget on $Q$ is optimal: take $w=e^{i\theta}e_0$ with $\theta'\propto |f|^{-2}$ on $J$ and constant phase on either side. Two equal-weight narrow packets approaching the two endpoints reach the bound in the limit. A phase span of $\pi$ gives maximal distinguishability.

## What eight frequency records cost

Suppose eight disjoint, ordered frequency intervals carry eight normalized packet labels. Each packet has nonzero amplitude almost everywhere on its own interval. If the corrected channel sends each packet alone to its original pure state, $w$ is constant on each interval. Denote these eight records by $w_j$. To implement the chapter's channel with coherence retention $s\in[0,1]$, the record overlaps of different labels must all equal $s$. The sphere distance across every gap is therefore $\arccos s$. For $R_j=\int_{\text{gap }j}|f|^{-2} d\xi$,
$$
 Q\ \ge\ (\arccos s)^2 \sum_{j=1}^7\frac{1}{R_j}.
$$
This lower bound is attained. Take $w_j=\sqrt{s}\,e_*+\sqrt{1-s}\,e_j$ for orthonormal vectors and connect adjacent records along their shorter great-circle arcs with speed proportional to $|f|^{-2}$. Keep the records constant inside the labeled intervals and outside their union and intervening gaps. Measuring only that the probability of occupying a frequency interval is preserved is insufficient to establish preservation of a pure encoded packet.

For $J=[1,2]$, put $f=1/\sqrt{11/8}$ on $J$ and taper it to zero on each adjacent interval of length $1/2$ with a squared sine. Then $R=11/8$ and the unscattered second moment is $4\pi^2/11$. An upper measurement bound $Q\le0.01$ limits every probability error to **0.05859661**. Give each of the eight encoded bands and seven gaps width $1/16$, leaving margins $1/32$ at both ends. Exact retention $s=3/8$ would instead require **$Q\ge114.65084839$**. All quantities are expressed in the stated scaled coordinates. Run `python3 compensated_shell_packet.py` here. It Fourier-transforms the independent environment components, sums their port probabilities and checks normalization. At 1024 and 2048 grid points the eight-record excesses are 116.7663 and 115.7091. The piecewise great-circle path has derivative jumps and the sampled moments converge slowly to the analytic result.

## Which data can establish an upper bound?

A detector with a finite aperture or an ordinary finite histogram gives no uniform upper bound on the full second moment. A smooth unitary phase flip confined to an interval of width $h$ on the plateau can change the channel's worst-case distance to one. On $n$ identical broad calibrations its trace distance from the ideal experiment is at most $2\sqrt{nh/(11/8)}$. For $h=10^{-10}$ and $n=1000$ this is below 0.00054. The small affected probability hides a large conjugate-coordinate tail.

One sufficient finite-data input is an independently established bound $\mathbb E X^4\le M_4$ on the actual complete readout distribution, with independent, identically prepared trials. Cantelli's inequality then gives, with confidence at least $1-\delta$, $\mathbb E X^2\le\overline{X^2}+\sqrt{M_4(1-\delta)/(n\delta)}$. The moment of the prepared envelope alone cannot certify the outgoing tail. The estimates above are synthetic. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1286)
