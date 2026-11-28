# The two electroweak crossings before the first center-even threshold

For each of the four fit and ten holdout spectra, fix the cut at 9, the sixteen heavy scalars, the clock denominator 724, the center-even multiplier 32 and the low-energy electroweak and Yukawa inputs of the [fixed-clock flow](ch39-gauge-pre-even-crossing.md). Let the initial strong coupling vary throughout $[0.117,0.119]$. For every such input, the inverse-coupling difference $F(L)=A_1(L)-A_2(L)$, with $L=\log(\mu/M_Z)$, has exactly two zeros up to the first center-even threshold. Their scale and derivative satisfy the following strict bounds.

| Root | $L$ | $dF/dL$ |
| --- | --- | --- |
| First | $(25.465,25.514)$ | $(-1.15538,-1.15536)$ |
| Second | $(29.036,29.043)$ | $(4.2394,4.2398)$ |

At the first crossing, $4.80<A_2-A_3<5.03$. At the second crossing, exactly one initial strong coupling per spectrum also makes $A_2=A_3$, by the [three-way existence and uniqueness certificate](ch39-gauge-pre-even-crossing.md).

The replay encloses the two-loop gauge and one-loop third-family Yukawa trajectories over the whole initial interval, splitting at all thirty sharp center-odd thresholds. The couplings are continuous at each join. The signs of $F$ at $L=0,28,29.14$ are $+,-,+$, which supplies one root on each side of 28. For every time step whose interval for $F$ contains zero, its full time interval lies strictly inside one of the two windows and avoids all physical thresholds. In each such step the slope is enclosed by taking the difference of the two inverse-coupling beta functions on the whole-step state box. Thus every zero is simple and has the specified crossing direction. Two downward crossings in the first window would require a zero between them that does not cross downwards. The same argument with signs reversed applies to the second. The scan reaches $L=29.39620$ using the center-odd flow, covering the left limit at the first center-even threshold on every spectrum.

Run `python3 ch39-gauge-pairwise-crossings.py` with Python 3.12 and python-flint 0.9.0. The estimates are interval results for these fourteen fixed spectra under sharp matching. [Interval replay](ch39-gauge-pairwise-crossings.py)
