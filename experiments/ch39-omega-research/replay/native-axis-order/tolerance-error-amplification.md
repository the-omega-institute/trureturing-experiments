# Sharp amplification of bounded one-step readout errors

Use the [six-class word model](haar-ray-angular-tolerance.md). The starting ray is independent and Haar distributed, the joint address law is arbitrary, and a run reuses the same word twice. Let $S(t)$ be the population success probability for the adjacent pair, and $T(t)$ the population success probability for all three pairs. Fix a finite set of thresholds in $[0,1]$. Each available $S(t)$ can be perturbed by an unknown error of absolute value at most $\varepsilon$. Measure reconstruction error by the supremum over $0\le t\le1$ of the absolute error in $T(t)$.

The infimum of the small-noise worst-case error divided by $\varepsilon$, over five fixed thresholds and all estimators, is
$$
C_*=12+4\sqrt3.
$$
Five thresholds can approach this value arbitrarily closely. Every fixed finite set of ordinary thresholds gives a strictly larger lower bound, even when the estimator is nonlinear. Access to all thresholds with the same uniform error bound attains $C_*$. For comparison, the five fixed thresholds $0,1/4,1/2,3/4,15/16$ have exact small-noise gain $(180+140\sqrt3)/11$, about $38.41$. These statements concern bounded errors in population probabilities, allow arbitrary CDF estimates, and assume exact threshold placement.

## Endpoint coordinates

Put $a=1/2$, $b=\sqrt3/2$ and use the endpoint values
$$
(A,B,C,D,E)=\big(S(0),S(a-),S(a),S(b),S(1-)\big).
$$
The reading $S(1)=1$ is constant. Define
$$
k_0=(B-A)/a,\quad k_1=(D-C)/(b-a),\quad k_2=(E-D)/(1-b).
$$
In the notation of the [five-reading inverse](one-step-tolerance-inversion.md), direct substitution in the class table gives
$$
z=A,\quad v=C-B,\quad u=\tfrac32(k_0-k_1),\quad y=b(k_1-k_2),\quad x=k_2-\tfrac23u,\quad w=1-x-y-z-u-v.
$$
The normalized simplex has dimension five, and these equations give an affine inverse. Thus at any strictly positive law, every sufficiently small perturbation of the five endpoint values is realized by another probability law. On each of the three segments, the one-step reading is linear interpolation of the two endpoint values for that segment. The two limiting values participate only on their respective left intervals.

For $0\le t<a$ and $a\le t<1$ respectively, the three-pair probability becomes
$$
2t(k_0-k_1),\qquad
(a+t)(k_0-k_1)+(C-B)+\min(t,b)(k_1-k_2).
$$
At $1$ it equals one. Each of these expressions gives coefficients on the endpoint coordinates. The sum of their absolute values is convex on each affine piece. Its supremum therefore occurs at an endpoint or a one-sided limit. Substitution gives the following values.

| $t$ | $0$ | $a-$ | $a$ | $b$ | $1-$ | $1$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Sum of absolute coefficients | $0$ | $6+2\sqrt3$ | $8+2\sqrt3$ | $8+6\sqrt3$ | $12+4\sqrt3$ | $0$ |

At $1-$ the signs are $(-,+,+,+,-)$. For example the coefficients there are $-3,2,1/(b-a),1-1/(b-a)+b/(1-b),-b/(1-b)$. Hence endpoint errors bounded by $\varepsilon$ give uniform curve error at most $C_*\varepsilon$. For observations at every threshold, use the actual values at $0,a,b$ and the left limsup of the observations at $a,1$. Since the true left limits exist, both resulting endpoint errors satisfy the same bound even when the noise oscillates. A reconstruction taking values in the space of CDFs can clip to $[0,1]$ and take a running supremum, followed by right limits on $[0,1)$ and the value one at $1$. These operations preserve the uniform error bound about the true CDF.

## Five ordinary thresholds

For $0<d<\min(a,1-b)$ take $0,a-d,a,b,1-d$. Extrapolation from $0,a-d$ to $a-$ and from $b,1-d$ to $1-$ recovers both missing limits exactly on noise-free data. With bounded errors the two extrapolation factors are $1+2d/(a-d)$ and $1+2d/(1-b-d)$. The resulting uniform amplification is at most $C_*$ times the larger factor and tends to $C_*$ as $d$ tends to zero.

For a matching lower bound, start at a strictly positive law and perturb its endpoint coordinates by opposite multiples of $e=(-1,1,1,1,-1)$. At every ordinary threshold the one-step difference from the midpoint has magnitude at most the size of the multiple because interpolation is a convex combination. The midpoint observations are therefore compatible with both perturbed laws for multiples $\pm\varepsilon$, for all sufficiently small $\varepsilon$. Their three-pair curves differ in supremum norm by $2C_*\varepsilon$ as seen at $1-$. At least one error exceeds or equals $C_*\varepsilon$ for any estimator.

For a fixed finite design, decrease the last entry of $e$ to $-1-\eta$ with $\eta>0$ sufficiently small. Every design point strictly between $b$ and $1$ originally gave an interpolated value strictly between $-1$ and $1$. Finiteness preserves all these inequalities for a common $\eta$. At and below $b$ the direction is unchanged, and at $1$ the response is constant. The perturbed response at $1-$ increases by $\eta b/(1-b)$. Opposite sufficiently small perturbations of the same interior law now give a worst-case ratio at least $C_*+\eta b/(1-b)$. The slack can depend on the design. This proves strict nonattainment for every fixed finite set and the sharp infimum for five thresholds.

The [symbolic replay](tolerance-error-amplification.py) obtains both gains from the six conditional laws. For any invertible matrix $M$ of five ordinary measurements on the five free weights, let $J$ contain the target rows at $a-,a,b,1-$. The largest absolute row sum of $JM^{-1}$ is the exact small-noise gain. Linear reconstruction achieves the upper bound. The signs of a maximizing row specify opposite perturbations of the measurements, and invertibility gives their corresponding perturbations of an interior law. This yields the lower bound against any estimator. Applied to the stated rational design it gives the value in the opening paragraph.
