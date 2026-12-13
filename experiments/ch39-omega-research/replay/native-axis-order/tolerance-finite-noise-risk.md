# Tolerance-curve recovery with errors of any size

In the [six-class word experiment](haar-ray-angular-tolerance.md), fix an arbitrary joint law on the word addresses, draw a word and an independent Haar starting ray on each run, and use that same word for both applications. For each of five fixed thresholds one observes the population one-step probability with error at most $\varepsilon$. Measure loss by uniform distance to the true three-pair CDF. The estimate may be any CDF. In the order used by the [five-reading inverse](one-step-tolerance-inversion.md), write the weights as $x,y,z,u,v,w$.

Put $a=1/2$, $b=\sqrt3/2$, $k=b/(1-b)$, $N=6+k$, $G=6+2k$, and $h=2\varepsilon$. The infimum worst-case loss over five ordinary inclusive readings is
$$
R_*(\varepsilon)=\tfrac12\min\{Gh,\ b+(6-5b)h,\ 1\}.
$$
For $0<h<h_1=1/(7+2k)$, finite threshold designs approach the infimum. For $h_1\le h\le h_2=1/N$, the three readings at $0,a,b$ attain it. At $h\ge h_2$, a fixed CDF already achieves loss $1/2$. At zero noise the explicit five-reading inverse is exact. The extremal weight distributions in the lower bounds are all realizable by choosing one word address in each supported class.

## Comparing two laws at the same observations

Two conditional response vectors with coordinate differences at most $h$ can produce their common midpoint reading under errors of modulus $\varepsilon$. The triangle inequality then gives half their target separation as a lower bound. Conversely, fix any feasible observed data and take the pointwise midpoint of the upper and lower envelopes of its compatible target CDFs. Each envelope is nondecreasing. All candidate curves have a common finite knot list, inclusive endpoint conventions and bounded slopes between knots. Hence each envelope is right continuous, and their midpoint is a CDF. This gives half the largest compatible target separation as an upper bound. The target separation reaches its supremum on the four rows $J$ evaluated at $a-,a,b,1-$, since differences are affine between knots and vanish at zero and one.

For a lower bound valid for every design, bound the difference of *all* one-step probabilities by checking the five endpoint values $0,a-,a,b,1-$. The following pairs $p,q$ are ordered by $x,y,z,u,v,w$.

| $h$ | $p$ | $q$ | $T_p(1-)-T_q(1-)$ |
| --- | --- | --- | ---: |
| $0$ | $(0,0,0,0,0,1)$ | $(0,0,0,0,0,1)$ | $0$ |
| $h_1$ | $(0,2kh_1,0,6h_1,0,h_1)$ | $(Gh_1,0,h_1,0,0,0)$ | $Gh_1$ |
| $h_2$ | $(0,kh_2,0,6h_2,0,0)$ | $(1-h_2,0,h_2,0,0,0)$ | $1$ |

At $h_1$ the five endpoint contrasts are $h_1(-1,1,1,1,-1)$. At $h_2$ they are $h_2(-1,1,1,1,0)$. Interpolating each whole law between successive rows preserves positivity and normalization. Their contrasts stay within $h$ and the target difference linearly interpolates the last column. Its chord on $[h_1,h_2]$ has intercept $b$ and slope $6-5b$. For larger $h$ the last pair remains feasible.

## Three observations in the middle regime

Write $M$ for the three one-step coefficient rows at $0,a,b$, before dropping the sixth class. For rows $J_i$ in the order $a-,a,b,1-$ choose these coefficients on the three observations:
$$
L_1=(0,0,0),\quad L_2=(-a,1,0),\quad L_3=(b-1,0,1),\quad
L_4=(-3(1-b),3/2-b,3/2-b).
$$
Subtract $L_i M$ from each target row. Direct substitution of the six class probabilities gives the following maximum possible range of the residual entries and the exact coefficient norm.

| Target row | Upper bound on residual range | $\|L_i\|_1$ |
| --- | ---: | ---: |
| $a-$ | $2/3$ | $0$ |
| $a$ | $a$ | $3/2$ |
| $b$ | $b$ | $2-b$ |
| $1-$ | $b$ | $6-5b$ |

For a difference of probability laws, integrating a row contributes at most its range in absolute value. The observation term contributes at most $h\|L_i\|_1$. Every row therefore contributes at most $b+(6-5b)h$. The envelope estimator gives the second loss bound. The unrestricted probability range gives the bound one on separation. The [sharp linear recovery result](tolerance-error-amplification.md) gives the first bound in the limit of five thresholds approaching $0,a-,a,b,1-$.

To see strict nonattainment by any finite design for $0<h<h_1$, use the first-branch contrast $h(-1,1,1,1,-1)$ in endpoint coordinates. Its positive and negative masses in weight coordinates both equal $(G+1)h<1$. Decrease the last endpoint coordinate slightly, keeping the other four fixed. At every sampled point strictly between $b$ and $1$ the original contrast was strictly above $-h$. A single sufficiently small decrease preserves that bound at all finitely many points. At $1$ the response is constant. Continuity keeps the positive mass below one. Add common mass to the positive and negative parts to produce probability laws. Their target separation at $1-$ strictly increases because the coefficient on the last endpoint is $-k$.

## Requiring a realizable estimate changes the loss

At $\varepsilon\ge1/2$, the reported value $1/2$ at every selected threshold is compatible with every law. If the estimate must itself be one six-class mixture, the optimal loss here is $8/15$. Indeed any mixture estimate of radius $r$ about all target curves must satisfy $u+y+v\le r$ at $1-$, $T(a)\ge1-r$ at $a$, and $2u/3\ge2/3-r$ at $a-$. Because $T(a)\le u+y+v-u/3$, these inequalities force $r\ge8/15$. The weight vector $(0,0,0,1/5,1/3,7/15)$ attains $8/15$ against all six extreme laws by the four endpoint tests. Convexity extends this bound to every law. For an arbitrary CDF estimate the optimum in this regime is $1/2$ as above.

The [exact replay](tolerance-finite-noise-risk.py) checks both extremal pairs, the dual bounds and the realizable center against the original class rows.
