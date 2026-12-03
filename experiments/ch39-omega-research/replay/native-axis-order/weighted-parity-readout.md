# A finite calibrated sample distinguishes the signed orthogonality counts

Choose finitely many distinct positive zeta ordinates and assign fixed positive weights of total mass one. Return one weighted triple-orthogonality frequency. A calibrated reading gives the same value for any two rays with the same ordered counts $(n_+,n_-)$ of incident cube-vertex classes. At each selected ordinate allow an independent height displacement up to $A$, requiring the reading to hold for every allowed displacement. At any fixed $0\le A<\pi/(4\log13)$ one can arrange the sharp minimum separation **$3/272$** between different ordered counts. Thus an additive readout error strictly below $3/544$ permits certain recovery. This is an experiment with selected nodes and prescribed weights. [Signed count spectrum](parity-spectrum.md) · [Available stable zero-ordinate boxes](https://github.com/the-omega-institute/trureturing-experiments/blob/46cdd607c97fb952e98416cdfd089d88c4b3f09c/experiments/ch39-omega-research/replay/native-axis-order/unrestricted-zero-offset.md)

A ray can isolate each individual active class. Hence calibration forces every positive-parity class to have the same total mass $a$, and every negative-parity class to have the same total mass $b$. There are 16 of each. An inactive node contributes no success. At optimum $16(a+b)=1$ since rescaling the active masses increases every gap when there is positive inactive mass. Put $t=a/(a+b)$; exchanging the two labels allows $1/2\le t\le1$. In units of $1/16$ the possible readings are $kt+l(1-t)$ for the 14 ordered signatures $(k,l)$ in the signed count spectrum. If $t=10/17$, these readings, in units of $1/272$, are
$$
0,7,10,14,17,20,24,27,42,60,72,81,84,120 .
$$
Their smallest gap is three units.

For sharpness the table gives pairs of legitimate signatures whose readings differ by at most $3/17$ in the rescaled units over the indicated interval. The intervals cover $[1/2,1]$, with strict overlap except at $10/17$. At that point the first two pairs both have exactly this gap. On the interior of each displayed interval the respective gap is strictly smaller. Thus the weights $a=10/272,b=7/272$ are unique up to exchanging the two classes. Midpoint ambiguity between adjacent readings proves the strict noise threshold.

| Pair of signatures | Interval |
|---|---|
| $(0,1),(1,0)$ | $[7/17,10/17]$ |
| $(0,12),(6,3)$ | $[10/17,52/85]$ |
| $(0,2),(1,0)$ | $[31/51,37/51]$ |
| $(0,6),(2,1)$ | $[82/119,88/119]$ |
| $(0,6),(2,0)$ | $[99/136,105/136]$ |
| $(0,6),(1,2)$ | $[13/17,71/85]$ |
| $(0,0),(0,1)$ | $[14/17,20/17]$ |

**Implementation on actual ordinates.** The six-prime equidistribution argument supplies arbitrarily many $A$-stable representatives of each class for every fixed subcritical $A$. Assign one representative per class its weight $a$ or $b$ to obtain a 32-node rule. All 32 classes must carry positive mass to achieve the optimum, so 32 is the minimal weighted support. With equal weights the number of nodes must be a multiple of 272 since $7/272$ is in lowest terms. Exactly 272 suffice by taking ten distinct representatives of every class of one parity and seven of every class of the other. Any unstable active node of positive weight could be displaced alone, making its isolating ray fail there while all other nodes stay fixed.

For the 272-node rule the exact shortest prefix is **2,026** at $A=0$ and **2,421** at $A=1/100$ when either optimal parity assignment is allowed. At zero error the positive-heavy assignment first fits at index 2,132 and the negative-heavy one at 2,026. At error $1/100$ the corresponding indices are 2,421 and 2,504. The program encloses each positive ordinate and the distances to all twelve cuts, exhausts every class quota, and checks the first prefix for each assignment. Every audited candidate is strictly inside or strictly outside the requested margin. The positive-tie convention introduces no undecided boundary in these four counts. [Weighted-gap and zero-prefix certificate](weighted-parity-readout.py)

## Two separately weighted observations

If a second calibrated observation is available, use positive-parity classes in the first observation and negative-parity classes in the second. Select one ordinate from each of the 16 classes in that observation and assign equal weights $1/16$. The two readings are exactly $n_+/16$ and $n_-/16$ for all admissible displacements. Rounding the two rescaled values recovers both counts when each absolute reading error is strictly below $1/32$. At the boundary the empty and single-positive signatures cannot be distinguished with certainty, even by adaptively choosing arbitrarily many calibrated weightings. At each query their true readings are zero and $a$, where normalization forces $0\le a\le1/16$. Returning the midpoint is within $1/32$ of both. Thus the sharp thresholds are $3/544$ for one query and $1/32$ for two or more.

The two observations use 32 distinct ordinates in total. To guarantee distinction from the empty signature, every active class must have a representative somewhere along the empty signature's observation path. Otherwise its isolating ray gives the same transcript. Thirty-two distinct class representatives therefore attain the support minimum, even among adaptive noiseless protocols. With zero height error the 16 positive classes first all appear by index 294 and the negative ones by 384. At independent height error $1/100$ the earliest fully stable prefixes for the separate positive and negative observations are 562 and 384. The [prefix replay](weighted-parity-readout.py) checks these four minima in addition to the 272-node rules.

The [strict arithmetic proof](OmegaParityReadout.lean) uses the 14 ordered count pairs and the natural-number score $10n_++7n_-$. Every two different count pairs have scores at distance at least three, and the two singleton classes have distance exactly three. Lean 4.35.0 checks the [two-root replay](ReplayParityReadout.lean) with 105 transitive declarations in a fresh kernel, with zero axioms. The enumeration of the real-ray domain, the choice of optimal weights and the bounds on errors use the deductions above and the linked geometric and interval results.
