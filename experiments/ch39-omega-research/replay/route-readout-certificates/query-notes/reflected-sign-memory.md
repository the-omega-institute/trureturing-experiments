# Which readout equates a one-step route and a two-step route with reflection memory?

At each gate step independently draw a positive zero occurrence, with the two prime-clock labels read on the same occurrence. A sign $\sigma$ reverses both labels together. For two steps use a joint law of $\sigma,\tau\in\{-1,1\}$ independent of the positive draws, with fair marginals and correlation $c=\mathbb E[\sigma\tau]\in[-1,1]$. The orientation is repeated with probability $(1+c)/2$. The sign can persist while the positive ordinate is redrawn. This experiment has the same one-step law at every $c$.

## Return differences

Use the four-level channel blocks of [the paired-ordinate spectrum](paired-ordinate-return-spectrum.md). In each of the three nonconstant blocks let $A$ denote the *positive*-ordinate mean and decompose it as $A=S+D$, with $S=(A+A^\top)/2$ and $D=(A-A^\top)/2$. For fixed sign the average block is $S+\sigma D$, since reflection inverts the sampled gate. Its one-step mean is $S$. Independence of positive draws and fairness of both signs make the two-step mean $S^2+cD^2$ even when $S$ and $D$ fail to commute. The mixed terms have zero expectation. As $\operatorname{tr} S=0$, the increase in the trace of this block is
$$
\operatorname{tr}(S^2+cD^2)-\operatorname{tr}S=\|S\|_F^2-c\|D\|_F^2 .
$$
Thus a Bell return adds this expression over all three blocks and divides by 16. The twelve-real-ray return uses the nine-dimensional block only and divides by 12. Both are terminal tests of the same history. For a measured block set with nonzero total skew norm the cancellation correlation is the ratio of total symmetric to total skew squared norm and is attainable precisely when the ratio is at most one. With zero skew norm there is no dependence on $c$.

## Exact equality in one instrument

Read the 10,000 positive records in Odlyzko's zeros1 table at bases 2 and 3, with the same hash, interval radii, bin order, and strict boundary checks as in the paired spectrum. Let $\Delta$ be the return probability at two steps minus that at one step. In the finite model the three blockwise squared skew norms, in order left, right, and joint, are $(153,183,1819)/25000000$. Together with the exact symmetric norms this gives
$$
\Delta_{\rm Bell}(c)=\frac{522973-2155c}{400000000},\qquad
\Delta_{\mathbb R}(c)=\frac{1705-1819c}{300000000}.
$$
The Bell return is strictly larger after two steps for every admissible correlation. The real average returns coincide at exactly $c=1705/1819$, or probability $1762/1819$ of repeating the sign. At that value the Bell difference is $236903403/181900000000$. Preparing and projecting back onto the single real coordinate ray $e_0$ also distinguishes the depths, by $83801927/45475000000$. For this last check set $v_{ij}=\delta_{ij}$. Orthogonality of the nine bilateral traceless symmetric basis matrices gives the return difference $v^\top(S^2+cD^2-S)v/4$ on the joint block. This witness locates the failure of identifiability in averaging the twelve readouts. It occurs already with rational real preparations and needs no external quantum reference. Equality of these averaged endpoint probabilities alone gives no clock or elapsed proper time.

At each fixed Fejér order, the fixed-base Landau theorem makes every leading marginal perturbation symmetric and kills every leading mixed frequency. Thus the skew blocks divided by $H/N(H)$ tend to zero. Uniformly for bounded $c$, the successive height-then-resolution limits of the squared-scale Bell and real return differences remain the ones computed for fair independent signs. The finite correlation at which the real difference changes sign need not be a universal clock parameter.

Run <code>python3 reflected_sign_memory.py zeros1</code> using python-flint. The program verifies the positive and reflected bin assignments, recovers each block by integer counts, recomputes both rational affine functions, and evaluates the single-ray witness.

## Keeping one bit of the preparation label

Choose the coordinate rays in order $e_0,e_1,e_2,e_3$, then the eight trigram rays in lexicographic order, numbering all twelve from 0. For each ray $q$ form $v(q)_{ij}=q^\top T_{ij}q/(q^\top q)$ in the nine real symmetric axes. Its two-minus-one return difference is $x_q-cy_q$, with
$$
x_q=v(q)^\top(S^2-S)v(q)/4,\qquad y_q=-v(q)^\top D^2 v(q)/4 .
$$
The exact finite replay gives $|x_q|>y_q>0$ on all twelve rays. Thus the sign of each difference stays fixed for the full range $-1\le c\le1$. The positive class consists of indices $0,2,5,6,9,10$. Every individual ray distinguishes the depths even where their equal-weight aggregate gives the same return probability.

For equal depth priors and an observed preparation label together with the return bit, the optimal success is $1/2+\sum_q |x_q-cy_q|/24$. Keeping just the preparation bit marking membership in the positive class gives exactly the same success,
$$
\frac12+\frac{590131-643c}{1200000000}.
$$
To implement the test, guess depth two on a positive-class return or a negative-class nonreturn. On the two complementary outcomes guess depth one. Among deterministic partitions into at most two classes this one is unique up to renaming: mixing two strictly opposite signs loses total variation by the strict triangle inequality. At $c=1705/1819$ the averaged return alone gives success $1/2$, while this one bit gives advantage $178725329/363800000000$. Uniformly over $c$ its advantage is at least $12281/25000000$. This optimum concerns the fixed twelve-ray experiment and its binary return measurements. Other input choices and measurements define a different optimization problem.

Run <code>python3 conditional_returns.py zeros1</code> to verify all twelve signed lines and the two-class decision.
