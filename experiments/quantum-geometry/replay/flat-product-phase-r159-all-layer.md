# A 279-shot all-layer policy through 49.25369788 ppm

Fix a fixture \((x,y,c,z)\in\{-1,1\}^4\) with class \(xycz\). The
controller may choose among all 25 midpoint settings on each fresh,
unfiltered copy. For each paid shot, condition on the fixture, the
actual setting and the entire accessible past. The joint distribution
of the 25 fine reports may be any row within half-\(L^1\) distance \(r\)
of the Born row. The adversary can retain private memory throughout
the experiment. Error is the supremum over admissible laws and across
the 16 fixtures, with target \(1/20\). The displayed ppm values are
\(10^6 r\).

The paid-shot cap is exactly 279 on `[0,49.25369788]` ppm. The
adjacent probe at 49.25369789 ppm crosses the threshold for this upper
certificate and leaves the physical minimax cap unresolved there.

The independent R160 count-capacity converse excludes cap 279 at
52.36218270036 ppm under the same model. It uses the pinned R131 prefix
donor and recipient support, a common 277-report reference tree with
the minimum of the two arm weights, and the six count strata of a
two-shot suffix. At that radius its lower risk bound exceeds `1/20`
by a quantity in `[72744285567340,72744285567341]/10^30`.
TV-ball nesting and the independent 280-shot policy with upper risk
`499999725/10^10` at 104.49 ppm give exact minimum 280 on
`[52.36218270036,104.49]` ppm. The interval
`(49.25369788,52.36218270036)` ppm remains open. The all-layer checker
establishes the 279 interval. The 280 interval uses these separate
policy and converse replays.

## Frozen controller

The six signed scores track \(x,y,xc,yc,c,z\). They start at zero.
A fine report in a monitored rectangle contributes \(-uv\), where \(u,v\)
are the port signs. An axis freezes at absolute cap. The ordered caps
are \((14,14,14,14,5,14)\). Settings \((4,0),(2,3),(1,2),(0,0),(0,1),(3,4)\)
monitor axes \((0,1),(2),(3),(),(4),(5)\), respectively, using zero-based
indices. Each of the 279 actions costs one shot, including idle.
At the terminal score the independent final coin votes for class \(+1\)
with probability \((1+v)/2\). For each of the eight phase fixtures, use
the product of its five score likelihood factors as its surrogate
weight. A factor at absolute score \(k\) is \(A_e^k\) for agreement
with the fixture or \(B_e^k\) for disagreement, with
\(A_e=2\cdot 10^9(14/125)-d_e\), \(B_e=2\cdot 10^9(6/125)+d_e\),
and \(d_e=50000\) on the shared axes and \(100000\) otherwise.
The phase margin is the weighted mean of the phase class sign
\(xyc\). Multiply the margin's absolute value by 10000, clip to one,
round down to the \(2^{-40}\) grid, and restore the margin sign.
Multiplication by the sign of the \(z\) score gives \(v\).

At the fixed generation radius \(a=54139953/2^{40}\), the R127
surrogate-weighted selector uses the previous certified continuations to
overwrite the planner's choice on each of the 279 remaining-time layers.
The table is fixed by forward construction in remaining time. Every
stored continuation uses its layer's chosen action in the integer
recurrence. The action bytes are hashed with SHA-256 in increasing
remaining time, then increasing orbit representative index. The table
has \(279\cdot 7347990=2050089210\) entries. The computation ranges over
225622639 oriented score states and 7347990 representatives.

The selector stores surrogate fixture weights in binary32 and
accumulates action scores in binary64. It replaces the planner's
choice only for a strict improvement above \(0.02\) in integer value units. The reference native build
uses GCC 12.2.0, the x86-64-v3 target, contraction enabled and OpenMP.
The checker binds the observed action table identity, source bytes and
native transcript. A different action digest needs its own frozen-policy
certificate. The compact checker recomputes the extension and validates the native
anchor receipt. Recomputing the anchor recurrence and the action
digest takes the native run.

## Exact certification at the anchor

The audit checks 400 fixture-setting Born rows, 10000 fine masses and
512 live-axis projections. Every fine mass is at least \(3/125\). If
\(k\) selected axes are live, the oriented successor row has stay mass
\((125-20k)/125\), aligned mass \(14/125\) and anti-aligned mass \(6/125\)
per live axis. Each nonempty projected coordinate has mass at least
\(6/125\).

At fixed fixture, average the conditional raw laws over histories with
the same time and score. The selected setting and the map from reports
to successors are constant within the average. The TV ball is convex,
so the averaged row is admissible. Induction preserves the score law at
each time and hence preserves the terminal error. Choose the nominal
row at unreachable states. Every admissible averaged row can also be
used directly as a full-history kernel. This gives the same extremal
risk even with private memory and arbitrary accessible-history
dependence subject to the conditional bound.

For a fixed continuation \(V\) evaluated on the successors of the fine
labels, the smallest expected signed correct vote is
\[
 p\cdot V - r(\max V-\min V).
\]
The TV inequality gives the lower bound. For \(r<3/125\), transferring
\(r\) from one maximizing fine label to one minimizing fine label
attains it. When all values coincide any row attains it. The fixture
characters act by sign flips on the six scores. The action key and
pair-swap flag are invariant under fixture flips, and the vote
transforms by the class character \(xycz\). Orientation by the true
fixture turns a signed correct vote into the same continuation and
the same projected row in every fixture. Therefore the root signed
correct vote is identical in all 16 fixtures.

The exact terminal vote lies on the \(2^{-40}\) grid. At each fixed
action the integer recurrence floors the nominal expectation,
subtracts a ceiling of the TV penalty, and clips at the valid lower
bound \(-1\). Monotonicity and sup-norm nonexpansion of the minimum-row
operator give a cumulative underestimation of at most \(2h\) grid
units after \(h\) layers. For root integer \(J=989560719627\), the
worst-fixture error at \(a\) is enclosed by
\[
 \left[\frac{2^{40}-J-558}{2^{41}},\frac{2^{40}-J}{2^{41}}\right]
 =
 \frac{[109950907591,109950908149]}{2199023255552}.
\]
The strict test \(10J>9\cdot 2^{40}\) holds. R159's independently
regenerated canonical 64-layer R127 control has interval
\([109951199346,109951199904]/2199023255552\) at the same radius.
The intervals certify a strict risk difference between the two
controllers.

## Extension of that same table

At a target \(r\), apply the time-and-score averaging above and project
to the nonempty successor cells. The projected row is \(p+r d\), where
\(d\) is a convex combination of zero and unit transfers \(e_i-e_j\).
This follows by pairing the positive and negative parts, whose masses
are each at most one. Sample these directions independently for all
time-score entries. Each entry occurs at most once along a path, so
this mixture of deterministic direction tables reproduces the target
law. Fix any one direction table. For a nonzero direction, use the
ternary source \((m+t,m-t,1-2m)\) with \(m=6/125\) and decoder rows
\[
 e_i,\quad e_j,\quad \frac{p-m e_i-m e_j}{1-2m}.
\]
The projected mass floor makes the rows stochastic. For zero direction,
use \(p\) for every source letter. The decoded row is \(p+t d\) and
can be lifted to fine labels by moving \(t\) between representatives
of its donor and recipient cells. Their Born masses are at least
\(3/125\). These same decoders therefore give admissible laws at
\(t=0,a,r\). Conditional expected error \(b(w)\in[0,1]\) for each ordered
279-letter word \(w\) is independent of \(t\), including the fixed
controller and its terminal coin. Write \(P_t\) for the product law.

The native certificate gives \(E_{P_a}b\le B=109950908149/2^{41}\).
At zero radius the score likelihood ratio for opposite edge signs is
\((7/3)^{S_e}\). Stay and freeze factors in score histories are
fixture-independent, so the scores are sufficient under the nominal
law within this geometry. The authenticated nominal planner has grid
reliability \(967255345/Q\) with \(Q=2^{30}\). It rounds down at most
four hit masses and assigns the remainder to stay. The exact stay
mass is at least \(17/25\), so each exact component dominates its
rounded counterpart times \(\beta=17Q/(17Q+100)\). Terminal floor
and Bellman roundoff cost at most \(1/(2Q)\) per layer in risk units.
The nominal capped Bayes risk is therefore at least the downward
rounding of
\[
 \beta^{279}(Q-967255345-280)/(2Q)
\]
to units of \(10^{-14}\), namely \(L=4958642471569/10^{14}\).
The all-layer controller's nominal risk equals its uniform-prior risk
at every fixture by equivariance, so \(E_{P_0}b\ge L\).

For every nonnegative rational \(\lambda,\mu\), the risk at \(r\)
is bounded by
\[
 \lambda B-\mu L +\sum_w(P_r(w)-\lambda P_a(w)+\mu P_0(w))_+ .
\]
This follows by expanding \(E_{P_r}b\) and bounding each residual
contribution by its positive part. The same bound survives mixing
direction tables. Equal-count words have multiplicity
\(\binom{279}{i}\binom{279-i}{j}\). The checker counts all 39340
cells, including 35184 strictly positive residual cells at each
probe. The bounds and their strict signs are evaluated by integer
arithmetic.

| Radius in ppm | Upper certificate floor and ceiling in units of \(10^{-20}\) | Strict comparison with \(1/20\) |
| --- | --- | --- |
| 49.25369788 | \([4999999999993135811,4999999999993135812]\) | Below |
| 49.25369789 | \([5000000000001589329,5000000000001589330]\) | Above |

Nesting extends the passing upper bound to every smaller radius.
The full-fine-history nominal 278-shot lower bound
\(2276575517214829069/45515100937101770752>1/20\) covers every
admissible radius because all the TV balls contain the nominal law.
Ignored-shot padding extends the obstruction to all smaller caps.
Together these prove the closed 279 interval.

## Replay

From the lab root with the prior replay supports present, use Python
3.9 or newer with assertions enabled.

```sh
replay=experiments/quantum-geometry/replay
python3 -IBS "$replay/flat-product-phase-r159-all-layer.py" --cross-check
```

The optional polynomial check recomputes the count masses from an
exact adjacent-coefficient recurrence for each trinomial power. The checker SHA-256-pins the R128 Born-row
support, the full-law audit, the R111 nominal transcript and exit,
the R119 capped nominal transcript and exit, and the new native
source and transcript.

To regenerate the captured native replay in scratch, use a
64-bit GCC/OpenMP environment with OpenSSL libcrypto headers and
roughly 8 GiB of working memory. Set `out` to a writable scratch directory.

```sh
g++ -O3 -march=x86-64-v3 -ffp-contract=fast -std=c++17 -fopenmp -Wall -Wextra -Werror \
  "$replay/flat-product-phase-r159-all-layer.cpp" -lcrypto -o "$out/r159"
OMP_NUM_THREADS=12 OMP_PROC_BIND=spread "$out/r159" > "$out/r159.txt"
python3 -IBS "$replay/flat-product-phase-r159-all-layer.py" --capture "$out/r159.txt"
```

The result applies to a finite conditional-TV model of the experiment.
Experimental use requires the conditional row bound on the joint fine
reports at the actual setting and history. A marginal or pooled
calibration alone cannot establish that premise.
