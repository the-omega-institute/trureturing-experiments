# Hard budgets for adaptive phase readout

Use the calibrated 16-state sign-switch family, independently prepared
copies of one fixed unknown state, and the full labelled outcomes.
A setting may depend on earlier outcomes and on private randomization.
A hard budget counts all measured copies. The aim is worst-state
PPT/NPT error strictly below \(1/20\).
[State, calibrated law and fixed experiments](flat-product-phase-confidence.md)

The conditional score-TV refinement gives the exact 279-copy minimum on
the restricted band from 52.793959796132 to 52.8 ppm.
[Conditional score-TV certificate](flat-product-phase-score-tv.md)

The minimum is exactly 312 on either of the two triangle menus.
With all 25 settings available, the minimum is **279**. The full
labelled experiment has worst-state error above \(1/20\) at 278 copies.
A feedback policy reaches worst-state error below \(1/20\) at 279.
The proof uses the exact calibrated label laws and counts every shot,
including when the chosen setting gives no score change.

Under arbitrary conditional joint TV, the
[switched policy](#switched-joint-tv-continuation-through-4923212989-ppm)
gives the exact minimum of **279** throughout the closed interval from zero
to 49.23212989 ppm. The [full-history converse](#full-history-joint-tv-converse-at-52384866-ppm)
gives the exact minimum of **280** on the closed interval from
52.384866 to 104.49 ppm. The intervening open interval has width
3.15273611 ppm.

## The 312-copy triangle policy

Use any of the two triangles. Score its active edge on each shot
with \(-uv\) in the selected rectangle and zero elsewhere. Keep
its running sum until its magnitude reaches 12, then freeze it.
At each shot measure an edge of smallest current magnitude,
breaking ties in a fixed order. Once all three scores are frozen,
pad to 312 shots and ignore the extra outcomes. Decide by the
product of the three final score signs, with a fair draw at a tie.

For a positive edge the oriented score increments \(-1,0,+1\)
have weights \(6,105,14\) over denominator 125. Conjugating
the labelled outcomes within each rectangle by its true edge
sign sends all states to the same oriented law. The allocation
uses only magnitudes, so this relabelling preserves the schedule
and the loss distribution. The replay propagates the oriented
integer score law and gives worst-state error in
\[
 \left(499539231618464/10^{16},\ 499539231618465/10^{16}\right).
\]

## A finite lower-bound calculation

On either triangle, the uniform prior gives three independent
fair scored signs and a fourth independent nuisance sign.
The likelihood along any realized adaptive history factors by sign.
Each labelled outcome has at most one sign-dependent factor and
the policy probability of the realized action is common to all
hypotheses given that history. The nuisance sign contributes no
information about class parity. Its posterior also has no effect
on the next scored increment. The signed score sum \(S\) for an
unrevealed sign gives posterior odds \((7/3)^S\). The magnitude
of the posterior mean of the class equals the product of the
three magnitudes of the sign posterior means.

For a lower bound, enhance the experiment by revealing a sign
when its score first reaches magnitude 12. Hold its coordinate
at 12 thereafter. The oracle can simulate future labels about
that known sign without changing the law of any unrevealed sign.
When a setting has two active scored rectangles their hits are
mutually exclusive, so this simulation still uses the observed
rectangle information. A randomized original policy can therefore
operate with the enhanced information and reproduce its old
transcript. The minimum Bayes risk of the enhanced experiment
is a lower bound on the original worst-state risk.

The oracle has a finite sufficient state \(s\in\{0,\ldots,12\}^3\).
Write \(p_j=7^j+3^j\), and \(q_j=7^j-3^j\) except \(q_{12}=p_{12}\)
for a revealed sign. If a score is frozen without revelation,
use the usual \(q_{12}\). Set
\(F_0(s)=\prod_i q_{s_i}\).
At \(k\) remaining copies, \(F_k(s)\) is the maximal conditional
mean absolute posterior parity scaled by \(125^k\prod_i p_{s_i}\).
For a setting monitoring the unfrozen coordinates \(U\), the scaled
action sum is
\[
 (125-20|U|)F_{k-1}(s)
 +\sum_{i\in U:s_i=0}4F_{k-1}(s+e_i)
 +\sum_{i\in U:s_i>0}
   \bigl(2F_{k-1}(s+e_i)+42F_{k-1}(s-e_i)\bigr).
\]
The coefficients follow by multiplying the predictive weights
by the likelihood masses before cancelling. At a positive
magnitude \(j\) the outward weight is \(14\cdot7^j+6\cdot3^j=2p_{j+1}\)
and the inward weight is \(6\cdot7^j+14\cdot3^j=42p_{j-1}\).
At zero the outward and inward outcomes both increase magnitude.
Each monitored rectangle has probability \(20/125\), which
gives the remaining stay weight. Taking the maximum over the
three single-edge actions gives the triangle recurrence.

At 311 copies the triangle oracle risk is strictly between
\(503934331725370/10^{16}\) and \(503934331725371/10^{16}\).
So 311 copies fail even with the extra information. A policy
with a smaller hard cap could be padded to 311 with ignored
outcomes. The finite lower and upper calculations therefore
give the same triangle budget of 312.

## A lower bound with all settings

Use the uniform eight-state prior restricted to \(g_2=g_3\).
Put \(x=g_2\), \(y=g_1g_2\) and \(z=\kappa g_1\) where \(\kappa\)
is the class sign. The three variables are independent fair bits,
and the class sign is \(xyz\). The observed edge signs are
\(s_{02}=s_{03}=x\), \(s_{12}=s_{13}=y\), \(s_{01}=z\) and
\(s_{23}=1\).

Setting \((4,0)\) observes \(x,y\) in mutually exclusive rectangles.
It can simulate the single-edge settings for either one by keeping
its score and independently sampling the requested full label
given that score. The other rectangle is included in the zero
score. A nonzero score has two equally likely target labels.
The 21 labels with zero score are uniform in the single-edge
target, so this resampling is independent of the state.
Setting \((3,4)\) gives \(z\) by itself. Settings with state-independent
laws can be reproduced with private randomness. Thus a policy
using the two actions can replicate any original 25-setting
policy on the restricted prior with at most the same hard cap.

Give the same oracle revelations in this two-action experiment
and apply the recurrence with actions \(\{x,y\}\) and \(\{z\}\).
At 244 copies its optimal Bayes risk is strictly between
\(502856934822988/10^{16}\) and \(502856934822989/10^{16}\).
This excludes every hard budget up to 244 in the unrestricted
full model. The stronger 278-copy exclusion is proved below.

## A 280-copy policy with late triangle selection

Before selecting a triangle, retain the scores for
\(x=s_{12},y=s_{03},z=s_{01}\). Setting \((4,0)\) monitors \(x,y\)
on disjoint rectangles and \((3,4)\) monitors \(z\). The other
two available actions try the companion settings \((1,2)\) and
\((2,3)\), which read \(a=s_{02}\) and \(b=s_{13}\), respectively.
A companion shot scoring zero leaves the choice open. A nonzero
selects the triangle \((x,z,a)\) or \((y,z,b)\) and initializes
the companion at magnitude one. After a choice keep only its
triangle and use the three single-edge actions. Freeze each
retained score at magnitude 12. At the 280-copy horizon use
final score parity, with a fair draw at a tie or absent choice.

Under the uniform prior either tuple \((x,y,z,a)\) or
\((x,y,z,b)\) consists of four independent fair signs. The sign
relations are \(b=axy\) and \(\kappa=xza=yzb\).
Before selection a zero companion score has probability \(105/125\)
independent of all signs, so both companions remain unmeasured in
the posterior. After selection the retained signs give a triangle
likelihood, and the other shared-setting edge can be discarded.

Let \(T_k\) be the selected-triangle value from the magnitude
recurrence above with frozen scores, without an oracle.
Let \(U_k(x,y,z)\) denote the value at three unselected magnitudes
with the same scaling \(125^k p_xp_yp_z\).
Here \(T_0(x,y,z)=q_xq_yq_z\) and \(U_0=0\).
Use the existing recurrence to evaluate the double and single
edge actions that keep the choice open. A companion action has
scaled value
\[
 \begin{split}
 105U_{k-1}(x,y,z)+2p_y T_{k-1}(x,z,1),\\
 105U_{k-1}(x,y,z)+2p_x T_{k-1}(y,z,1),
 \end{split}
\]
respectively. The nonzero hit has probability \(20/125\)
and replaces the dropped factor \(p_y\) or \(p_x\) by \(p_1=10\),
giving its coefficient. Maximize over the four actions, breaking
ties by the order \((1,2),(2,3),(4,0),(3,4)\). After selection
break ties by the retained score order of shared edge, edge 01,
and companion. These integer action tables define the policy
at each measured history.

For every physical state, orient each edge score by its true
sign for the analysis. The resulting increment law, including
the two exclusive hits of the shared setting, is the same at
all states. Magnitudes and first nonzero companion hits are
unchanged, and either selected triangle has class parity.
Thus the exact backward-prior value is the policy's worst-state
reliability. The replay also pushes the all-positive signed
outcome law forward through the action tables and obtains the
same value without posterior weights. It gives the 280-copy
error strictly between \(495363000907605/10^{16}\) and
\(495363000907606/10^{16}\). The earlier 245 lower bound uses the
eight-state oracle above.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-adaptive-hard-cap.py
~~~

## Exact minimum with all 25 settings

Write the six edge signs as \(x=s_{12},y=s_{03},b=s_{13},a=s_{02},
c=s_{23},z=s_{01}\). Then \(b=xc,\ a=yc,\ \kappa=xycz\).
The uniform prior makes \(x,y,c,z\) independent fair signs. The
setting \((4,0)\) has the two disjoint rectangles for \(x,y\). The
settings \((2,3),(1,2),(0,1),(3,4)\) score \(b,a,c,z\),
respectively. Each other setting gives uniform labels.
In a scored rectangle of sign \(t\), score \(\delta=-uv\) for the port
signs \(u,v\). Either value of \(\delta\) has two compatible labels,
each of weight \(5+2\delta t\) over denominator 125. Every rectangle
has total weight 20, and a label outside the scored rectangles has
weight 5. The replay reconstructs this law on all \(16\cdot25\cdot25\)
state, setting and label triples.

### Censoring bound for the full labelled policies

Keep the signed score \(S_e\) on each edge \(e\) until it reaches
magnitude \(B=14\). Subsequently return zero for every hit in that
edge's rectangle. Write \(C_n\) for the uniform-prior optimal error
in this censored experiment and \(R_n\) for the optimal error with all
raw labels.

A censored policy can simulate any given raw-label policy. It calls
the settings requested by the simulated policy and charges each call.
For a nonzero score increment it draws uniformly from the two
compatible labels. On zero it samples a compatible label using the
raw weights, substituting the boundary sign for each frozen edge's
true sign. The weight of the zero event is 125 less 20 per still
active rectangle in the chosen setting. Each substituted sign
preserves that weight. Until an edge first freezes at the wrong
boundary in the original process, the two histories can therefore
be coupled identically.

Fix a true state and an edge of sign \(t\). In the original process
follow its score up to its first boundary. With \(r=3/7\), the process
\(r^{t S_e}\) has conditional mean equal to its previous value at
every step. On a shot that contains the active edge,
\((14r+6/r+105)/125=1\), including the shared setting. Other shots
leave the process unchanged. At time \(n\) its value is at least
\(r^B\), and is \(r^{-B}\) on a wrong boundary reached by then.
The expectation is one, so the probability of this event is at most
\(3^B/(3^B+7^B)\). A union bound holds for any randomized adaptive
policy and any true state. Taking prior risks and infima gives
\[
R_n\ \ge\ C_n-\frac{6\cdot3^B}{3^B+7^B}.
\]

### Bellman certificate and feedback policy

Given the signed scores, the posterior factor for a state and edge
\(e\) is \(7^{|S_e|}\) when the score agrees with the state's sign
and \(3^{|S_e|}\) otherwise. Frozen scores retain the factor at the
boundary. The zero probabilities are independent of the true state,
so the posterior depends on the adaptive history through these
scores. The uniform prior and transition law are invariant under
sign flips generated by independent changes of \(x,y,c,z\), with
the same flips on the observed scores. The first five scores also
admit simultaneous swaps of \(x,y\) and \(b,a\) with the companion
settings swapped. The computation sorts the magnitude pairs
\((|S_x|,|S_b|)\), \((|S_y|,|S_a|)\), and retains the sorted score
signs modulo the eight physical flips on the first five edges.
It retains the independent magnitude \(|S_z|\).

The terminal value is the magnitude of the posterior mean of
\(\kappa\). A continuation maximizes the conditional expected
next value. It uses up to four exclusive score updates. Each has
probability \((6+8p)/125\), where \(p\) is the posterior probability
that the update agrees with the true edge sign. The remaining mass
stays at the same score. The replay uses integer units of
\(Q=2^{26}\). It rounds each hit probability down, assigns the
remainder to the stay event, and floors the terminal and continuation
values in these units. For values in \([0,1]\) the expectation changes
by at most \(4/Q\) from changing the transition, and the continuation
rounding costs at most \(1/Q\). The error after \(h\) steps is at
most \((5h+1)/Q\) by the sup norm contraction, both for the optimum
and for the rounded maximizing policy. All weighted integer partial
sums have absolute value at most \(Q^2=2^{52}\).

For the upper bound, use caps \((12,12,12,12,4,13)\) in
\((x,y,b,a,c,z)\) order. Choose the first maximizer of the rounded
recurrence in canonical order shared, \(b\), \(a\), idle, \(c\),
\(z\), then undo the pair swap on the selected setting. Idle can use
the uniform setting \((0,0)\). Update the actual signed scores and
decide from the sign of the actual posterior class mean at time 279,
with a fair coin on zero. The physical sign flips preserve the
canonical states and action order, and transform the final decision
and true class by the same sign. Every true state therefore has the
same error as the uniform-prior error.

At 278 the rounded recurrence with six caps of 14 gives initial
reliability \(60388488/Q\), with error at most \(1391/Q\).
The lower bound \(C_{278}\ge6718985/134217728\) yields
\[
R_{278}\ \ge\
 \frac{2276575517214829069}{45515100937101770752}>\frac1{20}.
\]
Worst-state risk dominates the uniform-prior risk. A policy with a
smaller cap can pad to 278 with ignored shots, so this excludes every
cap through 278. At 279 the physical policy gives initial rounded
reliability \(60453332/Q\), with error at most \(1396/Q\).
Its worst-state risk is at most \(208029/4194304<1/20\).

Run from the experiment repository root with Node 22 and Python 3.
The full run uses 19,366,635 states and reserves a Node heap of at most
512 MiB. The Node commands compute the Bellman rows. The Python
audit checks their expected values and the two threshold inequalities,
and compares the small run with an independent signed-state exact
integer recurrence.

~~~sh
replay=experiments/quantum-geometry/replay
out=$(mktemp -d)
node --max-old-space-size=512 "$replay/flat-product-phase-censored-bellman.js" 14 14 14 14 278 > "$out/full.jsonl"
node --max-old-space-size=384 "$replay/flat-product-phase-censored-bellman.js" 12 12 4 13 279 > "$out/upper.jsonl"
node --max-old-space-size=128 "$replay/flat-product-phase-censored-bellman.js" 2 1 1 2 8 > "$out/small.jsonl"
python3 -B "$replay/flat-product-phase-censored-audit.py" "$out/full.jsonl" "$out/upper.jsonl" "$out/small.jsonl"
~~~

## Conditional calibration for neutral-port resets

The fixed nominal 279-copy controller with caps \((12,12,11,11,13)\)
certifies the following closed intervals of joint raw-label total
variation \(\epsilon\).

| Permitted reset | Endpoint \(\epsilon\) | Endpoint in ppm | Minimum paid copies |
| --- | ---: | ---: | ---: |
| Either or both wings | \(1322211/10^{10}\) | 132.2211 | 279 |
| One fixed designated wing | \(2154603/10^{10}\) | 215.4603 | 279 |

Take \(\epsilon\) to bound total variation conditional on the fixed true
fixture, selected setting pair and complete accessible past, averaging
over hidden reset modes and redraws. Each wing keeps its port or redraws
from the complement of its local setting's full active port union. The
five informative pairs form a matching, so each wing can determine its
union from its own setting. The joint modes and redraws are independent
of both current nominal outcomes under the same conditioning. Hidden
shared randomness can correlate the wings. The decoder receives the
output labels and uses only their score increments. The controller pays
for all 279 copies and uses the exact nominal Bellman table described
below, with caps as above. It ignores \(c\), idle labels and hits on
frozen coordinates. At a tie in the terminal posterior sign it draws
an independent fair coin.

### Conditional likelihood ratios

At an informative setting with \(k\in\{1,2\}\) physical rectangles,
let \(A,B\) be the active unions and write \(\alpha=2k/5\),
\(\beta=1-\alpha\). The two rectangles at the shared setting use
disjoint ports on each wing. The nominal masses of
\(A\times B,A\times B^c,A^c\times B\) are
\(\alpha^2,\alpha\beta,\alpha\beta\).
If \(\rho\) is the probability of any reset and \(p_A,p_B\) are the
probabilities of an Alice-only or Bob-only reset, the nominal masses
minus the reset masses are
\[
\rho\alpha^2,\qquad \alpha(\rho\beta-p_B),\qquad
\alpha(\rho\beta-p_A).
\]
The sum of their positive parts is bounded by raw TV. Since
\(p_A+p_B\le\rho\), this sum is at least
\(\rho\alpha^2+\alpha\max(0,2\rho\beta-\rho)
=\rho\alpha\max(\alpha,\beta)\).
With a designated wing, its active marginal loses mass \(\rho\alpha\).
For \(k=1,2\), the upper bounds on \(\rho\) are
\(\epsilon\) times \((25/6,25/16)\) for either-wing resets and
\((5/2,5/4)\) for designated-wing resets. These bounds use physical rectangles
even when some of their scores are frozen.

With \(\ell\le k\) live monitored rectangles, the nominal probability
of a score increment is \(s=4\ell/25\). Every reset forces the score to
stay. The nominal score law \(P\) is fixed given the fixture, selected
pair and score history. Averaging over admissible raw histories therefore
gives the row \((1-\rho)P+\rho\delta_{\rm stay}\) with an averaged
\(\rho\) obeying the same bound. Under the nominal row, the likelihood
ratio takes values \(1-\rho\) and \(1+\rho s/(1-s)\) with probabilities
\(s\) and \(1-s\). All nominal live increments and the stay have positive
mass. Ignored settings and rows with no live scores give the ratio 1.

Increasing \(\ell\) to \(k\) and \(\rho\) to its TV bound expands the
support interval. Every row ratio has mean one, so the chord inequality
for convex functions gives domination by the expanded two-point law.
With either-wing resets the singleton full-live interval dominates
the shared one, since \(25/16\le25/6\) and \(25/34\le50/63\).
With a designated wing the singleton full-live law results from
merging the last two atoms below into their conditional mean
\(1+10\epsilon/21\). The shared full-live law results from merging the
first two into \(1-5\epsilon/4\). Both merges decrease convex expectations.

| Permitted reset | Dominating likelihood ratio \(D\) | Nominal probabilities |
| --- | --- | --- |
| Either or both wings | \(1-25\epsilon/6,\ 1+50\epsilon/63\) | \((4,21)/25\) |
| One fixed designated wing | \(1-5\epsilon/2,\ 1,\ 1+10\epsilon/17\) | \((4,4,17)/25\) |

### Exact risk comparison

For a fixed fixture let \(L\) be the product of the 279 conditional
likelihood ratios along the score history. The common terminal coin
contributes ratio 1. If \(f\) is convex, then
\(x\mapsto\mathbb E[f(xD_1\cdots D_j)]\) is convex for independent
copies of \(D\). Backward conditioning applies the row domination to
these functions at each prefix. Consequently the expectation of any
convex function of \(L\) under the nominal law is bounded by its
expectation at \(W=\prod_{i=1}^{279}D_i\), even with adaptive choices
and history-dependent resets.

The nominal controller has the same error at every fixture by the
physical sign flips. From the exact nominal integer recurrence the
floor of \(10^{16}\) times that error is \(496008130212068\). Increase
this by one before dividing, so \(R=496008130212069/10^{16}\) is
a strict upper bound. With the error event \(E\), for every \(u\ge0\)
the perturbed error is bounded by
\[
\mathbb E_P[L\mathbf 1_E]\le
uR + \mathbb E[(W-u)_+].
\]
Take \(u\) to be the product at the count vector \((35,244)\) or
\((35,44,200)\), respectively, in the atom orders above. Integer
multinomial sums give \(\Pr(W>u)<R<\Pr(W\ge u)\) in both cases.
The bound uses all mass above \(u\) and the fraction of the tie mass
needed to reach \(R\).

| Trial (ppm) | Open interval for the comparison upper bound, in units of \(10^{-15}\) |
| ---: | ---: |
| 132.2211 | \((49999999803365,49999999803366)\) |
| 132.2212 | \((50000000106283,50000000106284)\) |
| 215.4603 | \((49999999867342,49999999867343)\) |
| 215.4604 | \((50000000053231,50000000053232)\) |

The right endpoint is the conservative risk rounding. The two certified
trial radii have strict margins greater than \(196634/10^{15}\) and
\(132657/10^{15}\). They are the lower endpoints of the adjacent
\(0.0001\)-ppm comparison brackets. The larger trials exceed the
threshold in the comparison and leave the actual critical radii open.
The upper guarantees extend down to zero by nesting of the calibrated
classes. The identity instrument belongs to both classes. The nominal
278-copy uniform-prior lower bound for full-label causal policies,
with paid padding for smaller caps, proves the minimum throughout.

Run the lightweight transfer replay with the retained output of
`flat-product-phase-robust-policy.cpp --r68-279`, or with output from
the corresponding nominal-only controller invocation. The replay
uses exact rational arithmetic and prints hashes of the reduced
comparison bounds and margins.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-neutral-reset.py "$capture"
~~~

## Conditional total variation of the raw labels

Keep the same 16 fixtures, 25 settings, full label histories and hard
budget. For each fixed true fixture, let the label law on a shot be
within total variation \(\epsilon\) of the nominal law for the chosen
setting, conditional on the past. The readout kernel may depend on the
state and the full history. Risk is unconditional worst-state error,
maximized over these kernels. The minimum hard budget is
\[
 \begin{cases}
 279 & 0\le\epsilon\le 49.23212989\ {\rm ppm},\\
 280 & 52.384866\le\epsilon\le 104.49\ {\rm ppm}.
 \end{cases}
\]
One ppm is \(10^{-6}\) in total variation. Between 49.23212989 and
52.384866 ppm, the feasible minimum is either 279 or 280. The recorded stable
settings and exact weights describe calibration of this measurement
model. See the [switched continuation](#switched-joint-tv-continuation-through-4923212989-ppm)
and [full-history converse](#full-history-joint-tv-converse-at-52384866-ppm).
The exact transition inside the open interval remains unresolved.

### A policy with a uniform history-dependent error bound

Use the five signed scores \((x,y,b,a,z)\), with caps
\((10,10,9,9,11)\). Ignore the \(c\) score. At a rectangle that
has reached its cap ignore later hits. For each horizon use the
nominal Bellman action maximizing the expected absolute posterior
class margin. Sort the magnitude pairs \((|x|,|b|),(|y|,|a|)\);
keep their four-sign parity when all four are nonzero and the
magnitude of \(z\). This is the quotient by the model's sign
flips and the simultaneous companion exchange. In case of a
tie choose the first setting in order shared, \(b\), \(a\), idle,
\(z\), and undo a strict pair swap to act. The idle action ignores
all labels. The terminal decision uses the sign of the nominal
posterior class mean in physical score coordinates, with a fair
draw at zero.

The replay constructs these actions with exact integers. With
likelihood weights \(L_f\) as above, the integer terminal value
is \(|\sum_f\kappa_f L_f|\). A stay contributes
\(125-20k\) times the value at the same score when \(k\) rectangles
are active. The integer likelihood cancellation gives continuation
coefficients 2 for an outward hit and 42 for an inward hit. Both
directions at score zero are outward.

For the robust evaluation orient all scores by the true signs.
The nominal action is invariant under this translation, which
also transforms the class and decision by the same sign. At a
fixed state let \(v\) be the continuation loss on the raw label
outcomes. The greatest conditional expectation over the TV ball is
\[
 \mathbb E_{\rm nominal}v+\epsilon(\max v-\min v).
\]
The upper bound follows from the variation of \(v\). To attain it,
shift \(\epsilon\) from a minimizing raw label to a maximizing
one. Every nominal fine label has mass at least \(3/125\), greater
than the radii used here, and the recipient has room for the added
mass. The exact supremum therefore depends on the history only
through the oriented scores and the remaining horizon. This gives
the same robust risk at every fixture. Rounding the recurrence
up on a grid of \(10^{-10}\) bounds the risk from above. The
overestimate is at most one grid unit per shot by contraction in
the sup norm.

At 279 and \(\epsilon=4730/10^8\) the integer upper risk is
\(499999655/10^{10}\). At 280 and \(\epsilon=10449/10^8\) it is
\(499999725/10^{10}\). Risk is nondecreasing in the permitted
radius. The nominal exclusion of 278 also applies to every radius,
since the nominal kernel is admissible.

For 279 shots, the caps \((12,12,11,11,13)\) give a second policy
with the same nominal action order and terminal rule. The replay
fixes its nominal action table before allocating the oriented states.
It then evaluates the same conditional TV recurrence on a
\(10^{-12}\) risk grid, with \(\epsilon=t/(5\cdot10^9)\).
The origin risk is enclosed by
\([49999999368,49999999647]/10^{12}\) at 47.5298 ppm and by
\([50000001053,50000001332]/10^{12}\) at 47.5300 ppm. At the
first radius the strict margin is at least \(353/10^{12}\).
At the second radius this cap-279 policy exceeds \(1/20\).
The 278-shot nominal exclusion and radius monotonicity give the
minimum of 279 through 47.5298 ppm. The transfer below extends this
certificate to 47.529815 ppm.

### Uniform replacement converses

At a setting with \(k>0\) active nominal rectangles, replace the
label by a fresh uniform fine label with probability \(125\epsilon/(4k)\).
Leave the other settings nominal. This channel is common to all
fixtures and has raw conditional TV exactly \(\epsilon\) on active
settings. The uniform replacement flag is hidden. Both nominal
marginals are uniform, so a fresh independent uniform Alice port
has the same conditional replacement law.

First take the reference radius \(56\) ppm. Run the six-score
recurrence with every cap equal to 15. Each rectangle retains mass
20 over 125, so the censored refinement applies. The hit weights
in denominator \(4{,}000{,}000\) are \(2H,2L\), with
\(H=224000-56r,\ L=320000-H\), where \(r=1\) for an edge in the
shared setting and \(r=2\) for a singleton. At grid size \(Q=2^{27}\),
two directional floors in one rectangle lose at most \(37/25\)
grid units since \(4Q/25\) has fractional part \(12/25\).
Including at most two active rectangles, the terminal rounding and
one floor per layer gives reliability error at most
\((1+279(99/25))/Q\). The recorded integer reliability is 120789092
and the censored prior-risk lower bound is
\(167844127/3355443200\).

To refine censored zeroes to raw labels, substitute the frozen
score sign in the hidden rectangle. The total mass on zero is
independent of this substitution. The simulation can differ only
after a wrong freeze and a further visit to that edge. For a queried
wrong-frozen edge, the mismatch probability is \(2(H-L)/4{,}000{,}000\).
The replay bounds the aggregate mismatch by allowing each edge its
own query decisions and charging for each query. A nonnegative
price at each shot is split as half to each shared edge or all to
one singleton. Subtract these charges in the single-edge Bellman
recurrence, then add back the sum of prices. That yields a bound
for any original adaptive policy since every shot pays at most one
whole price. The risk lower bound after subtraction is greater than
\(0.050012286972369\) at the reference radius.

For the target radius \(54.74\) ppm, compare likelihoods to the
reference on complete histories. On a \(k\)-rectangle setting the
single-shot likelihood factor takes three values
\(1-\Delta/A_k,\ 1+\Delta/B_k,\ 1\), where \(\Delta\) is the radius
difference and \(A_k,B_k\) are the target agreeing and disagreeing
masses. Each side of 1 has expected deviation \(\Delta\). The
singleton values bound the interval for any setting and dominate
the factor in convex order by the two secants through 1. The idle
factor is 1. Applying the conditional convex bounds successively
gives dominance by the product of 279 independent singleton
factors, even when settings depend on every preceding label.

If the target error is \(R\), then for any cutoff \(u>0\) the
reference error is at most
\(\mathbb E[(L-u)_+]+u R\), where \(L\) is the singleton product.
Indeed the indicator of error is at most one, and the positive-part
expectation for an adaptive transcript is bounded by the convex
comparison. The replay uses the cutoff at 27 agreeing and 19
disagreeing singleton outcomes. Exact multinomial arithmetic
then puts the target prior risk above \(1/20+2585/10^{11}\).
For the sharper endpoint, group the two shared edges in one potential
and the four singleton edges in another. Inside each group, keep all
oriented edge scores, including the signs of frozen scores relative to
the true fixture. The shared setting's edge-hit events are mutually
exclusive. Charge one fee per query of a group. Every shot queries at
most one group. Summing the two potential inequalities up to the
first mismatch bounds its probability by their initial values plus
the sum of the fees. The rounded potentials give a mismatch upper
bound \(69330584169/8000000000000000\) and a raw reference prior-risk
lower bound \(204852353082702347/4096000000000000000\).
With the same singleton count cutoff, the exact transfer at 54.6866
ppm then gives a prior-risk margin over \(1/20\) between
\(717057/10^{15}\) and \(717058/10^{15}\).

The same cap-15 recurrence gives a stronger risk lower bound.
Write \(r_h\) for the exact censored Bayes risk and
\(R_h=(Q-w_h)/(2Q)\) for the grid risk from integer reliability \(w_h\).
Let \(p,g\) be the exact and grid predictive rows for any action.
Every hit weight is rounded down, sending at most \(74/(25Q)\)
in total to stay, whose exact mass is at least \(17/25\). Thus
\(p\ge\beta g\) componentwise for \(\beta=17Q/(17Q+74)\),
also after merging outcomes with the same successor. The weighted
reliability differences have absolute sum at most \((8/25)Q^2<2^{53}\),
and the division by \(Q\) is exact in binary. The terminal and layer
floors of reliability each round risk up by at most \(E=1/(2Q)\).
Using nonnegative risks and stochastic grid rows gives
\[
 r_h\ge\beta\min_a\mathbb E_g r_{h-1}
 \ge\beta^h\bigl(\min_a\mathbb E_g R_{h-1}-hE\bigr)
 \ge\beta^h(R_h-(h+1)E).
\]
The terminal case is \(r_0\ge R_0-E\). At the recorded root
\(w_{279}=120789092\), the improved censored lower bound is strictly
above \(50024071685689369/10^{18}\). Subtracting the same grouped
mismatch charge gives a raw reference risk strictly above
\(12503851340667061/250000000000000000\).

At 54.4170 ppm the exact transfer with the same cutoff puts the
certified margin in \((729818,729819)/10^{15}\). At 54.4169 ppm
the margin for this certificate is in \((-243199,-243198)/10^{15}\),
so that trial leaves the minimum unresolved.
Worst-state risk is at least the prior average. Ignoring extra
shots extends the exclusion to earlier caps, and larger radii
admit the same channel.

### Nonuniform replacement converse at 54.4078 ppm

Set \(e=272039/5000000000\) and \(s=1/4000000000\).
At an active setting with \(k\) rectangles, put \(s_1=s\), \(s_2=0\)
and \(\rho_k=125(e-s_k/2)/(4k)\). Keep the nominal label
with probability \(1-\rho_k\). Otherwise draw a fresh label with
probability \(1/25+s_k/(4k\rho_k)\) per active label and
\(1/25-s_k/((25-4k)\rho_k)\) per neutral label. At idle settings
keep the label. The rule uses the setting pair and the active port
locations. It uses fresh private randomness and is common to all
fixtures and histories. Only the resulting fine label is recorded.

Of the \(4k\) active labels, \(2k\) agree with the fixture and \(2k\)
disagree. Relative to nominal, each agreeing label loses
\((e-s_k)/(2k)\), each disagreeing label gains \(e/(2k)\), and each
neutral label loses \(s_k/(25-4k)\). The TV is exactly \(e\) on every
active conditional row and zero on idle rows.

With the setting pair known, the postprocessing can use one shared
branch draw and local port resets. At a singleton the four active
labels form the product of two local port pairs. Use keep, independent
uniform resets over the five ports, and independent uniform resets
over the two active pairs with probabilities \(1-\rho_1\),
\(\rho_1-\alpha\) and \(\alpha=25s/21\), respectively. Use the same
rule with \(\alpha=0\) at the shared setting. The singleton TV on each
wing relative to its nominal uniform marginal is \(5s/7\).
For example, Alice's active ports at \((2,3)\) have probability
\(1/5+5s/14\) each, while at the idle setting \((2,2)\) they each
have probability \(1/5\). Separate controllers with access only to
their respective settings and setting-independent shared randomness
cannot reproduce this remote-setting dependence. The 54.4170 ppm
uniform replacement converse above applies with uniform marginals.
Exposing internal channel information or requiring exact uniform
marginals changes the experiment. In particular, observing the
actual branch before a shot can violate the conditional TV budget.

Use the same 56 ppm reference and its strict lower risk bound
\(R_0=12503851340667061/250000000000000000\).
For comparison, further erase each active reference label to a
uniform neutral label with probability \(\lambda_1=11/5000000\)
at singleton settings and \(\lambda_2=23953/26879999992\) at the
shared setting. Use the identity on neutral labels and idle settings.
Any policy on the erased reference can be simulated on the original
reference using the same paid measurements and private draws, so its
risk is still strictly above \(R_0\). The auxiliary erased reference
has no radius obligation in the transfer.

In agreeing, disagreeing and neutral order, the target masses are
\[
 q_k=(14k/125-e+s_k,\ 6k/125+e,\ 1-4k/25-s_k).
\]
The erased reference masses are
\[
 p_k=((1-\lambda_k)(14k/125-d),\
      (1-\lambda_k)(6k/125+d),\ 1-4k/25+(4k/25)\lambda_k),
 \qquad d=56/10^6.
\]
Both laws are uniform within each of these three groups, so the
raw-label likelihood ratios are the group ratios \(p_k/q_k\). The
grouping is for analysis and the policy can use the full raw labels.
Write \(a_k,b_k,n_k\) for the ratios in that order. They satisfy
\(a_1<a_2<1<n_1=n_2<b_2<b_1\). The replay checks the exact call
difference
\(\sum_g(p_{1g}-tq_{1g})_+-\sum_g(p_{2g}-tq_{2g})_+\)
at all breakpoints. It is nonnegative there, hence everywhere by
affinity between breakpoints and equality outside the range. At the
common neutral ratio the difference is
\(3574441077/2099999999375000000000\). The singleton factor thus
dominates the shared factor in convex order, and dominates the
constant idle factor by Jensen's inequality.

Condition on a fixture and the policy's private seed, using the same
seed in both experiments. The likelihood ratio \(L\) of erased
reference to target on a full transcript is the product of the
conditional ratios because the action rule is common. Backward
induction for the convex payoff \((L-u)_+\) bounds its expectation
under the target by the product of 279 independent singleton factors.
This bound holds at every history and survives averaging over the seed
and the uniform prior on fixtures. A policy that stops early can pad
with paid idle shots and keep its original decision.

Under the iid singleton comparator use the cutoff \(u\) at 36 agreeing,
24 disagreeing and 219 neutral labels. Of the 39,340 count triples,
24,567 have ratio above \(u\) and one ties. The strict target tail
is below \(1/20\) and adding the tie takes it above \(1/20\).
For the policy's error event \(E\), the erased reference probability
is bounded by \(u\,P_{\rm target}(E)+\mathbb E_{\rm target}(L-u)_+\).
The exact product sum bounds the latter expectation by
\(P_{\rm iid,ref}(L>u)-uP_{\rm iid,target}(L>u)\). The resulting
strict lower bound on target prior risk exceeds \(1/20\) by a
quantity in \((170628,170629)/10^{15}\). Worst-fixture risk is at
least prior risk. Radius nesting and the 280-copy upper bound give
the stated interval through 104.49 ppm. Applying the same transfer
at 54.4077 ppm gives a negative certificate margin. If the singleton
tilt is removed and the neutral ratios are rematched, the call
difference at their common neutral ratio is \(-11/150000000000\).

### Local-setting-only realization at 54.4078 ppm

The same active kernels admit a separated implementation after changing
the idle laws. Use the preceding \(e,s,\rho_1,\rho_2\) and
\(\alpha=25s/21\). For the zero-based physical port order in the replay,
the local reset supports are

| Local setting | Alice | Bob |
|---|---|---|
| 0 | 3,4 | all five |
| 1 | 1,2 | 3,4 |
| 2 | 1,2 | 1,2 |
| 3 | 3,4 | 1,2 |
| 4 | all five | 3,4 |

On each paid shot, independently of the fixture, settings, nominal
ports, preceding transcript and decoder seed, draw a hidden common
branch with the following weights.

* \(\alpha\). Each wing independently redraws uniformly on its local
  reset support.
* \(\rho_2-\alpha\). Each wing independently redraws uniformly over
  all five ports.
* \(\rho_1-\rho_2\). Each wing redraws uniformly over all five ports
  except that Alice at setting 4 and Bob at setting 0 keep their ports.
* \(1-\rho_1\). Each wing keeps its port.

The weights are positive and sum to one. They have integer counts
\((8,22851268,22851171,26834297553)\) over \(26880000000\).
A fresh uniform common draw over those counts suffices. Once the
branch is chosen, the wings use fresh independent private randomness.
Each wing uses only its local setting, nominal port and branch. In
particular, no communication or access to the remote setting is
needed. The local stochastic postprocessing of a nominal projective
measurement with projectors \(\Pi_x\) gives the outcome instrument
\(\sigma\mapsto\sum_x K(u\mid x)\Pi_x\sigma\Pi_x\). Summing over
outcomes gives a trace-preserving map. The branch selects a product
of such local instruments.

At the four singleton settings the reset supports give exactly the
active rectangle. The combined branches give the same full transition
kernel as the preceding pair-aware construction. At the shared
setting \((4,0)\) the first two branches both give independent uniform
resets and the last two keep both ports, reproducing that full kernel
as well.

On every idle setting the nominal law is independent uniform on 25
labels. Write \(D_A,D_B\) for the respective uniform distributions
on the local reset supports. The new idle law is
\((1-\alpha)U_{25}+\alpha D_A\otimes D_B\).
It is fixture-independent. The 12 idle settings with two-port
supports on both wings have TV \(s\); the other eight have TV
\(5s/7\). Thus the largest joint TV over all settings and fixtures
is exactly \(e\). The local output marginal is
\((1-\alpha)U_5+\alpha D_A\) or
\((1-\alpha)U_5+\alpha D_B\), independent of the remote setting.
Freshness of the branch, private draws and copies ensures these same
joint rows conditional on the fixture, chosen setting and every
accessible past. This calibration averages over the hidden branch.
For example, at a singleton the first branch alone has TV \(21/25\).

The full preceding pair-aware table cannot satisfy local marginal
consistency, as its active and idle Alice marginals at \((2,3)\)
and \((2,2)\) demonstrate. The new table changes all idle laws and
keeps the active kernels. A causal decoder can simulate either
experiment on the other by paying for each selected shot, forwarding
the active label and replacing the idle label by a fresh sample
from the desired fixture-independent idle law for that setting.
Induction on the conditional transcript laws with the same decoder
seed preserves the complete simulated transcript and stopping and
decision laws for every fixture. This classical simulation occurs
at the decoder after each paid shot and requires no communication
between measurement wings.

Consequently the exact preceding strict 279-copy converse transfers
to the separated model, including policies choosing among all 25
settings and stopping early. Equivalently, equip the auxiliary
reference with the same fixture-independent idle laws to give
idle likelihood ratio one. The reference's lower bound survives
the same paid simulation. The active ratios, call inequality and
iid product sum are unchanged. The margin remains in
\((170628,170629)/10^{15}\).
The robust upper bound for arbitrary conditionally joint-TV calibrated
rows applies to this subclass as well. The identity instrument is
admissible for the nominal converse. The exact minimum in this
local-setting-only model is therefore 280 on \([54.4078,104.49]\)
ppm and 279 on \([0,47.529815]\) ppm under the stated fixed-fixture,
paid-copy, worst-fixture risk criterion. Exact uniform output local
marginals would exclude this construction. The existing uniform
one-wing reset certificate at 54.4170 ppm remains applicable.
The replay checks all 15,625 raw transition entries and 400
fixture/setting rows, including every idle law and both local
marginals.

Run the nominal replay above to verify exclusion through 278.
The following commands verify the robust controller and the
reference and transferred adverse bounds. The C++ build uses
OpenSSL BIGNUM for nominal integer action selection. The adverse
Node recurrence uses 28,808,176 states.

The Python adverse replay can use the retained full 56 ppm JSONL
with SHA-256
`3ec1be1dc41b54f7f2eb1050f5777a76f9434b6f05d4e637c9bc82bce55216da`.
Its original producer ran successfully with SHA-256
`d4a8d9e49c60c069c3000eaefc32cabf5a3b4c317fc402200e73e93064e27b57`
at `PHASE_TV_PPM=56`. The new bound uses the same recorded row
with digest
`9e6e6e47ef2e353061dbb91bfda3237558e72a9da9801764f6e943a1e154c5f0`.

~~~sh
replay=experiments/quantum-geometry/replay
out=$(mktemp -d)
g++ -O3 -std=c++17 -Wall -Wextra -Werror "$replay/flat-product-phase-robust-policy.cpp" -o "$out/robust" -lcrypto
"$out/robust" 4730 10449
"$out/robust" --r68-279 237649 237650
node --max-old-space-size=512 "$replay/flat-product-phase-censored-bellman.js" --adverse-56 15 15 15 15 279 > "$out/adverse.jsonl"
python3 -B "$replay/flat-product-phase-robust-adverse.py" "$out/adverse.jsonl"
~~~

For a lightweight replay of all adverse transfers and the grouped
charge, supply the retained 56 ppm JSONL directly.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-robust-adverse.py "$capture"
~~~

## Full-law certificate through 47.529815 ppm

For the fixed 16-fixture experiment, the minimum hard paid budget for
worst-fixture error strictly below \(1/20\) is 279 for every
\(0\le\epsilon\le9505963/200000000000\). The nominal law is the
25-setting, 25-label law above. In the radius-\(\epsilon\) model,
the raw joint row can depend on the fixture, the selected setting and
the full accessible past. Its TV distance from that fixture's nominal
row at the selected setting is at most \(\epsilon\) at every history.
The fixture is fixed throughout and copies are freshly prepared.

The **lower bound** uses the admissible nominal law and the uniform
prior over all 16 fixtures. Its risk lower bound
\(2276575517214829069/45515100937101770752>1/20\) at 278 shots is
valid for every privately randomized causal protocol that can choose
any of the 25 settings from the full raw-label history. Padding covers
all smaller hard budgets and early stopping. Worst-fixture risk
dominates prior risk. The original censoring proof and its replay
correction are recorded in [#2702](https://github.com/the-omega-institute/trureturing-experiments/pull/2702)
and [#2713](https://github.com/the-omega-institute/trureturing-experiments/pull/2713).

The **upper bound** uses one 279-shot score-adaptive policy for every
fixture and every admissible law. Use the earlier nominal controller
with caps \((12,12,11,11,13)\) in \((x,y,b,a,z)\) order, its first
maximizer in shared, \(b\), \(a\), idle, \(z\) order, and the inverse
companion exchange only after a strict lexicographic reversal. Ignore
\(c\), idle outcomes and saturated scores. Decide by the nominal
posterior class sign with an independent fair tie draw. The rounded
robust recurrence gives worst-fixture error at most
\(U=49999999647/10^{12}\) at \(e_0=237649/5000000000\), as recorded
in [#2752](https://github.com/the-omega-institute/trureturing-experiments/pull/2752).

Fix a fixture. At each score history let \(r\) be the nominal successor
row and \(q\) the actual successor row. The setting is fixed by the
score history. Averaging admissible raw rows and projecting to
successors gives \(\operatorname{TV}(q,r)\le e_1\), where
\(d=3/200000000000\) and \(e_1=e_0+d\). Set
\(p=r+(e_0/e_1)(q-r)\), so \(\operatorname{TV}(p,r)\le e_0\) and
\(\operatorname{TV}(q,p)\le d\). Use \(q=r\) at histories of zero
actual probability. Each successor fiber is a set of fine labels.
Distribute \(p\) on each fiber by the nominal conditional fractions.
The resulting raw row has TV from nominal equal to the successor TV,
so the risk of the lifted law \(P\) is at most \(U\).

Every successor has nominal mass at least \(6/125\). The live signed
hits have mass \(6/125\) or \(14/125\) and the stay has mass at least
\(85/125\). Thus \(p_i\ge m=6/125-e_0\). The positive and negative
parts of \(q-p\) each have mass at most \(d\), so
\(\sum_i(q_i-p_i)^2/p_i\le 2d^2/m\).
For the actual score transcript law \(Q\), the likelihood ratio
\(L\) has \(\mathbb E_P L=1\), and conditioning one step at a time
gives
\[
 \mathbb E_P(L-1)^2\le (1+2d^2/m)^{279}-1
 \le\frac{a}{1-a}<\frac{26185}{10^{22}},
 \qquad a=279\cdot 2d^2/m .
\]
The geometric bound uses \(\binom{279}{j}\le279^j\). The common
terminal tie kernel leaves the likelihood ratio unchanged. Centering
the error indicator and applying Cauchy–Schwarz gives
\[
 \Pr_Q(\mathrm{error})\le U+
 \sqrt{\frac{19}{400}\frac{26185}{10^{22}}}
 < U+\frac{3527}{10^{13}}
 =\frac{499999999997}{10^{13}}<\frac1{20}.
\]
Here \(19/400\) bounds the error variance under \(P\), since
\(\Pr_P(\mathrm{error})\le U<1/20\).
This is a fixturewise guarantee and radius nesting includes the
whole closed interval. The exact minimum on the separated
local-setting-only subclass follows by inclusion and nominal
admissibility. At 47.5300 ppm the arbitrary joint-TV adversary attains the
rowwise maximizing transfer for this fixed controller. The resulting
worst-fixture risk lies in
\([50000001053,50000001332]/10^{12}\). This interval applies to the
fixed action and terminal decision rules in that recurrence. The six-score
certificate below extends the uniform success interval.

Use the full nominal Bellman capture produced by the 278-shot
command above and the controller capture from the `--r68-279 237649 237650`
invocation. The following replay reads the two captures and
recomputes the exact threshold inequalities with Python integers and
fractions.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-full-law-audit.py "$full" "$policy"
~~~


## Independent local product readout at 54.4077037890 ppm

At raw TV \(e=54407703789/10^{15}\), a single stationary balanced
product law forces every causal randomized controller with a hard
cap of 279 paid copies to have worst-fixture error strictly above
\(1/20+635233/10^{21}\). The controller may know the law, choose
among all 25 settings from the full labelled history, and stop early.

Use the same 16 fixed fixtures on \(\mathbb C^5\otimes\mathbb C^5\).
For \((x,y,c,z)\in\{-1,1\}^4\), the edge signs in order
\((12,03,13,02,23,01)\) are \((x,y,xc,yc,c,z)\). Write
\(J_{ab}=|a\rangle\langle b|-|b\rangle\langle a|\) for increasing
endpoints and shift both endpoints by one on Bob's wing. The state is
\[
 \rho=\frac{I_{25}+(2/5)\sum_e s_e J_e\otimes J_{e+1}}{25}.
\]
The product \(xycz\) is positive in the NPT class and negative in the
PPT class. The fixed unknown fixture supplies fresh, independently
prepared unfiltered copies. At each local midpoint \(i\) the
ordered ports are the singleton \(|i\rangle\), then the signed
quadratures \((|a\rangle\pm\mathrm i|b\rangle)/\sqrt{2}\)
for the radius-1 and radius-2 pairs about \(i\) modulo five.
Order each pair by increasing endpoint and its signs by \(-1,+1\).
The active setting pairs \((0,1),(1,2),(2,3),(3,4),(4,0)\) hit
edges \(23,02,13,01,(12,03)\), respectively. In each rectangle
the two agreement cells \((-uvs_e=+1)\) have nominal mass \(7/125\)
each and the two disagreement cells have mass \(3/125\) each.
Neutral cells have mass \(1/25\).

The admissibility budget is raw joint TV from the nominal row given
each fixture, selected setting pair and accessible past, averaging
over fresh private readout draws. The readout factors into local
stochastic channels, each using its own setting and nominal port.
Let \(k_i=2\) at Alice setting 4 and \(k_i=1\) elsewhere. Alice
uses \(K_i(u\mid a)=(1-r_i)\mathbf 1_{u=a}+r_i/5\), where
\(r_i=125e/(4k_i)\). Bob keeps his port, so the joint transition
from \((a,b)\) is \(K_i(u\mid a)\mathbf 1_{v=b}\). Both wings
have uniform nominal marginals. The recorded row is
\((1-r_i)P_{\rm nominal}+r_i U_{25}\), with TV exactly \(e\)
on an active row and zero on an idle row. The two signed ports of
each live pair can equivalently be swapped with probability
\(125e/(8k_i)\) on Alice's wing. Each active agreement cell loses
\(e/(2k_i)\) and each disagreement cell gains the same amount.
For each Alice PVM projector \(\Pi_a\), the Kraus maps
\(\sqrt{K_i(u\mid a)}\Pi_a\) give a trace-preserving instrument
when summed over \(u,a\) by stochasticity and completeness.
Independent local draws and fresh copies give these rows at every
history.

Take the uniform fixture prior. The earlier 56 ppm calculation
uses the balanced law at \(d=56/10^6\). The retained cap-15 Bellman
root is \(120789092\) on grid \(2^{27}\) at horizon 279.
The rounded multiplicative floor
\(50024071685689369/10^{18}\) minus the grouped mismatch charge
\(69330584169/(8\cdot10^{15})\) gives the strict prior-risk lower
bound \(R_0=12503851340667061/250000000000000000\).
Set \(A=14/125\), \(D=6/125\), \(N_k=1-4k/25\),
\(s_1=s=346853/10^{12}\), \(s_2=(17/21)s\) and
\(\lambda_k=s_k/(4k/25)\). With probability \(\lambda_k\), erase
an active reference label into a uniformly drawn neutral label.
Active membership depends on the setting and label. A controller
on the erased reference can be simulated on the original reference
with the same paid copies, so its prior risk still exceeds \(R_0\).
Writing \(P\) for this erased reference and \(Q\) for the target,
the grouped masses at a row with \(k\) rectangles are
\[
 q_k=(kA-e,kD+e,N_k),\qquad
 p_k=((1-\lambda_k)(kA-d),(1-\lambda_k)(kD+d),N_k+s_k).
\]
Conditional on the fixture, each agreement, disagreement or neutral
group has constant likelihood ratio on all its fine labels.
The following argument applies to the full labelled record.

### The five-point likelihood comparator

For positive target masses \(q\), set
\(C(q,p;t)=\sum_g(p_g-tq_g)_+\), the call of the likelihood
factor under \(q\). The neutral likelihood for both active rows
is \(n=1+s/N_1\). At \(t=n\) the double-row call exceeds the
singleton call by \(\delta=s/4800\).
With \(a_k=p_{k,A}/q_{k,A}\) and \(b_k=p_{k,D}/q_{k,D}\), the
replay verifies the exact order
\[
 a_1<a_2<n-\delta/A<n<n+\delta/D<b_2<b_1 .
\]
On \((a_2,n)\) the difference of double and singleton calls has
slope \(A\), and on \((n,b_2)\) it has slope \(-D\). The two
crossings select the double call between them and the singleton
call outside them. The unit idle factor is dominated by Jensen's
inequality. The pointwise maximum is the call of the five-point law
\[
 q_*=(A-e,A,N_2,D,D+e),\qquad
 L_*=(a_1,n-\delta/A,n,n+\delta/D,b_1),\qquad
 p_*=q_*\odot L_* .
\]
It is the least one-step common majorant in convex order. The replay
checks the equality at profile knots and their interval midpoints.
The old three-point comparator \((q_1,p_1+(-\delta,\delta,0))\)
dominates the five-point law. The replay retains the cutoff obtained
from its likelihood at the count triple \((36,24,219)\) for the four
historical radii.

Fix the fixture and the controller's complete private seed.
At the same fine history, the conditional action is the same in
both experiments. The transcript likelihood under \(Q\) is the
product of its conditional one-step factors. For convex \(f\), the
map \(x\mapsto\mathbb E[f(xL_*)]\) is convex. Backward iteration
of one-step domination therefore bounds the full product call by
the call of 279 iid factors \(L_*\). A controller can pad an early
stop to 279 paid shots using a setting idle in both experiments and
retain its decision. Averaging over the common seed and the uniform
fixture prior, for the error event \(E\) we obtain
\[
 R_0<P(E)\le tQ(E)+\mathbb E_{q_*^{279}}[(L_*^{(279)}-t)_+] .
\]
The target's worst-fixture risk is at least \(Q(E)\).

Write \(B(e)=\inf_{t\ge 0}[t/20+\mathbb E_{q_*^{279}}[(L_*^{(279)}-t)_+]]\).
At the two refined radii below, take \(t\) to be the product of the five
likelihoods at the count vector \((36,34,172,13,24)\). The exact tails
straddle \(1/20\) strictly between \(q_*^{279}(L_*^{(279)}>t)\) and
\(q_*^{279}(L_*^{(279)}\ge t)\). Accept above \(t\) and randomize at
equality to attain size \(1/20\). This test attains the displayed
objective at \(t\), and the objective at every cutoff bounds its
power from above. Hence this cutoff attains \(B(e)\).

The replay clears denominators to compare likelihood products using
integers. It groups count types by the first and last atom counts.
The extremes of each block place all remaining counts on one of
the two extreme middle atoms. A block strictly below the cutoff
contributes zero. In a block strictly above it, pool the middle
masses under each law separately. Enumerate the middle counts in
the nine remaining blocks, including the unique tie type, and weight
each by its multinomial multiplicity. This gives the exact tails and
the exact call \(p_*^{279}(L_*^{(279)}>t)-tq_*^{279}(L_*^{(279)}>t)\).

| Raw TV in ppm | Open interval for \(10^{21}(R_0-B(e))\) | Open interval for \(10^{21}(R_0-B(e))/t\) |
| --- | --- | --- |
| 54.4077037889 | \((-332227,-332226)\) | \((-332146,-332145)\) |
| 54.4077037890 | \((635388,635389)\) | \((635233,635234)\) |

The second row gives the strict converse. At 54.4077037889 ppm
every cutoff fails to certify the same converse with this reference
floor and iid comparator. A larger common one-step majorant can only
raise the iid call. The comparison value \(B(e)\) is nonincreasing
for \(0\le e\le d\). In each active row the agreement likelihood is
at most the disagreement likelihood. As \(e\) increases, the
agreement contribution to a fixed call can increase only while
the disagreement contribution decreases at the same rate. This
monotonicity passes to the common majorant and its iid product.
The five-atom formula is continuous throughout the refined bracket
because its ordering inequalities are affine in \(e\) after clearing
positive denominators. The cutoff infimum can be restricted to
\([0,20]\), since its value at \(t=0\) is one. The resulting
continuous \(B(e)\) crosses the reference floor inside the open
bracket. The actual minimax transition remains open.

The historical five-point fixed-cutoff margins at 54.40777602,
54.40777600, 54.40770389 and 54.40770388 ppm lie respectively in
\((697966071,697966072)\), \((697772555,697772556)\), \((41466,41467)\)
and \((-55294,-55293)\), in units of \(10^{-18}\). The older
three-point transfer at the first two radii has respective margins
in \((105591,105592)/10^{18}\) and \((-87857,-87856)/10^{18}\).

### Scope of asymmetric local swaps

Keep the same singleton swaps. At Alice setting 4 let the signed
pairs for edges 12 and 03 swap at rates \(125\alpha e/8\) and
\(125(1-\alpha)e/8\) for \(0\le\alpha\le1\).
These disjoint stochastic swaps spend respectively \(\alpha e\)
and \((1-\alpha)e\) of raw TV. The balanced case \(\alpha=1/2\)
recovers the witness. At the double setting retain the two edge
identities. In the order agreement and disagreement for each edge,
then neutral, the fine-label likelihood pairs have group masses
\[
 q_\alpha=(A-\alpha e,D+\alpha e,A-(1-\alpha)e,D+(1-\alpha)e,N_2),
 \qquad p=(p_{2,A}/2,p_{2,D}/2,p_{2,A}/2,p_{2,D}/2,p_{2,N}).
\]
The call is convex in \(\alpha\) as a sum of positive parts of
affine functions. The endpoint calls agree by edge exchange.
At the tested radii the \(\alpha=1\) double row also dominates
the singleton and idle calls, as checked at their breakpoints.
Its call is the attained least common majorant for this swap family.
It lies strictly above the old three-point and balanced five-point
calls at \(t=n\).

In the 279-fold simple-hypothesis likelihood experiment conditional
on a fixture, take \(\alpha=1\) and count disagreements on the
untouched edge 03. The count has success mass \(D\) under the
target and \(p_{2,D}/2>D\) under the reference. Accept above count
19 and randomize at 19 to have size exactly \(1/20\).
The reference power exceeds \(R_0\) by a number in
\((225825490659503,225825490659504)/10^{18}\) at the tested radii.
For any \(t\ge0\), the size-power inequality then forces
\(t/20+\operatorname{call}_{279}(t)>R_0\) for the iid product
of any one-step majorant covering this family. This obstruction
concerns that transfer with this reference floor. The unknown-fixture classification risk for this unequal allocation
of symmetric swaps and the true transition remain open. The balanced converse uses one admissible law.

The exact replay checks trace, positivity and partial-transpose
class of all 16 states, orthogonality of the five local bases,
and every Born row for the 25 setting pairs. At each radius it
applies all local product transition matrices and checks
normalization, both marginals, fine-label likelihoods, the
reference erasure, and the raw TV budget. It also checks equality
of the balanced swap and redraw laws on all of these rows.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-robust-adverse.py "$capture"
python3 -B experiments/quantum-geometry/replay/flat-product-phase-product-converse.py
~~~

## Direct full-record converse at 52.9 ppm

A stationary balanced product law at raw TV \(d=529/10^7\)
excludes 279 paid copies. The class decision uses the same 16
fixtures described above, with a single fixed unknown fixture and
fresh independent copies. The controller knows the family and may
know the readout law. The observed labels are the selected setting
and its two recorded ports. In particular the edge score is
\(-uv\), and the agreement mark \(w=-uvs_e\) uses the unknown
fixture only in the likelihood calculation. The full labelled
history, including idle and neutral cells, is available to the
controller, together with fixture-independent private randomness.
The success criterion is unconditional worst-fixture PPT/NPT
error strictly below \(1/20\). Uniform-prior Bayes error bounds
worst-fixture error from below.

### A stationary directional example

For Alice setting \(i\), let \(k_i=2\) at setting 4 and \(k_i=1\)
elsewhere, and set \(\bar g_i=d/(2k_i)\). Choose
\(b\in\{0,10^{-9}\}\), \(\theta=25b\) and \(h_e=(-1)^j b\) for
edge index \(j=0,\ldots,5\) in the order \((12,03,13,02,23,01)\).
On the corresponding Alice pair use
\[
 g_i=\bar g_i+(2/125-\bar g_i)\theta,\qquad
 r_u=(125g_i/2-25u h_e)/2.
\]
The input sign \(u\) flips with probability \(r_u\).
The singleton and unused pair are fixed and Bob keeps his port.
Each channel is stochastic and the local PVM Kraus construction
above realizes it. For \(b=0\) these are the balanced swaps at
radius \(d\). For \(b=10^{-9}\) the two input flip probabilities
are unequal on every used pair.

The fine recorded mass on a live rectangle is
\(1/25+u h_e+(2/125-g_i)w\), while on its Alice pair outside the
live rectangle it is \(1/25+u h_e\). Use \(h_e=0\) on unused
ports. Each live pair contributes
\(2\max(|h_e|,g_i)+3|h_e|\) to raw TV and each inactive pair
contributes \(5|h_e|\). These costs add over Alice pairs.
The maximum over all conditional rows is at the double setting,
\[
 e(d,b)=d+2b(19/5-25d/2).
\]
The asymmetric member has radius
\(21163039471/400000000000000\), or 52.9075986775 ppm.
Its Alice marginal is nonuniform. Both channels meet the
history-conditional calibration budget with fresh private draws.

The balanced experiment can simulate the directional one by a
fixture-independent map of the recorded labels. On a live cell,
keep the cell with probability \(1-\theta\). Otherwise replace
Alice's sign by \(\operatorname{sgn}(h_e)\) and Bob's sign by a
fair draw in that rectangle. Each rectangle has probability
\(4/25\), so the simulated live mass equals
\[
 (1-\theta)[1/25+(2/125-\bar g_i)w]
 +\theta(2/25)\mathbf1_{u=\operatorname{sgn}(h_e)}.
\]
On neutral outcomes draw a neutral cell with probability
proportional to \(1/25+u h_e\). The neutral mass is
\(1-4k/25\) at a setting with \(k\) live rectangles.
This gives the directional law on every fine label, including
those of idle settings. The same map works at each causal action
selected by the controller from its previous simulated record.
The replay verifies all 400 rows of both laws using the original
fixture, local basis, Born probability and product transition
helpers.

### Finite enhancement of the balanced experiment

For a live hit the balanced port law given the rectangle and
score \(-uv\) has two equally likely fine labels. Neutral labels
are uniform. Thus rectangle identity and signed score suffice to
simulate the full balanced history. Enhance the score experiment
by retaining each signed sum until its magnitude reaches 15.
On the next hit of that rectangle, reveal its true edge sign on
that paid shot and retain the sign. The controller in this
enhanced experiment can simulate the ordinary score on the
revealing shot and all later hits of the edge using that sign
and the original conditional hit law. Before revelation it
uses the ordinary scores. It can then sample the fine labels
and apply the directional map. The physical controller receives
only the recorded ports and this comparison gives the enhanced
experiment additional information.

For each unrevealed edge, an accumulated score of magnitude
\(m\) has relative posterior weight \(H_e^m\) or \(L_e^m\)
according as its sign agrees or disagrees with the fixture.
Here the fine cell weights have denominator 40000000,
\(H_{12}=H_{03}=2239471\), \(H_e=2238942\) for the four other
edges, and \(L_e=3200000-H_e\). A revealed sign contributes a
compatibility indicator. Old score factors for that edge are
common to all surviving fixtures. The hit identities, neutral
outcomes, cancelled score pairs and actions conditional on the
private seed also contribute common factors. Hence the signed
scores and known signs are sufficient even under adaptation.

Write \(M\) for the sum of the 16 relative fixture weights and
\(M_{e,t}\) for the sum over fixtures with \(s_e=t\).
Below cap the probability of a score \(t\in\{-1,1\}\) on a
queried edge is
\[
 \frac{2(H_e M_{e,t}+L_e(M-M_{e,t}))}{40000000M}.
\]
At cap the revelation of sign \(t\) has probability
\((4/25) M_{e,t}/M\). Subsequent hits of a known edge leave the
posterior unchanged. The double setting has four mutually
exclusive nontrivial outcomes at most. All probability not
carried by the changing outcomes is assigned to stay.

Let \(v_0\) be the absolute posterior mean of \(xycz\) and
\(v_h=\max_a\mathbb E[v_{h-1}\mid a]\) with one idle action and
all five active actions. The optimal conditional prior risk
is \((1-v_h)/2\). The sign changes of \((x,y,c)\) act on all
five dependent scores and revealed signs, preserving absolute
class margin. Exchanging \((x,xc)\) with \((y,yc)\) also
preserves the action menu and weights. The independent sign
\(z\) needs only its score magnitude or known status. The
implementation enumerates 41810769 entries using these
symmetries and checks representative lookup. The 577 impossible
dependent-sign configurations have zero posterior mass.
Positive-probability transitions from consistent states preserve
consistency.

On grid \(Q=2^{32}\), floor the terminal reliability and each
of at most four hit weights, adding their remainders to stay.
Floor each Bellman reliability update. The exact stay mass is
at least \(17/25\). Thus an exact transition row dominates its
grid row entrywise after multiplication of the latter by
\(\beta=17Q/(17Q+100)\), including after merging successors.
Terminal and layer reliability floors increase the corresponding
risk by less than \(1/(2Q)\). Induction through the minimum
over actions gives, for grid root \(w_h\),
\[
 r_h\ge\beta^h\frac{Q-w_h-h-1}{2Q}.
\]
The sum of hit probabilities is at most \(8/25\), so signed
weighted differences in the integer update have absolute sum
at most \((8/25)Q^2<2^{63}\). Preparation uses exact OpenSSL
integers.

The direct replay computes \(w_{279}=3865464663\) and verifies
the positive risk numerator after rounding corrections. By
\(\beta^{279}\ge1-27900/(17Q)\), the enhanced prior risk is at
least
\[
 \frac{7839965882903789649}{156797324626531188736}
 =\frac1{20}+\frac{498257886151061}{783986623132655943680}.
\]
This strictly excludes 279 copies for both physical laws,
including a controller that knows the chosen law. Padding an
early decision with ignored paid observations carries the
exclusion to smaller hard caps. The calculation is a direct
classification-risk bound on the 16-fixture prior. The earlier
five-point transfer and its asymmetric allocation obstruction
apply to their stated reference-comparison method.

Replay from the repository root with assertions enabled.
This calculation uses about 1.3 GB of working memory.

~~~sh
(
  set -eu
  reveal=$(mktemp)
  capture=$(mktemp)
  trap 'rm -f "$capture" "$reveal"' EXIT
  c++ -std=c++17 -O3 -Wall -Wextra -Werror experiments/quantum-geometry/replay/flat-product-phase-product-reveal.cpp -lcrypto -o "$reveal"
  "$reveal" > "$capture"
  python3 -B experiments/quantum-geometry/replay/flat-product-phase-product-converse.py --direct "$capture"
)
~~~

The arbitrary conditional joint-TV upper bound at 104.49 ppm and
the 279-copy certificate through 47.529815 ppm apply by class
inclusion. The identity law supplies the nominal 278-copy exclusion.
Radius nesting gives minimum 279 on \([0,47.529815]\) ppm and
minimum 280 on \([52.9,104.49]\) ppm in the independent
product, separated local-setting with shared randomness, and
arbitrary conditional joint-TV models by this direct converse. The
selective converse below extends the 280-copy interval downward.
The product witness increases disagreeing live masses,
so the neutral-reset guarantee through 132.2211 ppm applies to
its own restricted class only.

## Selective full-record converse at 52.80912573 ppm

Use the same 16 fixed fixtures with class sign \(xycz\) and fresh
independent unfiltered copies. Allow all 25 midpoint PVM settings and
all 25 fine outcomes per setting, a fixture-independent random tape,
full causal adaptation and terminal randomization. A controller may
know the readout law and stop early. Padding with idle shots reduces
every hard budget of at most 279 copies to the 279-step experiment.

At radius \(p\) ppm put \(d=p/10^6\). On each live Alice pair use a
fresh symmetric sign swap of probability \(125d/(8k)\), where \(k=2\)
at Alice setting 4 and \(k=1\) at the other settings. Bob uses identity.
The exact raw TV conditional on the fixture, setting and past is \(d\)
at each of the five live settings and zero at idle settings. At each
live edge the agreeing and disagreeing score masses are
\(A=14/125-d/k\) and \(B=6/125+d/k\). Each score has two equiprobable
fine labels. The total hit mass \(q=A+B=4/25\) is constant, and the
neutral mass \(N=1-kq\) is uniform over its \(25-4k\) labels.

### Selective revelation and causal decoding

In the edge order \((12,03,13,02,23,01)\), the reference uses caps
\((17,17,17,17,17,22)\). An unknown edge below cap keeps its ordinary
score. At a capped unknown edge with score \(Cu\), \(u\in\{-1,1\}\),
keep the ordinary inward score. A capped outward hit gives a blank
with mass \(B\) and discloses sign \(u\) with mass
\((A-B)\mathbf{1}_{s_e=u}\). Disclosed signs remain known. The
reference pools each blank with neutral mass \(N\) and with mass
\(q\) from each known live edge.

In the visible reference state, split a pooled stay in proportion to
those component masses, which are independent of the fixture. Decode
a blank or disclosure as the outward score. For a known hit, use its
known sign to sample agreement with probability \(A/q\) and
disagreement with probability \(B/q\). Expand each score and each
neutral category uniformly over its fine labels. The decoded row
equals the physical row conditional on the fixture, chosen setting
and both pasts. Feeding these decoded observations to any physical
controller and using its next action in the reference reproduces its
full transcript law by induction. The reference uniform-prior risk
therefore bounds the physical uniform-prior risk from below, which
in turn bounds unconditional worst-fixture risk from below.

For unknown edges the posterior likelihood factors are the agreeing
or disagreeing fine mass to the power of the unsigned score. A
disclosure restricts compatibility and gives a common likelihood
factor to compatible fixtures. A pooled stay also gives a common
factor. The Bellman update maximizes the expected absolute posterior
class mean over the five live actions and idle. The fixture gauge,
companion exchange and independent sign reduction give 104472312
table entries and 721 impossible dependent-sign geometry states.

### Exact enclosure from two replay anchors

The selective replay uses integer microppm inputs \(P\) with
\(p=P/10^6\) and raw TV \(P/10^{12}\). Its common fine denominator is
\(4000000000000\). The fine agreement numerators are
\(224000000000-P\) for the double-setting edges and \(224000000000-2P\)
for the singleton edges, with each disagreeing numerator equal to
\(320000000000\) minus its agreeing numerator. The two anchor inputs
are \(52809110\) and \(52809127\).

The pinned source computes exact integer floors on \(Q=2^{48}\)
for terminal reliability and each changing probability, with the
residual assigned to stay. At most four probabilities are floored
per action and stay is at least \(17/25\). With nearest binary64 and
contraction disabled, the Bellman arithmetic contributes at most
\((9/4)2^{-53}\) per reliability step. Indeed, the coarse error bound
\((1+5h)/Q<1/100\) through \(h=279\) bounds each difference error by
\(2^{-53}\). The total changing mass is at most \(8/25\). The weighted
terms, pair sums and four-term sum are below \(1/8,1/4,1/2\) in
magnitude, respectively. Their errors together with the final addition
give the stated bound. Nonexpansiveness and the per-step row TV
bound \(4/Q\) close the coarse induction.

For a captured root \(w\), put \(\widehat R=(1-w)/2\),
\(E=279(9/4)2^{-53}/2\) and \(\eta=4/[Q(17/25)]\). The dyadic row is
entrywise at most \(1+\eta\) times its original row because only stay
can gain mass. Comparing each policy path, taking minima and allowing
for terminal flooring gives the lower risk bound
\[
 L(p)+1/20=(1-279\eta)\bigl(\widehat R-1/(2Q)-E\bigr)
\]
at either anchor, where the parenthesized risk is positive. The two
hexadecimal roots are \(\mathtt{0x1.ccccccceeaa52p-1}\) at 52.809110
ppm and \(\mathtt{0x1.cccccccc9f7d5p-1}\) at 52.809127 ppm.

For a fixed deterministic reference policy with decision fixed, its
risk is a polynomial in \(p\) since the conditional rows are affine
in raw TV. To bound its curvature, write \(U_j=a'_j/a_j\) for the
log derivative of the conditional probability of the \(j\)-th
outcome with respect to raw TV, omitting permanently absent outcomes.
The \(U_j\) are martingale differences conditional on the fixture.
The second derivative of an error event is its expectation weighted
by \((\sum_j U_j)^2-\sum_j U_j^2\). The multiplier has mean zero, so
half its expected absolute value bounds the absolute curvature.
By orthogonality this is at most \(\sum_j\mathbb E U_j^2\).
For each action the ordinary edge terms are bounded by
\(2/(k^2 B_0)\) per edge, where \(B_0=6/125\). At cap they are bounded
by \((1/B_0+4/(14/125-B_0-2(52.9)/10^6))/k^2\).
Stay adds at most \(25/17\) since its derivative has magnitude at most
one. The sum is below 85 per step for \(k=1,2\) on \([0,52.9]\) ppm.
Converting to derivatives per ppm gives
\(K=279(85)/10^{12}=4743/200000000000\).

Every fixed policy satisfies the same chord lower bound, so its
minimum does as well. For \(s=52.809110\), \(t=52.809127\) and
\(p=52.80912573\), the comparison risk minus \(1/20\) is at least
\[
 \frac{(t-p)L(s)+(p-s)L(t)}{t-s}-\frac{K}{2}(p-s)(t-p)
 =
 \frac{4077604583422684666066025840905134293}
      {5459055654197309867032576000000000000000000000000000}>0 .
\]
This certifies strict exclusion at the exact raw TV
\(5280912573/10^{14}\). The radius of this rational chord evaluation
requires no additional Bellman input unit or cap change.

The witness is admissible at every larger TV budget. The existing
280-copy joint-TV policy and nominal 278-copy exclusion therefore
give minimum 279 through the six-score endpoint below and minimum 280 on
\([52.80912573,104.49]\) ppm for stationary independent local product
readout, separated local-setting readout with hidden fresh common
randomness, calibrated separated persistent memory under the
conditional joint-TV bound, and arbitrary conditional joint-TV
readout. The physical minimax transition in the remaining open
interval is unresolved. The neutral-reset and historical direct
certificates retain their original hypotheses.

From the repository root, check the pinned source and inherited
anchor captures, recompute the exact enclosure, and reconstruct all
400 fine rows (10000 cells) at the strict witness.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-selective-witness.py
~~~

To regenerate both captures on x86-64 with AVX2, GCC with OpenMP and
64-bit OpenSSL, run the exact mixed-cap source recipe below. The
captures run sequentially. Each needs several GiB of working memory.

~~~sh
(
  set -eu
  replay=experiments/quantum-geometry/replay
  out=$(mktemp -d)
  trap 'rm -rf -- "$out"' EXIT
  c++ -std=c++17 -O3 -fopenmp -march=x86-64-v3 -ffp-contract=off \
    -Wall -Wextra -Werror -DSELECTIVE=1 -DCAP=17 -DZCAP=22 \
    "$replay/flat-product-phase-selective-reveal.cpp" -lcrypto -o "$out/selective"
  for units in 52809110 52809127; do
    env OMP_NUM_THREADS=8 OMP_PROC_BIND=spread OMP_PLACES=cores \
      "$out/selective" "$units" > "$out/$units.txt"
  done
  python3 -B "$replay/flat-product-phase-selective-witness.py" --captures \
    "$out/52809110.txt" "$out/52809127.txt"
)
~~~

## Full-record joint-TV converse at 52.79212439 ppm

In the fixed-fixture midpoint experiment, at raw TV
\(r=5279212439/10^{14}\) the worst-fixture risk of every causal controller
with at most 279 paid shots, maximized over laws satisfying the
conditional joint-TV constraint, is strictly greater than
\(0.050000000000082171=1/20+82171/10^{18}\).
This moves the R116 exclusion at 52.802404 ppm down by
0.01027961 ppm. Nesting the admissible balls and using the
[280-shot policy](#a-policy-with-a-uniform-history-dependent-error-bound)
gives an exact minimum of **280** on \([52.79212439,104.49]\) ppm for
arbitrary conditional joint TV. The restricted stationary and separated
classes have the stationary witness above. The exact joint-TV transition
remains open.

### Reference law at 52.792125 ppm

Use all 25 registered settings and 25 fine labels on fresh unfiltered
copies of a single unknown fixture \(f=(x,y,c,z)\), with class
\(\chi(f)=xycz\). The row bound is half-\(\ell^1\) TV at the true fixture,
chosen setting and complete accessible pre-shot history. Controllers
can condition on the full raw record and a fixture-independent private
tape. A shorter controller can use paid padding and ignore the extra
reports. The uniform prior used below draws the fixture once, and its
average error lower bounds the worst-fixture error.

Set \(s=5279212500/10^{14}\), \(A=14/125\) and \(B=6/125\). For the first
278 shots, use the [selective prefix](#selective-revelation-and-causal-decoding)
with caps \((17,17,17,17,17,22)\) on \((x,y,xc,yc,c,z)\).
At a setting with \(k\) registered edges, each agreement group has mass
\(A-s/k\), and each disagreement group has mass \(B+s/k\). Split each
group uniformly over its fine labels. The \(k=0\) row is nominal. At a
cap, the outward report splits into a blank of mass \(B+s/k\) and a
disclosure of mass \(A-B-2s/k\) when the outward sign is true. The
selective experiment pools the blanks, neutral labels and hits on
already disclosed edges into stay. Given the visible state and the
selective transition, the raw label can be decoded with probabilities
independent of the fixture. Conversely a raw adversary can keep the
selective state privately by sampling the reference flag conditional
on the fixture, state, setting and actual raw label. This realizes the
same joint law causally. The selective observer can simulate every raw
controller, and its posterior uses the surviving score likelihoods
subject to the disclosed signs.

For that posterior \(w\) and each last action \(a\), let \(p_{f,a}(y)\)
be the nominal grouped row, \(g_y=\sum_f w_f\chi(f)p_{f,a}(y)\),
\(m=\sum_y g_y\) and \(W_a=\sum_y |g_y|\). Take a vector \(d\) with the
signs of \(g\), \(|d_y|\le |g_y|\), and positive and negative masses
each equal to \(b=\min(s,\sum_y(g_y)_+,\sum_y(-g_y)_+)\), using the
registered order of the groups. The shifted row \(p_{f,a}-\chi(f)d\) is normalized
and positive because every group has mass at least \(B>s\).
Uniform splitting gives fine TV \(b\), and taking mixtures over hidden
states at a fixed fixture and action preserves the TV budget. The
last-shot signed gap is \(g-d\), so optimal terminal reliability is
\(\max(|m|,\max_a W_a-2s)\). Maximizing the expected reliability
backward over the selective prefix gives the informed Bayes reliability
for the constructed law.

The native recurrence at \(s\) has 104472312 states and binary64 root
\(v=\mathtt{0x1.ccccccccb0d9dp-1}\). With \(G=2^{48}\), the terminal
reliability error is below \(5/G\), and prefix floating-point error is
below \((9/4)2^{-53}\) per update. The prefix recurrence floors each
changing probability on the \(G\)-grid and assigns the residual to
stay. The exact stay mass is at least \(17/25\), so every dyadic row
entry is at most \(1+\eta\) times its exact counterpart for
\(\eta=4/(G(17/25))\). Bellman sup-norm nonexpansiveness adds the
rounding errors. Exact path weights dominate dyadic path weights by at
least \(1-278\eta\), which bounds the nonnegative terminal error cost.
The exact reference risk lower bound is
\[
 L=(1-278\eta)\frac{1-v-5/G-278(9/4)2^{-53}}2
   =\frac{1077503010323743914679058489703}
          {21550060203879899825443954491392}.
\]

### Likelihood transfer to the exclusion radius

At \(r\), use the balanced prefix at \(r\) with the same conditional
reference flag lift and use \((r/s)d\) for the last row. This is an
admissible causal raw law. Write \(P\) for the target law at \(r\),
\(Q\) for the reference law at \(s\), and \(Z=dQ/dP\) on the augmented
record. The prior, private tape, controller actions and conditional
flag probabilities cancel. Fine labels in a group have equal ratios.

The prefix ratio for one live edge uses
\(P_0=(A-r,B+r,1-A-B)\) and \(Q_0=(A-s,B+s,1-A-B)\).
It dominates the idle and shared-edge ratios in convex order by
comparing \(\mathbb E_P[(Z-t)_+]\) at all knots of the one-step
ratios. For the last row let \(\delta=s-r\). A group gaining mass from
\(P\) to \(Q\) has \(P\)-mass at least \(B\), and a group losing mass
has \(P\)-mass at least \(B-r\). Total gains and losses are each at
most \(\delta\). For \(t\ge 1\) the one-step call is bounded above
by \((\delta-(t-1)B)_+\). For \(t\le 1\) the put is bounded above by
\((\delta-(1-t)(B-r))_+\). These are the corresponding payoffs of the
unit-mean ratio with rows
\[
 P_*=(B-r,B,1-2B+r),\qquad Q_*=(B-s,B+\delta,1-2B+r).
\]
Backward conditioning then bounds convex payoffs of the adaptive
product by the product of 278 independent \(Q_0/P_0\) ratios and one
independent \(Q_*/P_*\) ratio. Each next comparison preserves
convexity in the product already accumulated.

Use the threshold \(t=(Q_{0,1}/P_{0,1})^{27}
(Q_{0,2}/P_{0,2})^{19}\), with indices 1 and 2 denoting agreement
and disagreement. Let \(P_>,Q_>\) be the strict tail masses of that
comparison product above \(t\). For any controller error event \(E\),
\[
 L\le Q(E)\le tP(E)+\mathbb E_P[(Z-t)_+]
       \le tP(E)+Q_>-tP_>.
\]
Thus \(P(E)\ge P_>+(L-Q_>)/t\). The integer tail calculation uses
denominator \((10^{14})^{279}\). Direct enumeration of all 117180
lattice states matches the four strict-tail and tie numerators from
the monotone binomial-tail calculation, with 77531 strict-tail
states and one tie. The exact bound exceeds
\(0.050000000000082171\).

### Exclusion replay

From the repository root, the checker authenticates the R116 inputs
and R117 native capture, reconstructs the 400 nominal fine rows, and
emits the exact reference and transfer fractions.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-r117-exclusion.py
~~~

To regenerate the reference capture, use GCC 12.2.0 with OpenMP and
64-bit OpenSSL on x86-64 with AVX2. Allow several GiB of working RAM.

~~~sh
(
  set -eu
  replay=experiments/quantum-geometry/replay
  out=$(mktemp -d)
  trap 'rm -rf -- "$out"' EXIT
  c++ -std=c++17 -O3 -fopenmp -march=x86-64-v3 -ffp-contract=off \
    -Wall -Wextra -Werror "$replay/flat-product-phase-final-class-shift.cpp" \
    -lcrypto -o "$out/final-class-shift"
  env OMP_NUM_THREADS=8 OMP_PROC_BIND=spread OMP_PLACES=cores \
    "$out/final-class-shift" 5279212500 > "$out/5279212500.txt"
  cmp "$out/5279212500.txt" "$replay/phase-r117-exclusion-captures/5279212500.txt"
  python3 -B "$replay/flat-product-phase-r117-exclusion.py" \
    --capture "$out/5279212500.txt"
)
~~~

## Full-record joint-TV converse at 52.78870000 ppm

At raw conditional joint TV \(r=527887/10^{10}\), every causal controller
with at most 279 paid shots has worst-fixture risk strictly greater than
\(0.050000000308218495\) under an admissible causal readout law. This moves
the R117 endpoint down by 0.00342439 ppm. Together with the 280-shot policy
through 104.49 ppm, the exact minimum is **280** on
\([52.78870000,104.49]\) ppm in the arbitrary conditional joint-TV family.

### Fixed experiment and selective prefix

One unknown fixture \(f=(x,y,c,z)\in\{-1,1\}^4\) persists on fresh unfiltered
specimens, with class \(\chi_f=xycz\). Use all 25 product settings and 25
fine labels per setting. The adversary can depend on the true fixture,
current setting and complete accessible history and retain private state.
Each conditional fine row is within raw half-\(\ell^1\) TV \(r\) of the
true fixture's nominal row. Controllers can use the full causal raw
record and fixture-independent private randomness.

The exact Born replay checks all 400 rows and 10,000 fine cells, the
fixture classes and PVMs of the midpoint experiment. The edge marks in
order are \(x,y,xc,yc,c,z\), with settings
\((4,0),(4,0),(2,3),(1,2),(0,1),(3,4)\). Each live edge contributes
two groups of two equiprobable fine labels, with group masses
\(A=14/125\) on agreement and \(B=6/125\) on disagreement.
The neutral group has mass \(1-4k/25\) at a setting with \(k\) live
edges, with individual labels of mass \(1/25\). Uniform splitting preserves
TV and recovers the fine Born law.

The first 277 shots use the selective prefix and causal decoder above,
at the exact target radius, with caps \((17,17,17,17,17,22)\).
For \(k>0\) use balanced raw group masses \(A-r/k,B+r/k\).
Idle is nominal. Below cap a signed hit changes its score by the
reported sign. At cap an outward hit splits into an undisclosed blank
of mass \(B+r/k\) and, when its sign is true, a disclosure of mass
\(A-B-2r/k\). Pool blanks, neutral labels and hits of disclosed edges
into stay. A disclosed edge's sign freezes. Given the oriented augmented
state, action and transition, the raw decoder samples the contributing
fixed masses within stay and uniformly splits each corresponding fine
group. Its law is independent of the fixture because disclosed signs are
already known. Moves and disclosures retain their raw sign. The raw
adversary can keep the flags privately by conditional sampling given the
realized raw report and fixture. The augmented observer can simulate
every raw controller.

The uniform prior draws the fixture once. The posterior is zero on
incompatible disclosed signs. Each undisclosed score \(s_e\) contributes
\((A-r/k)^{|s_e|}\) or \((B+r/k)^{|s_e|}\) according to agreement with
its orientation. Disclosure factors are constant on compatible fixtures.
The posterior factors into \((x,y,c)\) and \(z\). Fixture sign relabeling,
simultaneous exchange of \(x,y\) and their companions, and reversal of \(z\)
preserve the action set, reliabilities and selective transitions. Use
canonical geometry states and the magnitude of \(z\), or its disclosed
flag. The oriented decoder distinguishes both moves at magnitude zero
even when their canonical child coincides. Transport endgame choices back
from canonical coordinates by a fixed deterministic symmetry choice.

### A causal transport on shot 278

For nonnegative unnormalized fixture weights \(w\), write
\(M=\sum_f w_f\), \(C=\sum_f\chi_f w_f\), and
\(g_{a,j}=\sum_f\chi_f w_f p_{f,a,j}\), where \(p_{f,a,j}\) is the
nominal grouped row. The last-shot class shift gives the reliability
\[
 F(w)=\max\{|C|,\max_a(\sum_j|g_{a,j}|-2rM)\}.
\]
For \(M>0\), take
\(b=\min(r,\sum_j(g_{a,j}/M)_+,\sum_j(-g_{a,j}/M)_+)\).
Choose \(d_j\) with the sign of the gap, magnitude at most
\(|g_{a,j}|/M\) and positive and negative masses both \(b\).
The row \(p_{f,a,j}-\chi_f d_j\) sums to one, has entries at least
\(B-r>0\), and has TV \(b\). Its total gap has absolute sum
\(\max(|C|,\sum_j|g_{a,j}|-2rM)\). At \(M=0\) use \(F=0\) and any
admissible row. Idle scores \(|C|\), as does stopping. Uniform splitting
adds no fixture information within a group.

On shot 278 allow the selective branch. When the undisclosed \(z\)
magnitude is 0 or 1, also construct a grouped raw row \(q\) with
no disclosure. At normalized posterior \(w\), score it by the complete
last-shot action maximum
\[
 H(q;w)=\sum_j F((w_fq_{f,j})_f).
\]
Start at the balanced raw row. At the trial row each report's
maximizing linear piece of \(F\), chosen using the approximated weights,
has coefficients \(\chi_f\operatorname{sgn}C\) for stopping and
\(\chi_f\sum_k\operatorname{sgn}(g_{a,k})p_{f,a,k}-2r\) for the indicated
final action, with sign \(+1\) at zero. For each fixture separately
propose its nominal row plus \(r\) at a group of least coefficient and
minus \(r\) at a group of greatest coefficient. Coincident groups give
zero transport. Evaluate mixtures of the current row and the proposal
with fractions \(1,1/2,1/4\), retain a lower-scoring choice and use at
most two iterations. Idle is nominal. Every proposal is legal regardless
of how the coefficient order is chosen. The floating choices specify
discrete indices and dyadic fractions, designating exact rational rows
at radius \(r\). Convexity ensures their admissibility.

For each setting take the smaller exact reliability of the designated
raw row and the inherited selective branch, then maximize over settings.
Outside the stated \(z\) slice use the selective branch. Branch selection
depends on the augmented past and current setting, so it is known to the
augmented observer before the shot. The final posterior on the transport
branch has weights \(w_fq_{f,j}\). On a selective branch use the
inherited decoder. At fixed fixture, full raw history and setting,
conditioning out the hidden flags gives a mixture of rows in the same TV
ball. This constructs a causal adversary. For exact Bellman root
reliability \(V\), the uniform-prior optimal error of the augmented
observer is \((1-V)/2\), which lower bounds each raw controller's
worst-fixture risk. Padding and ignoring reports includes every smaller
paid cap.

### Rational numerical enclosure

Set \(G=2^{48}\) and \(u=2^{-53}\). Posterior and predictive probability
preparation uses OpenSSL BIGNUM. Floor each moving mass to the \(G\)-grid
and assign the residual to stay. At most four moving masses imply row TV
at most \(4/G\) from the exact row, changing a continuation in \([0,1]\)
by at most \(4/G\). A one-shot value's product of the two factored
posterior summaries has error at most \(2/G+u\), using their exact
dyadic floors. Subtraction of twice the radius adds at most \(2/G+u\).
The maxima thus give error below \(5/G\). Expectations, minima and
maxima are nonexpansive in the sup norm.

The balanced and extreme approximate row coordinates differ from the
exact coordinates by at most \(34u\), accounting for the radius floor,
nominal division and addition. A dyadic mixture adds at most \(3u\) per
iteration, so two iterations give at most \(40u\) per coordinate.
The product of individually floored geometry and \(z\) posterior
factors has \(L^1\) error at most \(10/G+16u=336u\).
Over all unnormalized report weights of a row, the \(L^1\) error is
at most \(336u+5(40u)+80u=616u\), using the exact row sums, at most
16 fixtures and five groups. On nonnegative weights \(F\) is
\((1+2r)\)-Lipschitz in \(L^1\), since each nominal row sums to one.

For the arithmetic in \(F\) each approximated report has mass below
1.01. Summing at most 16 signed weights or masses adds error at most
\(32u\). With \(C_e\) the signed mass of fixtures having positive edge
\(e\), the numerators \(6C+8C_e\) and \(14C-8C_e\) have errors below
\(1024u\), including multiplication and addition. An absolute-value
pair contributes at most \(2064u\), and the neutral numerator
\(85|C|\) or \(105|C|\) contributes less than \(3500u\).
Adding up to two pairs and dividing by 125 gives less than \(70u\)
in the resulting reliability, including rounding. Subtracting \(2rM\)
adds less than \(74u\). Allow \(160u\) per report and \(10u\) for the
sum across reports. Together with \(616u(1+2r)\) this gives candidate
score error below \(128/G\). The inherited shot-278 branch has error
at most \(5/G+4/G+1/G\). Minima and maxima keep the larger
\(128/G\) allowance.

For the prefix, values within 0.01 of \([0,1]\), with moving weights
summing to at most \(8/25\), suffice to bound increments and intermediate
sums in absolute value by 2. IEEE binary64 round-to-nearest with
contraction disabled introduces at most \(2u\) error per subtraction,
product or addition. Four differences, four products, three internal
sums and the final addition give \(24u<1/G\). Including probability
floors, allow \(5/G\) per prefix step. Induction keeps error below
0.01 throughout and gives the total reliability allowance
\[
 \eta=(128+277\cdot5)/G=1513/G.
\]
Parse the captured binary64 root \(v\) from its hexadecimal
representation. At the exact target radius the root is
~~~text
0x1.ccccccc7756bap-1
~~~
and
\[
 V\le v+\eta,\qquad
 \frac{1-v-\eta}{2}=\frac{450359965513235}{9007199254740992}
 >0.050000000308218495>\frac1{20}.
\]
Every endpoint uses rows at its own radius.

### Scope and replay

Nesting the conditional TV balls carries the exclusion to every larger
radius in the arbitrary conditional joint-TV family. The inherited
280-shot policy at \(10449/10^8\), with caps \((10,10,9,9,11)\), has
worst-fixture risk at most \(499999725/10^{10}\) under the same
conditional calibration. The switched continuation from #3025 uses the
original R115 anchor at \(49224000/10^{12}\) and bounds risk at
\(49230159/10^{12}\) by \(4999999999404/10^{14}\). The nominal
full-label 278-copy exclusion continues to give the exact minimum of
279 through that radius, since nominal readout belongs to every
calibrated ball. See the
[switched continuation](#switched-joint-tv-continuation-through-49230159-ppm).

The new exclusion is certified for arbitrary conditional joint TV.
The prior stationary balanced product witness at 52.80912573 ppm belongs
to all four registered families. Stationary independent local product
readout, separated local-setting readout with hidden fresh shared
randomness, and calibrated separated persistent memory retain their
previously established exclusion bounds. The conditional score-TV
certificate requires its additional score-law constraint. The
joint-TV transition within the remaining open interval is unresolved.
The two-shot search uses a restricted \(z\) slice and finite proposals.
The 5,837,065 rounded improvements exceeding \(10^{-12}\) are a search
diagnostic. The capture at 52.79200000 ppm also certifies exclusion.
At 52.75000000 ppm the computed lower bound is below \(1/20\) and
supplies neither an exclusion nor a feasible-policy certificate.

The checker authenticates the inherited final-class-shift source,
physical model, deterministic generator and transport header, and the
original captures and exits. It checks the rational enclosure and
reconstructs all nominal Born rows. The optional audit reconstructs
35 candidate rows from emitted moves, verifies TV on the 25 fine
labels and implements the last-shot shift in exact rational arithmetic.
The full target replay regenerates the C++ source from the hash-pinned
parent and requires a byte-identical capture. The 104,472,312 states
require several GiB of working RAM. Use GCC 12.2.0, OpenMP and 64-bit
OpenSSL on x86-64 with AVX2.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-r119-exclusion.py --audit
python3 -B experiments/quantum-geometry/replay/flat-product-phase-r119-exclusion.py --native
~~~


## Uniform six-score certificate through 49.21447271 ppm

The fixed 16-fixture experiment admits one deterministic score-adaptive
279-shot controller, with an independent fair terminal draw at ties,
whose worst-fixture error is strictly below \(1/20\) at every radius up
to \(4921447271/100000000000000\) in raw TV. The bound applies to arbitrary
conditional joint-TV readout and hence to every registered calibrated
class listed above. Conditioning on the selected setting, true fixture
and accessible past averages any hidden readout randomness. Every shot
counts, including idle measurements and stays. The nominal law belongs
to all four classes, so its 278-copy converse makes the minimum exactly
279 over this closed interval.

### Six scores and endpoint risks

In fixture order \((x,y,c,z)\) the class is the sign of \(xycz\).
Use signed scores for \((x,y,xc,yc,c,z)\) with caps
\((11,11,11,11,3,12)\). The live settings \((4,0),(2,3),(1,2),(0,1),(3,4)\)
observe respectively the pair \(x,y\) and the four singleton scores in
order. Score each active rectangle by \(-uv\) from its port signs.
The shared hits are disjoint. A score stays fixed after reaching its
cap. At fixed truth, orient the scores by their true edge signs.
Each active oriented hit has nominal probabilities \(14/125\) for
agreement and \(6/125\) for disagreement. All other labels stay at the
current score. The exact Born replay covers 400 fixture-setting rows,
10,000 fine cells and 512 combinations including capped rectangles.

The action table is fixed before evaluating the TV risk. Construct it
using a planning law that transfers 37.5 ppm from agreement to
disagreement per shared rectangle and 50 ppm per singleton. The total
hit mass on a live score is constant, so the planning posterior
depends on its signed hit count and stays contribute a common factor.
The planner floors posterior-predictive hit probabilities to a
\(2^{30}\) grid, assigns residual mass to stay, and floors the selected
nonnegative increase in reliability. Ties use the first action in the
order shared, \(xc\), \(yc\), idle, \(c\), \(z\).
The action key sorts the magnitude pairs for \((x,xc)\), \((y,yc)\)
and reduces the first five score signs by the eight fixture flips on
the nonzero support. The \(z\) score contributes its magnitude. A
strict pair reversal swaps the two companion actions on return to
physical coordinates. The final classifier uses the exact planning
posterior class sign. Orienting by the true signs leaves the action key
and pair reversal invariant and multiplies both the posterior class
sign and true class by the same character.

For the fixed action table use the conditional joint-TV Bellman rule
\(\mathbb E_{\rm nominal}v+t(\max v-\min v)\) at raw radius \(t\).
The maximizing transfer is attainable on fine labels throughout the
endpoint calculations because every fine mass is at least \(3/125\)
and each recipient has room. Induction therefore gives the exact worst
risk before rounding, even for history-dependent rows. Ceiling on a
\(10^{12}\) grid adds at most one unit per shot by sup-norm contraction.
For the balanced-law calculation use the fixed stationary channel in
which Alice swaps signs on the active pairs and Bob is the identity.
Agreement loses \(t/k\) and disagreement gains \(t/k\) per active
rectangle, where \(k\) counts the original rectangles of the setting
before any score is capped. The same ceiling enclosure applies to
that fixed-law recurrence.

| Readout model at the stated radius | Radius (ppm) | Fixed-controller risk interval in \(10^{-12}\) units |
| --- | ---: | ---: |
| Arbitrary conditional joint TV | 48 | \([49989765122,49989765401]\) |
| Arbitrary conditional joint TV | 50 | \([50006616700,50006616979]\) |
| Known stationary balanced product law | 52 | \([49993707870,49993708149]\) |

The lower end at 50 ppm exceeds \(1/20\) for this controller in the
conditional joint-TV model. The 52 ppm success applies to the single
balanced channel. The 52.80912573 ppm exclusion above applies to all
279-shot causal controllers and follows from a separate witness.

### Exact interpolation for the uniform guarantee

Use raw TV units and write \(a=48/10^6\), \(b=50/10^6\). For a fixed
fixture and any admissible law at an interior radius \(e\), condition
on the score history and project the fine outcomes to their next
score. The action is fixed by the score history. Convexity and
projection preserve the TV bound. Write each projected row as
\(r+ed\) for its nominal row \(r\), so \(d\) has total mass zero and
each of its positive and negative parts has mass at most one.
Use \(d=0\) at histories of zero probability. The rows \(r+td\) for
\(t\in[a,b]\) preserve the same successor support and have masses at
least \(m=6/125-b=959/20000\). Distribute the mass of each successor
over its fine labels by the nominal conditional fractions. The
lifted row has raw TV equal to the projected TV and is admissible at
radius \(t\).

Let \(f(t)=\mathbb E_t L\) for the terminal error indicator \(L\),
including the independent tie draw. At step \(j\) write \(D_j\) for
\(d\) at the observed successor divided by its probability under
\(r+td\). The conditional first moment of \(D_j\) given the past is
zero, and its conditional second moment is at most \(2/m\).
For \(S_j=\sum_{i\le j} D_i\) and \(T_j=\sum_{i<k\le j}D_iD_k\), the
increments of \(T_j\) are \(S_{j-1}D_j\). For \(n=279\),
orthogonality of martingale increments gives
\[
 \mathbb E_tT_n=0,\qquad
 \mathbb E_t T_n^2\le (2/m)^2 n(n-1)/2.
\]
Differentiating the finite product of affine transition factors gives
\(f''(t)=2\mathbb E_t[L T_n]\). By TV-ball inclusion the risk of every
lifted law on this segment is at most the upper endpoint envelope
\(B=50006616979/10^{12}<1/2\). As \(u(1-u)\) increases for \(u\) in
\([0,1/2]\), the variance of \(L\) is at most \(B(1-B)\).
Cauchy–Schwarz with \(L-\mathbb E_tL\) gives
\[
 |f''(t)|^2\le 4B(1-B)(2/m)^2 n(n-1)/2
 =\frac{1842328450058335853656731579}{143700156250000000000}.
\]
The squared bound lies between \(3580^2\) and \(3581^2\), giving
the integer curvature bound \(K=3581\).
With \(A=49989765401/10^{12}\) and \(w=(e-a)/(b-a)\), the chord bound is
\[
 f(e) \le (1-w)A+wB+\frac K2(e-a)(b-e).
\]
It holds for every chosen interior law and hence for the worst risk.
The original R103 certificate used \(\operatorname{Var}(L)\le1/4\)
and \(K=8220\) at 49.2142 ppm, with exact margin
\(211424351/2500000000000000000\) below \(1/20\).
At 49.21447271 ppm, the \(K=3581\) chord gives the strict margin
\(1193473017186221/20000000000000000000000000000\). Its next grid point
49.21447272 ppm has a negative chord margin for this \(K\).
Radius nesting gives the uniform guarantee at every smaller budget.
The direct certificate below extends this uniform upper bound using
a revised controller.

### Replay

Check the pinned endpoint captures, exact rows and interpolation from
the repository root. The selective witness entry point
above checks the lower bound separately.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-observable-audit.py
~~~

To regenerate the endpoint capture, use C++17 and 64-bit OpenSSL.
The native recurrence visits 1,610,947 planning states and 48,972,175
oriented states. It requires about 1.5 GiB of working memory and
writes a small executable and capture.

~~~sh
(
  set -eu
  replay=experiments/quantum-geometry/replay
  out=$(mktemp -d)
  trap 'rm -rf -- "$out"' EXIT
  g++ -O3 -std=c++17 -Wall -Wextra -Werror -ffp-contract=off \
    "$replay/flat-product-phase-observable-policy.cpp" -o "$out/phase-policy" -lcrypto
  "$out/phase-policy" 11 11 3 12 50000 75000 48000 50000 b52000 > "$out/endpoints.txt"
  python3 -B "$replay/flat-product-phase-observable-audit.py" --capture "$out/endpoints.txt"
)
~~~

## Direct six-score certificate through 49.223 ppm

The same fixed 16 fixtures, fresh independent unfiltered copies, 25
midpoint setting pairs and full joint labels admit a revised 279-shot
controller at raw TV \(49223/10^9\). The scores, cap absorption,
action key, \(2^{30}\) planning grid, action tie order and terminal
posterior rule are as above. Set the caps to \((12,12,12,12,4,13)\)
in order \((x,y,xc,yc,c,z)\). The planning surrogate transfers 25 ppm
per shared rectangle and 50 ppm per singleton from agreement to
disagreement. The action depends only on those six capped signed scores
and the remaining shots, with the companion action restored on strict
pair reversal and an independent fair draw at any terminal tie.

Evaluate this fixed controller directly against every conditional
joint-TV law. For each fixture, chosen setting and accessible history,
the nominal successor expectation increases by at most the radius
times the successor spread. The exact row audit verifies that every
fine label has mass between \(3/125\) and \(7/125\), so moving
\(49223/10^9\) between fine labels realizing the minimum and maximum
is feasible. If all labels give the same loss, the spread is zero.
Orientation by the true edge signs leaves the action key invariant
and makes the terminal loss and nominal oriented rows identical
across fixtures. The backward calculation therefore bounds
unconditional worst-fixture error even under history-dependent
readout, with hidden readout randomness averaged in the conditional
row. All shots count, including idle measurements and stays.

Ceiling each robust Bellman update on the \(10^{12}\) grid adds
at most 279 units at the root by sup-norm nonexpansiveness of the row
maximum. The exact worst risk at 49.223 ppm lies in
\([49999999452,49999999731]/10^{12}\). Its upper endpoint is
\(269/10^{12}\) below \(1/20\). Radius nesting and the nominal
278-copy converse yield minimum 279 throughout the closed interval
\([0,49.223]\) ppm in all four registered classes. The refined
certificates below extend the closed 279-copy interval to
49.223906146 ppm.

The Python audit above checks both pinned captures. The following
regenerates the direct endpoint with GCC, OpenMP and 64-bit OpenSSL,
then checks its exact output against the pinned capture. The direct
recurrence visits 3,107,230 planning states and 94,921,875 oriented
states, with roughly 3 GiB of working memory.

~~~sh
(
  set -eu
  export LC_ALL=C OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE
  replay=experiments/quantum-geometry/replay
  out=$(mktemp -d)
  trap 'rm -rf -- "$out"' EXIT
  g++ -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra -Werror -ffp-contract=off \
    "$replay/flat-product-phase-observable-policy.cpp" -o "$out/phase-policy" -lcrypto
  "$out/phase-policy" 12 12 4 13 50000 50000 49223 > "$out/direct.txt"
  python3 -B "$replay/flat-product-phase-observable-audit.py" --direct-capture "$out/direct.txt"
)
~~~

## Refined six-score certificate through 49.223880 ppm

The fixture is one fixed unknown \((x,y,c,z)\in\{-1,1\}^4\), with
NPT class iff \(xycz=+1\). The experiment uses fresh, independent,
unfiltered copies, the 25 registered midpoint PVM setting pairs and
their 25 raw joint labels. Calibration means raw joint total variation
from the nominal Born row at each true fixture, selected setting and
accessible history. Hidden readout randomness is averaged conditional
on that history. The objective is unconditional worst-fixture,
worst-law classification error at most \(1/20\). Every measured copy
costs one, including an idle measurement, a stay and an outcome on an
already capped rectangle.

Use caps \((13,13,13,13,5,14)\) on \((x,y,xc,yc,c,z)\). The live
settings in score order are \((4,0),(4,0),(2,3),(1,2),(0,1),(3,4)\).
Idle uses \((0,0)\). Update an active score by \(-uv\) on a matching
rectangle and freeze it at either cap. Shared hits are disjoint. The
planning surrogate transfers 25 ppm per shared rectangle and 50 ppm
per singleton from agreement to disagreement. Use the exact surrogate
posterior and the preceding \(2^{30}\)-grid planner, including its
tie order shared, \(xc\), \(yc\), idle, \(c\), \(z\) and restoration
of the companion action on a strict pair swap. Use the exact
surrogate posterior class sign at shot 279 and an independent fair
draw at a tie.

In true orientation each active edge has nominal hit masses \(14/125\)
and \(6/125\) for agreement and disagreement. Assign residual mass to
stay. The action key is invariant under fixture sign flips, and the
terminal posterior sign transforms by the same character as the true
class. This gives the same oriented recursion for every fixture.
For continuation loss \(v\), the maximum over each conditional row is
\[
 \mathbb E_{\mathrm{nominal}} v+t(\max v-\min v).
\]
Each raw label has nominal mass in \([3/125,7/125]\). Through 100 ppm
there is enough mass and room to transfer \(t\) between distinct
labels attaining the extremes. With zero spread the nominal row
attains the maximum. Backward induction bounds every admissible
full-history law and attains the bound with one such row at each
time and score. The terminal losses \(0,1/2,1\) are exact on the
\(10^{14}\) grid. A rounded row is the ceiling of the exact
continuation value in grid units. Monotonicity and sup-norm
nonexpansiveness give an enclosure of width 279 grid units after 279
steps.

| Raw TV radius | Worst joint-TV risk for these caps | Strict margin |
| --- | --- | --- |
| \(49223880/10^{12}\) (49.223880 ppm) | \([4999999977692,4999999977971]/10^{14}\) | \(22029/10^{14}\) below \(1/20\) |
| \(49224/10^9\) (49.224 ppm) | \([50000000647,50000000926]/10^{12}\) | \(647/10^{12}\) above \(1/20\) |

Nesting extends the passing bound to the closed interval from zero
through 49.223880 ppm. The nominal identity law belongs to all four
classes and has the full-label 278-copy lower bound
\(2276575517214829069/45515100937101770752>1/20\).
Ignored-shot padding covers every smaller hard cap. Thus the minimum
is 279 on the closed interval for stationary independent local
product readout, separated local-setting readout with hidden fresh
shared randomness, calibrated separated persistent memory, and
arbitrary conditional joint-TV readout. Each class uses the
conditional calibration above.

The failure at 49.224 ppm applies to this fixed controller under
arbitrary conditional joint TV. The stationary balanced product law
at 52.80912573 ppm excludes every 279-copy causal controller with
access to full raw histories and all 25 settings. That witness belongs
to all four classes and has exact lower risk margin
\(\frac{4077604583422684666066025840905134293}{5459055654197309867032576000000000000000000000}\).
The 280-copy guarantee holds through 104.49 ppm. The
[switched policy](#switched-joint-tv-continuation-through-4923212989-ppm) extends
the passing range through 49.23212989 ppm. The minimax transition above that
radius remains open and may differ by class.

### Terminal votes on the preceding action table

For caps \((12,12,12,12,4,13)\), fix the preceding action table and
allow arbitrary NPT vote probabilities at terminal scores fixed by a
class-reversing fixture sign change. Keep the original
posterior vote at all other scores. Worst joint-TV risk is convex in
the terminal vote probabilities and invariant under the 16 fixture
sign changes with the corresponding class relabeling. The nominal
rows and their projected TV balls are equivariant under these
changes. Every projected row lifts by redistributing each successor
mass in nominal proportions within its raw-label bin, preserving TV.
At each declared score, pairing each group element with its product
by a class reversal that fixes the score averages the terminal vote
to \(1/2\). Convexity then makes the original fair-tie vote a
minimizer over this family.

At \(r_0=49224/10^9\) the preceding controller has risk in
\([50000007879,50000008158]/10^{12}\). Fix a maximizing row transfer
plan at \(r_0\) and reduce each transfer to \(t\le r_0\). Along this
path each projected mass is at least \(m=6/125-r_0\). The log
likelihood derivative is a sum of 279 conditionally centered
increments, each with conditional variance at most \(2/m\).
The loss variance is at most \(u(1-u)\), where
\(u=50000008158/10^{12}<1/2\). Cauchy–Schwarz gives a risk slope
bounded by 24 since \(279(2/m)u(1-u)<24^2\). The margin at
49.223672 ppm is therefore at least \(7/10^{12}\), and at
49.223880 ppm it is at least \(4999/10^{12}\). This obstruction
covers the specified terminal scores and fixed action table under
arbitrary conditional joint TV.

### Refined replay

From the repository root run the observable audit with the R107
option. The audit verifies the policy source and the byte-for-byte
captures by SHA-256, checks the exact rows and recomputes the margins.
The refined capture is the published native R107 stdout for caps
\((13,13,13,13,5,14)\) and raw-TV numerator 49223880. The separate
physical-witness replay checks both pinned anchors and its strict
lower margin.

~~~sh
replay=experiments/quantum-geometry/replay
python3 -B "$replay/flat-product-phase-observable-audit.py" --r107
python3 -B "$replay/flat-product-phase-selective-witness.py"
~~~

The native recurrence uses 5,527,365 planning states and 169,529,679
oriented states. It needs about 5.2 GiB of working memory and writes a
small executable and capture. The fine branch preserves the planning
grid and uses an exact split of the joint-TV numerator in 64-bit
integers. The following command regenerates the refined capture with
GCC, OpenMP and 64-bit OpenSSL.

~~~sh
(
  set -eu
  export LC_ALL=C OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE
  replay=experiments/quantum-geometry/replay
  out=$(mktemp -d)
  trap 'rm -rf -- "$out"' EXIT
  g++ -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra -Werror -ffp-contract=off \
    "$replay/flat-product-phase-observable-policy.cpp" -o "$out/phase-policy" -lcrypto
  "$out/phase-policy" --joint-tv-fine 13 13 5 14 50000 50000 49223880 > "$out/refined.txt"
  python3 -B "$replay/flat-product-phase-observable-audit.py" --r107 "$out/refined.txt"
)
~~~

## Fixed-action joint-TV endpoint 49.223906146 ppm

The R107 action table and terminal vote above give minimum paid hard cap
**279** on the closed interval from zero through 49.223906146 ppm in each
of the four conditional raw-TV classes. The fixed controller and the
terminal-vote families specified below have worst risk strictly above
\(1/20\) from 49.223906480 ppm under arbitrary conditional joint TV.
The [switched policy](#switched-joint-tv-continuation-through-4923212989-ppm)
reaches 49.23212989 ppm in the same model.

Keep the fixed unknown fixture, fresh independent unfiltered copies,
25 midpoint PVM setting pairs, 25 raw joint labels and calibration
conditional on true fixture, selected setting and full accessible
pre-shot history. Hidden branches are averaged under this conditioning.
Every measurement is paid. Use caps \((13,13,13,13,5,14)\), planning
parameters \((t,p)=(50000,50000)\), planning grid \(2^{30}\), and the
surrogate posterior vote with the private fair tie coin. The exact
projected Bellman maximum and the \(279/10^{14}\) enclosure width
are as in the preceding refined certificate.

The extended pinned native fine capture adds the two adjacent radii
below using the identical landed evaluator.

| Raw TV radius (ppm) | Exact worst-risk enclosure |
| --- | --- |
| 49.223906 | \([4999999999598,4999999999877]/10^{14}\) |
| 49.223907 | \([5000000000440,5000000000719]/10^{14}\) |

Write \(l,a,b,c\) for 49.223880, 49.223906, 49.223907, 49.23 ppm,
respectively, expressed in raw-TV units. Let \(L_j,U_j\) be the
captured lower and upper risk bounds. For each fixture and every
fixed choice of ordered successor transfers (or zero transfer) at
each time and score, the risk \(f(r)\) is a polynomial in \(r\).
The exact worst risk \(R(r)\) is the maximum of this finite family
on \([0,c]\). The row \(q_i\) of a plan is nominal plus
\(r(e_j-e_k)\) or nominal itself. These rows are attainable in the
raw ball. The conditional log-density increments \(g_i=q_i'/q_i\)
have mean zero and conditional second moment at most
\(2/m\), where \(m=6/125-c>0\). The second density derivative relative
to the density is \(2\sum_{i<j}g_i g_j\). Grouping by \(j\) gives
orthogonal martingale differences and its second moment is at most
\(4(2/m)^2\binom{279}{2}\). Its mean is zero. The terminal error
takes values in \([0,1]\) and has variance at most
\(U_c(1-U_c)\), since \(f(r)\le R(c)\le U_c<1/2\) by nesting.
Cauchy–Schwarz and the exact inequality
\[
 4(2/m)^2\binom{279}{2}U_c(1-U_c)<3581^2
\]
give \(|f''(r)|<K=3581\).

For \(a\le r\le b\), the upper chord for every plan and Taylor's
inequality for a plan attaining \(R(b)\), using \(f(c)\le U_c\),
give respectively
\[
\begin{aligned}
 R(r)&\le U_a+(U_b-U_a)\frac{r-a}{b-a}
               +\frac K2(r-a)(b-r),\
 R(r)&\ge L_b-(b-r)\left(\frac{U_c-L_b}{c-b}
                           +\frac K2(c-r)\right).
end{aligned}
\]
At \(r=49223906146/10^{15}\), the former is strictly below \(1/20\)
by \(339999888376649/500000000000000000000000000000\).
At \(r=49223906480/10^{15}\), the latter is strictly above \(1/20\)
by \(2942599428775611/423125000000000000000000000000\).
The immediately inward \(10^{-15}\) grid points 49223906147 and
49223906479 do not settle their respective inequalities. Nesting
extends the passing and failing conclusions outward. The nominal
full-label 278-copy lower bound
\(2276575517214829069/45515100937101770752>1/20\) and ignored-shot
padding establish the hard-cap minimum for the closed passing interval.

On \([a,b]\) the exact baseline risk is strictly increasing.
For \(a\le x<y\le b\), Taylor at \(l\) for a plan attaining \(R(x)\)
and at \(c\) for a plan attaining \(R(y)\), followed by the curvature
bound on \([x,y]\), give
\[
 8(y-x)<R(y)-R(x)<(17/2)(y-x).
\]
Indeed the lower slope guard is
\((L_a-U_l)/(b-l)-K(b-l)/2-K(b-a)>8\) and the upper guard is
\((U_c-L_a)/(c-b)+K(c-a)/2+K(b-a)<17/2\).
The finite maximum is continuous, so the baseline has a unique
crossing of \(1/20\) strictly inside the transported bracket of width
0.000000334 ppm.

### Fixed-action terminal families

Keep every action entry fixed at its R107 value. Decoder-only tuning
uses integer parameters \((t,p)\) at the terminal vote. For penalty
\(q\) define
\(T_q(k)=\operatorname{sgn}(k)((224000000-q)^{|k|}-
(96000000+q)^{|k|})/((224000000-q)^{|k|}+(96000000+q)^{|k|})\).
With \(A,B,C,D,E\) the first five \(T_q\) values at penalties
\((p,p,2t,2t,2t)\), summing the fixture characters gives the sign
of \(BC+AD+ABE+CDE\), times the sign of the \(z\) score.
The sign is zero for \(z=0\). The formula is equivariant under
the 16 fixture flips and invariant under companion pair exchange.
The terminal enumeration uses these symmetries of the vote.

There are 368491 five-coordinate representatives, including 2203
structural ties and 169 additional ties. The latter have zero
\(c\)-score, matched nonzero magnitudes for each pair and negative
four-score sign product, so the two remaining terms cancel for all
matched-pair tuning. Exact integer interval arithmetic with
denominator \(10^{22}\) bounds the signed powers at parameter
rectangle endpoints. Across \([49990,50010]^2\), 86 non-tied
representatives require direct integer likelihood comparisons.
Exactly 230 parameter pairs yield the unchanged vote. On the integer
diagonal the maximal connected unchanged interval through the anchor
is \([49974,50001]\). At 49973 the score \((-2,7,2,6,3,1)\)
changes from PPT to NPT. At 50002 the score \((-2,8,2,7,2,1)\)
changes from NPT to PPT. These are full-box vote comparisons whose
reachability and effects on risk are open.

Combine the unchanged decoder tunings with the following freedoms
on the same fixed R107 action table.

- Arbitrary score-only terminal probabilities at structural terminal
  scores, with baseline votes elsewhere.
- Arbitrary fine-label terminal probabilities at pre-final score
  and final likelihood-group pairs for which the union of the
  pre-score support and reported hit edge admits a class-reversing
  fixture flip. Include frozen hits in this union and neutral groups
  with no extra edge.

Worst joint-TV risk is convex in the terminal probability kernel,
since each preceding law is fixed independently of the private
terminal coin. Fine labels within a group have identical likelihood
for every fixture and permuting those labels preserves TV.
Average these permutations, then average all 16 fixture flips
with the associated class relabeling. The fixed action table is
invariant under fixture flips, and the projected dynamics and raw TV
balls are equivariant. On a structural score or group pair a
class-reversing stabilizer forces the average vote to be fair.
Both variation domains are invariant under these transformations.
On their complement the unchanged baseline vote is already
equivariant. The averaged decoder is the baseline, which belongs
to the family and minimizes its worst risk. This proves the combined
family obstruction from 49.223906480 ppm onward under arbitrary
conditional joint TV.

The full box contains 6332463 structural terminal scores (48 support
patterns) and 37856 additional surrogate ties. Across all 25 settings
and every pre-score, the forced raw terminal domain has 220629083
likelihood-group pairs and 3930445279 fine-label pairs. These counts
range over the full finite box and possible settings. Occupancy
and selected-action counts are separate questions.

The same averaging argument applies to a separately declared
fixed-action family of terminal kernels on full likelihood-group
histories that vary only when a class-reversing flip fixes the entire
history. Here the support is the union of every reported hit edge,
including frozen and subsequently cancelled hits. A zero final
score alone does not establish this history stabilizer.

Action replanning, nonstructural terminal votes and general use of
earlier raw history lie outside the declared families. For example, a legal
controller can select \((4,0)\) on the first fourteen shots. On a
prefix of thirteen positive \(x\) hits the score freezes at \(+13\).
Store whether shot 14 agrees with that frozen sign. On shot 15
choose \((2,3)\) after agreement and \((1,2)\) after disagreement,
with any admissible default on other prefixes. Both histories have
the same time and capped score. Each specified group contains two
fine labels with mass at least \(3/125-r>0\) near the endpoint,
so both branches are reachable. The risk of this example is open.
The family exclusion also leaves the 37856 nonstructural ties
available for other terminal kernels.

The separate conditional score-TV band 52.793959796132 to 52.8 ppm
uses caps \((12,12,12,12,4,13)\), parameters \((52808,52808)\), and
an additional TV bound of \(6040203868/10^{18}\) on the observed
next censored-score law relative to the stationary balanced reference. The unrestricted
minimum at 52.8 ppm remains open between 279 and 280.

### Exact replay

From the repository root, check the original landed source hashes,
fine and coarse captures, exit records, exact Born rows, nominal
converse and rational transport, then enumerate the terminal
families independently using exact integers.

~~~sh
replay=experiments/quantum-geometry/replay
python3 -B "$replay/flat-product-phase-joint-tv.py"
python3 -B "$replay/flat-product-phase-joint-tv-structure.py"
~~~

The fine capture and nominal converse are the original exit-zero
native outputs. The coarse capture is the inherited R107 capture.
The compact replay uses those outputs and computes
the rational transport and chamber directly. To regenerate the
native anchors independently use GCC, OpenMP, 64-bit OpenSSL and
Node. The native recurrence needs roughly 5.2 GiB of memory.

~~~sh
(
  set -eu
  export LC_ALL=C OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE
  replay=experiments/quantum-geometry/replay
  out=$(mktemp -d)
  trap 'rm -rf -- "$out"' EXIT
  g++ -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra -Werror -ffp-contract=off \
    "$replay/flat-product-phase-observable-policy.cpp" -o "$out/phase-policy" -lcrypto
  "$out/phase-policy" --joint-tv-fine 13 13 5 14 50000 50000 49223880 49223906 49223907 > "$out/fine.txt"
  printf '0\n' > "$out/fine.exit"
  "$out/phase-policy" 13 13 5 14 50000 50000 49224 49230 > "$out/coarse.txt"
  printf '0\n' > "$out/coarse.exit"
  node --max-old-space-size=512 "$replay/flat-product-phase-censored-bellman.js" 14 14 14 14 278 > "$out/nominal.jsonl"
  printf '0\n' > "$out/nominal.exit"
  python3 -B "$replay/flat-product-phase-joint-tv.py" \
    --fine "$out/fine.txt" --fine-exit "$out/fine.exit" \
    --coarse "$out/coarse.txt" --coarse-exit "$out/coarse.exit" \
    --nominal "$out/nominal.jsonl" --nominal-exit "$out/nominal.exit"
)
~~~

## Weighted full-record converse at 49.224 ppm

Fix one fixture \(f=(x,y,c,z)\in\{-1,+1\}^4\) for all 279 paid
shots, with terminal class \(\chi(f)=xycz\). The nominal experiment
uses fresh independent unfiltered copies and the 25 midpoint product
settings, each with 25 raw cells. At each history, the conditional
reported row given the true fixture and the chosen setting may vary
by half-\(\ell^1\) TV at most \(r\) from its nominal row. The TV balls
constrain each fixture and history node separately. Controllers may
use the full causal label history,
including frozen-score reports, and fixture-independent private
randomization. An early decision can be padded with ignored paid shots.

For a strictly positive prior \(w\) with \(\sum_f w_f=1\), let
\(S_{279}(w)=\inf_\pi\sum_f w_f\sup_Q
\Pr_{f,\pi,Q}(\text{error})\). This weighted risk is a lower bound on
the optimum worst-fixture risk. Use the stationary balanced sign-swap
law at \(r=6153/125000000\) as a feasible choice for each fixture.
With \(k\) live edges, each edge has agreement and disagreement masses
\(A-r/k\) and \(B+r/k\), where \(A=14/125\) and \(B=6/125\).
Neutral masses stay fixed. Raw TV equals \(r\) on live settings and
zero on idle settings.

For any fixed controller let \(P\) be the joint law of the fixture and
full transcript at \(r\), with prior \(w\). Let \(Q\) use the same
controller, the uniform prior \(u\), and the balanced law at
\(s=5280912573/10^{14}\). The
[selective full-record converse](#selective-full-record-converse-at-5280912573-ppm)
gives \(Q(\text{error})\ge L\), where \(L\) is \(1/20\) plus the
strict margin in its replay. The controller's kernels cancel in
the likelihood ratio when its randomization and decision are included
in the transcript. Each live row contributes conditional chi-square
\((s-r)^2[1/(A-r/k)+1/(B+r/k)]/k\), maximized at \(k=1\).
Write \(b=279(s-r)^2[1/(A-r)+1/(B+r)]<1\). The initial second
moment \(\sum_f u_f^2/w_f\) appears once, since the same fixture
persists. Iterated conditional expectation and
\((1+b/279)^{279}\le 1/(1-b)\) give the joint chi-square upper bound
\(D(w)=(\sum_f u_f^2/w_f)/(1-b)-1\).

If \(P(\text{error})=p\), Cauchy–Schwarz on the centered error
indicator gives \(L\le p+\sqrt{p(1-p)D(w)}\). For \(0<x<L<1/2\),
the right side is increasing up to \(1/2\). When
\((L-x)^2>x(1-x)D(w)\), continuity gives a uniform gap above \(x\)
for all controllers, proving \(S_{279}(w)>x\). Exact arithmetic gives
these strict lower bounds.

| Prior \(w_f\) | Strict lower bound |
| --- | ---: |
| \(1/16\) | \(24964434109/500000000000\) |
| \((1+z/10000)/16\) | \(49925610833/1000000000000\) |

Both bounds lie below \(1/20\) and give lower risk bounds for the
same model as the switched certificate below.

The replay checks the inherited selective-revelation captures and
rational margin, all raw rows for both radii, and the squared
inequalities at each claimed point and the next \(10^{-12}\) grid
point. It uses the retained native Bellman anchors.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-weighted-support.py
~~~

### Finite likelihood lattice at 49.224 ppm

Keep the same once-sampled fixture and the two stationary comparison
laws. Given a fixture, let \(Z=dQ/dP\) be the likelihood ratio of the
full transcript from the reference radius to \(49.224\) ppm. The
controller chooses actions and takes its random draws by the same
kernels under both laws. Those kernels cancel in \(Z\). A prior tilt
contributes its density ratio once, before the first shot.

The conditional single-shot ratio has at most three values, one for
each of agreement, disagreement, and neutral. An idle setting gives
ratio one. The one-live-edge setting dominates the idle and
two-live-edge ratios in convex order. The replay compares
\(\mathbb E[(Z_1-t)_+]\) at every knot of the three distributions.
The call functions are affine between knots and have equal outer
pieces because the ratios have mean one. Backward induction gives
the same domination by the product of 279 independent one-edge
ratios for the full adaptive transcript. At each step the expected
future call is convex in the current ratio, and the conditional
one-step comparison applies at each possible history.

For an error event \(E\) and \(t>0\), write
\(Q(E)\le tP(E)+\mathbb E_P[(Z-t)_+]\). Evaluate the call on the
dominating lattice, using trinomial counts and the initial prior
stratum. At the verified pivot the reference lower bound lies
strictly between its open and closed upper-tail masses. Filling that
tie to reach the reference lower bound gives the exact relaxation
for this likelihood-ratio comparison. The integer replay gives
strict weighted-risk lower bounds \(0.049965124813059915\) for the
uniform prior and \(0.049963715351277412\) for
\(w_f=(1+z/10000)/16\). The relaxed boundary lies below \(1/20\).

## Switched joint-TV endpoint 49.224 ppm

Fix one unknown fixture \(f=(x,y,c,z)\in\{-1,+1\}^4\) for the entire
run, with NPT class sign \(\chi(f)=xycz=+1\). The nominal experiment
uses fresh independent unfiltered copies and 25 midpoint product PVM
setting pairs, each with 25 raw joint labels. Given \(f\), the selected
setting and the full accessible pre-shot history, the reported row
may lie anywhere in the half-\(\ell^1\) TV ball of radius \(r\) about
its nominal row. The row choices are independent constraints at
each fixture and history, so causal readout may depend arbitrarily
on that history. All measurements count, including shots with no
score change and reports on frozen coordinates.

Use the six scores for \((x,y,xc,yc,c,z)\), caps
\((14,14,14,14,5,14)\), planning parameters \((50000,50000)\), and
planning grid \(2^{30}\). Each hit contributes \(-uv\) on its
registered rectangle. The available setting codes for this policy
are \((4,0),(2,3),(1,2),(0,0),(0,1),(3,4)\).
The original planner supplies the action when more than 24 shots
remain. In the last 24 layers, the switched selector averages the
unrounded action increments over the 16 fixture orientations,
weighted by the planning surrogate. It takes the first minimizing
action when the weighted improvement over the original action
exceeds one unit on the risk grid. This constructs a deterministic
table from the score and time using binary64 arithmetic. The
terminal vote uses the exact surrogate class margin with an
independent fair coin at a tie.

For the generated table, the integer recurrence evaluates the
full conditional TV maximum \(p\cdot v + r(\max v-\min v)\).
The raw-label extremizers can transfer all of \(r\), since the
nominal mass of every raw label is at least \(3/125\). Fixture
sign equivariance makes the oriented risk common to all 16 fixtures.
At \(r=49224000/10^{12}=6153/125000000\), the exact worst-risk
enclosure is \([4999993124140,4999993124419]/10^{14}\), with
upper slack \(6875581/10^{14}\) below \(1/20\).

The nominal identity law is feasible throughout the interval.
The inherited full-record converse gives worst-fixture risk at least
\(2276575517214829069/45515100937101770752>1/20\) for every
278-shot controller with all 25 settings, full raw histories and
fixture-independent private randomization. Ignored-shot padding
excludes smaller hard caps, and nesting of the row balls extends
the switched certificate to smaller radii. The minimum paid hard
cap is therefore **279** on \([0,49.224]\) ppm. The minimax risk
within this interval and the exact transition above it remain open.

### Switched replay

From the repository root, check the R115 source and capture and
replay the exact #2992 nominal converse and the independent #3006
lattice.

~~~sh
(
  set -eu
  replay=experiments/quantum-geometry/replay
  capture="$replay/phase-r115-switched-captures"
  sha256sum -c <<EOF
3f2b6bc9ac4c8db896b304ccd1be84ff2d4273a2b528b12eb160bff26c0b9493  $replay/flat-product-phase-switched-policy.cpp
6d7fe2b81024b514ad311b6f4636054cabc0497c829bb72c9fa50b428a2cc35c  $capture/switched.txt
9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa  $capture/switched-build.exit
9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa  $capture/switched.exit
EOF
  python3 -B "$replay/flat-product-phase-joint-tv.py"
  python3 -B "$replay/flat-product-phase-weighted-support.py"
)
~~~

To regenerate the switched capture, use GCC 12.2.0 with OpenMP,
64-bit OpenSSL and the flags below. Allow roughly 11 GiB of RAM
for the full tables.
The [nominal native replay](#exact-replay) regenerates the 278-shot
anchor.

~~~sh
(
  set -eu
  export LC_ALL=C OMP_NUM_THREADS=16 OMP_DYNAMIC=FALSE
  replay=experiments/quantum-geometry/replay
  out=$(mktemp -d)
  trap 'rm -rf -- "$out"' EXIT
  g++ -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra -Werror -ffp-contract=off \
    "$replay/flat-product-phase-switched-policy.cpp" -o "$out/switched" -lcrypto
  "$out/switched" --joint-tv-fine 14 14 5 14 50000 50000 49224000 > "$out/switched.txt"
  cmp "$replay/phase-r115-switched-captures/switched.txt" "$out/switched.txt"
)
~~~

## Switched joint-TV continuation through 49.230159 ppm

The minimum paid hard cap is **279** throughout the closed raw-TV interval
\([0,49230159/10^{12}]\), or \([0,49.230159]\) ppm. At the right endpoint
the worst risk of the pinned policy is at most \(4999999999404/10^{14}\),
strictly below \(1/20\) by \(596/10^{14}\). The continuation uses the R115
action table and exact terminal vote certified above at
\(r_0=49224000/10^{12}\).
The uniform risk upper bound there is \(U_0=4999993124419/10^{14}\).
Use the table generated at \(r_0\) throughout the extended interval.

### Causal laws with a fixed fixture

Fix any one of the sixteen fixtures and any admissible raw law at
\(r_+=49230159/10^{12}\). Let \(p\) be the nominal raw row at the setting
chosen by the fixed policy for a given observable score history. The
conditional raw row \(q\) given that score history is a mixture over
compatible full raw histories. Every component has the same \(p\) and is
within half-L1 TV \(r_+\) of it. Consequently \(q\) is also within \(r_+\).
Define the reference row
\[
q_0 = p + (r_0/r_+)(q-p).
\]
Use this row on every full history that projects to the indicated score
history. It defines an admissible causal raw law at \(r_0\) for the same
fixture. At histories of probability zero under the wider law, take \(q=p\).
Both laws have positive mass on every nominal raw label at all relevant
histories because each nominal raw probability is at least \(3/125\) and
\(r_+<3/125\).

Let \(P,Q\) be the laws of the score trajectory induced by these reference
and wider rows, respectively. The wider law constructed by conditioning
has the same score-trajectory distribution as the original raw adversary.
The TV difference between the two conditional score rows is at most
\(\delta=r_+-r_0\), since the conditional raw rows differ by at most
\((1-r_0/r_+)r_+=\delta\) and projection contracts TV. Every nonempty
nominal score successor has mass at least \(6/125\). The live disagreement
and agreement groups have respective masses \(6/125\) and \(14/125\) per
live coordinate. The stay group has mass \(1-20k/125\) with \(k\le 2\)
live coordinates for the selected setting, and includes frozen labels.
Thus each feasible reference successor has mass at least
\(a=6/125-r_0=47950776000/10^{12}\).

### Comparison of trajectory likelihood ratios

Under \(P\), the one-step conditional likelihood ratio \(\ell\) of the
wider score kernel against the reference satisfies, at every history,
\[
1-t\le \ell\le 1+t,\qquad
E_P[(\ell-1)_+\mid\mathrm{past}]
= E_P[(1-\ell)_+\mid\mathrm{past}]\le\delta,\qquad t=\delta/a.
\]
The support bound follows from the TV bound on each component and the
reference mass floor. For any convex function \(g\), bounding each side
of \(g\) by the secants through \(1-t,1,1+t\) gives
\[
E_P[g(\ell)\mid\mathrm{past}]
 \le a\,g(1-t)+(1-2a)\,g(1)+a\,g(1+t).
\]
Indeed the two conditional excess moments are equal, and the sum of the
two secant increments \(g(1-t)+g(1+t)-2g(1)\) is nonnegative. The ratio
between their common moment and \(t\) is at most \(\delta/t=a\).

Let \(L\) be the 279-shot likelihood ratio \(dQ/dP\). Apply the conditional
bound to \(g(x)=F(\lambda x)\), where \(F\) is convex and \(\lambda\) is
the likelihood ratio accumulated on that prefix. The operator taking
\(F(\lambda)\) to the mixture of \(F(\lambda(1-t)),F(\lambda)\) and
\(F(\lambda(1+t))\) preserves convexity. Backward induction therefore
bounds \(E_P F(L)\) by the same expectation for a product of 279 independent
factors \(1-t,1,1+t\) with probabilities \(a,1-2a,a\).

Let \(b\) be the terminal conditional error for the fixed fixture, with
the fair tie coin integrated out so \(0\le b\le1\). For every
\(\alpha\ge 0\),
\[
E_Q[b]\le \alpha U_0 + E_P[(L-\alpha)_+].
\]
This follows from \(E_P b\le U_0\) and
\(b(L-\alpha)\le(L-\alpha)_+\). Apply the product bound to the convex
function \(F(l)=(l-\alpha)_+\).

### Exact arithmetic

Choose \(\alpha=(1+t)^8\). For plus and minus counts \(i,j\), the product
likelihood equals \((1+t)^{i-j}(1-t^2)^j\). It exceeds \(\alpha\) exactly
when \(i-j>8\). The upper direction for \(i-j\le8\) is immediate. If
\(i-j\ge9\), then \((1+t)(1-t^2)^{279}>1\) by
\(279t(1+t)<1\) and Bernoulli's inequality.

Write \(T(p_+,p_-,p_0)\) for the probability that the sum of 279
independent steps \(+1,-1,0\) exceeds 8 under those probabilities. The
product expectation of \(F\) is
\[
T(a+\delta,a-\delta,1-2a) - \alpha T(a,a,1-2a).
\]
The first term follows by weighting the reference trinomial path by its
product likelihood. The integer calculation iterates the three-term
convolution with row weights \(A+d,A-d,10^{12}-2A\) for the wider
trinomial and \(A,A,10^{12}-2A\) for the reference, where
\(A=47950776000\) and \(d=6159\). Each path law has denominator
\((10^{12})^{279}\). A second calculation enumerates multinomial counts
and evaluates the positive part directly. Both give the same upward
rounding of the bound to denominator \(10^{14}\), namely
\(4999999999404/10^{14}\). At 49.230160 ppm the comparison gives an upper
bound of \(5000000000521/10^{14}\). The sharp feasibility radius remains open.

### Exact minimum paid cap

Nesting of conditional TV balls gives the 279-shot upper bound at every
smaller radius with the same policy. The original #2992 nominal
full-record converse gives worst risk at least
\(2276575517214829069/45515100937101770752>1/20\) for any 278-shot
controller with all 25 settings, full causal labels and
fixture-independent private randomness. The nominal identity law belongs to every calibrated ball.
A controller with a smaller paid cap could pad to 278 and ignore the
additional shots. The same converse consequently excludes all caps
below 279 on the entire extended interval.

The proof concerns the fixed-fixture experiment with arbitrary
history-dependent joint raw TV. The separate conditional score-TV
certificate uses an additional score-law constraint. The 49.224 ppm
likelihood lattice uses stationary comparison laws to bound weighted
risk from below. Those lower bounds lie below \(1/20\). The selective 52.80912573 ppm result supplies a
full-record 279-shot exclusion under its stated premises.

### Continuation replay

From the repository root, replay the Born rows and both exact
continuation calculations. The checker verifies the switched source,
the anchor capture and its two exit records. It checks 400 raw rows
and 512 projections against the physical model. Integer convolution
and multinomial enumeration agree at both grid points.

~~~sh
replay=experiments/quantum-geometry/replay
python3 -B "$replay/flat-product-phase-switched-continuation.py"
python3 -B "$replay/flat-product-phase-joint-tv.py"
python3 -B "$replay/flat-product-phase-weighted-support.py"
~~~

## Switched joint-TV curvature continuation through 49.232099 ppm

The exact minimum paid hard cap is **279** for the closed interval
\([0,49232099/10^{12}]\), or \([0,49.232099]\) ppm. Use the R115 final-24
action table generated at \(a=49224000/10^{12}\), with the exact surrogate
terminal class vote and independent fair tie coin, throughout the interval.
Its verified upper risk at \(a\) is \(B=4999993124419/10^{14}\).

### Nominal lower bound for the fixed witness

The six signed scores have caps \((14,14,14,14,5,14)\) in the order
\((x,y,xc,yc,c,z)\). Under the nominal law the likelihood of each full
score history factors into agreement and disagreement weights \(14/125\)
and \(6/125\) per live hit. Zero increments have fixture-independent
weight, and freeze retains the score at its boundary. The ratio of
likelihoods for opposite edge signs is \((7/3)^{S_e}\), so the signed
scores suffice for uniform-prior prediction within this score-control
problem. The exact optimal terminal reliability is the absolute posterior
class mean. Maximizing expected reliability over the six actions gives
the capped nominal Bayes optimum. The fixture sign flips, the independent
\(z\) flip and exchange of the two magnitude pairs preserve the optimal
value. The generated fixed policy is sign-equivariant because the sign
flips preserve its canonical state and its pair-swap flag. Its terminal
margin changes by the class character, so its nominal error is the same
for each of the 16 true fixtures, hence at least the capped Bayes optimum.

With planning parameters \((0,0)\) and grid \(Q=2^{30}\), the original
planner geometry and recurrence give root grid reliability
\(967255345/Q\) on 7,347,990 representative states at horizon 279. The
nominal-only replay below omits the unused action table and orientation
phase. The terminal reliability is floored. At most four live predictive
hit probabilities are floored to units \(1/Q\), with the missing mass
assigned to stay. For the exact row \(p\) and rounded stochastic row \(g\),
\(p_i\ge\beta g_i\) componentwise, where
\[
\beta=\frac{17Q}{17Q+100}=\frac{4563402752}{4563402777},
\]
since the exact stay probability is at least \(17/25\) and the rounded
stay increases by at most \(4/Q\). Aggregating outcomes with common
successors preserves the inequality. The integer recurrence floors the
maximizing reliability increment, with idle guaranteeing a nonnegative
increment. In risk units this rounds up by at most \(E=1/(2Q)\).
If \(r_h\) is the exact minimum Bayes risk and \(R_h\) its grid risk,
then \(r_0\ge R_0-E\). Nonnegativity of the exact risks and the row
inequality give by induction
\[
r_h\ge\beta\min_a E_g r_{h-1}
\ge\beta^h\left(R_h-(h+1)E\right).
\]
The root grid risk is \(106486479/2147483648\). Downward rounding of the
resulting rational bound at \(h=279\) to grid \(10^{14}\) gives
\(L=4958642471569/10^{14}\). Every true fixture's nominal risk for the
fixed R115 policy is at least \(L\).

### Arbitrary conditional raw laws

Fix a true fixture and a law at any radius \(r\in[a,T]\), with
\(T=1/20000\). Given the entire score history the setting is fixed.
Conditioning the raw row on this history averages full-history rows
with the same nominal row \(p\), so the averaged row \(q\) is still in
the radius-\(r\) ball. This includes hidden randomness averaged under
conditioning on the fixture and the accessible past. Choose \(q=p\) at
zero-probability prefixes. Define the raw kernel at every such prefix by
\(p+t(q-p)/r\) for \(0\le t\le T\). Its rows are stochastic because
\(3/125>T\) is a lower bound on all nominal raw masses. At \(t=r\) it
reproduces the original score-trajectory law, at \(t=a\) it is an
admissible anchor law and at \(t=0\) it is nominal. The table is frozen,
so the affine directions depend on the prefix and are fixed in \(t\).

Write the projected row as \(p_i(t)=p_i(0)+t u_i\). Projection contracts
TV, so \(\sum_i u_i=0\) and each of the positive and negative direction
masses is at most one. Every nonempty nominal successor has mass at
least \(6/125\), including the stay group. Consequently
\[
\sum_i\frac{u_i^2}{p_i(t)}\le\frac{2}{6/125-T}=V=\frac{40000}{959}.
\]
For the fixed fixture let \(b\in[0,1]\) be the terminal conditional
error with the independent tie coin integrated out. Write \(F(t)=E_t b\).
The affine row factors make this a finite polynomial. Under the law at
\(t\) let \(Z_j=u_i/p_i(t)\) for the realized successor on shot \(j\).
These are martingale differences with conditional second moment at
most \(V\). For \(S_j=\sum_{i\le j}Z_i\) and
\(M_H=\sum_{j=1}^H S_{j-1} Z_j\), orthogonality gives
\[
 E_t S_j^2\le j V,\qquad E_t M_H=0,\qquad
 E_t M_H^2\le V^2\binom H2,\qquad H=279.
\]
Differentiating the path products twice gives \(F''(t)=2E_t bM_H\).
Centering \(b\) and using \(b^2\le b\) yields
\[
 |F''(t)|^2\le4F(t)(1-F(t))V^2\binom H2.
\]
The anchor upper bounds \(F(t)\) for \(t\le a\) by ball nesting. For
\(t\ge a\), sequential maximal coupling at common score prefixes gives
trajectory TV at most \(H(t-a)\). Throughout \([0,T]\) we therefore have
\[
F(t)\le M=B+H(T-a)=5021643524419/10^{14}<1/2.
\]
The exact comparison \(4M(1-M)V^2\binom H2<3588^2\) gives
\(|F''|\le C=3588\). Integrate \(F'(a)-F'(s)\le C(a-s)\) on
\([0,a]\) using \(F(a)\le B\) and \(F(0)\ge L\). A second integration
on \([a,r]\) proves the uniform upper
\[
F(r)\le B+(r-a)\left(\frac{B-L}{a}+\frac{Cr}{2}\right).
\]
This proof permits arbitrary causal dependence on the full accessible
raw history while the fixture remains fixed. All 279 copies are paid,
including idle, stay and frozen-edge reports.

### Endpoint arithmetic and scope

| Radius (ppm) | Upper risk numerator on grid \(10^{14}\) | Strict pass |
| ---: | ---: | --- |
| 49.232099 | 4999999999522 | yes |
| 49.232100 | 5000000000371 | no |

The unrounded upper at 49.232099 ppm is
\(7324999999298935368618621/146500000000000000000000000\). Its upward
rounding leaves a strict margin of \(478/10^{14}\). At 49.232100 ppm
the unrounded comparison already exceeds \(1/20\). This certifies the
closed interval through 49.232099 ppm by nesting. The next grid point
is outside the scope of this curvature certificate. The inherited
full-record nominal converse gives a lower risk of
\(2276575517214829069/45515100937101770752>1/20\) at 278 shots for all
25 settings, full raw histories and fixture-independent private
randomness. The nominal law is feasible in every ball and ignored-shot
padding excludes smaller caps. Thus the paid minimum throughout the
certified interval is exactly 279.

R119 also generated a separate final-48 table at 49.240000 ppm, changing
only the last-layer selection count from 24 to 48. The completed native
run encloses its worst risk in \([5000002801028,5000002801307]/10^{14}\).
Both endpoints exceed \(1/20\), establishing failure for that generated
table at that radius. The universal minimax transition remains open.

### Curvature replay

The compact replay verifies source and capture hashes, native exit
records, all 16 fixtures, the five local PVMs, 400 raw rows, 512 live
projections, the nominal full-record converse and exact rounding.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-switched-curvature.py
~~~

To regenerate the R119 nominal-only capture from the pinned planner,
use GCC 12.2.0 with OpenMP and 64-bit OpenSSL. The generator checks the
exact hash of its derived source. This run needs only the nominal
planner tables.

~~~sh
(
  set -eu
  export LC_ALL=C OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE
  replay=experiments/quantum-geometry/replay
  capture="$replay/phase-r119-curvature-captures"
  out=$(mktemp -d)
  trap 'rm -rf -- "$out"' EXIT
  python3 -B "$replay/flat-product-phase-switched-curvature.py" --emit-source nominal > "$out/nominal.cpp"
  g++ -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra -Werror -ffp-contract=off \
    "$out/nominal.cpp" -o "$out/nominal" -lcrypto
  "$out/nominal" > "$out/nominal-plan.out"
  cmp "$capture/nominal-plan.out" "$out/nominal-plan.out"
)
~~~

The final-48 diagnostic can be regenerated with `--emit-source switched48`,
the same compiler flags, `OMP_NUM_THREADS=16`, and native arguments
`--joint-tv-fine 14 14 5 14 50000 50000 49240000`. Its original capture
is `phase-r119-curvature-captures/run48.out`. This full oriented replay
requires roughly 11 GiB of RAM.

## Switched joint-TV continuation through 49.23212989 ppm

For the fixed-fixture experiment with arbitrary causal conditional raw
joint half-\(\ell^1\) TV, the exact minimum paid hard cap is **279** on
\([0,4923212989/10^{14}]\), or \([0,49.23212989]\) ppm. This extends the
curvature certificate by 0.00003089 ppm with the same R115 final-24
policy frozen at \(a=49224000/10^{12}\). The exact 280-shot interval is
\([52.384866,104.49]\) ppm by the [full-history converse](#full-history-joint-tv-converse-at-52384866-ppm).
The open interval between the two guarantees has width 3.15273611 ppm.

### Reduction to a three-outcome comparison

Fix a true fixture and an admissible raw law at the target radius \(r\).
Given the entire score prefix, the frozen policy fixes the next
setting. The conditional fine row \(q\) averages raw-history rows
about the same nominal row \(p\), so its TV distance from \(p\) is at
most \(r\). At a null prefix take \(q=p\). The affine fine row
\(p+t(q-p)/r\) is stochastic for \(0\le t\le r\), with TV at most \(t\).
It gives the original score-path law at \(t=r\), an admissible anchor
law at \(t=a\), and the nominal law at \(t=0\).

Project each fine row to score successors and write it as
\(\bar p+tu\). The direction sums to zero and
\(s=\sum_i(u_i)_+\le 1\). For \(s>0\), choose the direction \(e_i-e_j\)
with weight \((u_i)_+(-u_j)_+/s\) for each \(u_i>0>u_j\). Assign the
remaining weight \(1-s\) to the zero direction. For \(s=0\), use only
the zero direction. All nonempty nominal successors have mass at least
\(m=6/125\) by the exact projection check.

At each shot, draw a fresh symbol with law \((m+t,m-t,1-2m)\).
For a chosen pair \(i,j\), decode the first two symbols as \(i,j\)
and the third according to \((\bar p-m e_i-m e_j)/(1-2m)\).
The zero direction decodes all symbols according to \(\bar p\).
The resulting conditional row is \(\bar p+tu\). The direction choice
and decoder may depend on the entire previously decoded score prefix,
and are independent of \(t\).

Compose these decoders for 279 paid shots and integrate the terminal
tie coin. Conditional on the first two symbol counts \(i,j\), the
order of the 279 symbols is uniform at every \(t\). Thus one set of
conditional error values \(b_{ij}\in[0,1]\) satisfies
\[
 F(t)=\sum_{i,j}P_t(i,j)b_{ij},\qquad F(a)\le B,\qquad F(0)\ge L,
\]
where \(P_t\) is the multinomial count law,
\(B=4999993124419/10^{14}\), and \(L=4958642471569/10^{14}\).
The two risk anchors and the nominal projection check are those
established in the curvature continuation above.

### Exact certificate and scope

For nonnegative \(\lambda,\mu\), the two anchor inequalities give
\[
 F(r)\le\lambda B-\mu L+
 \sum_{i,j}\bigl(P_r(i,j)-\lambda P_a(i,j)+\mu P_0(i,j)\bigr)_+ .
\]
At \(r=4923212989/10^{14}\), use multipliers
\(\lambda=10001648168557380000000/10^{22}\) and
\(\mu=1648091546341327000/10^{22}\). The replay sums the positive
residuals over the 39,340 cells with integer arithmetic. It checks
the upper risk bound \(4999999999993/10^{14}<1/20\), with a certified
margin of \(7/10^{14}\).

At each of 49.23212989 and 49.23212990 ppm, the replay also solves for
dual multipliers with zero residuals at \((19,10)\) and \((7,20)\).
It sets the test to one on positive residuals and zero on negative
ones, then solves for the two test values at the ties. Those values
lie in \([0,1]\) and saturate both anchors, yielding equality with the
exact dual. At 49.23212990 ppm the comparison optimum is strictly
between \(5000000000001150/10^{17}\) and \(5000000000001151/10^{17}\).
The comparison optimizes over all bounded count tests satisfying the
two anchors. Feasibility of the frozen policy and the full-record
minimum at that next grid point remain open.

Nesting the TV balls proves feasibility at all smaller radii. The
nominal full-record converse gives risk at least
\(2276575517214829069/45515100937101770752>1/20\) at 278 shots.
It applies to all 25 settings, full causal raw histories and
fixture-independent controller randomness. Nominal readout belongs to
every ball, and padding with ignored paid shots covers smaller caps.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-switched-count-certificate.py
~~~

## Full-history joint-TV converse at 52.55 ppm

At raw radius \(r=1051/20000000\), the worst-fixture, worst-law risk
of every controller with a paid hard cap of at most 279 is at least
\(450361907903861/9007199254740992>1/20\). This uses a single admissible
causal law for the fixed-fixture experiment with all 25 midpoint
product-PVM settings and all 25 fine joint labels. The 280-shot policy
through 104.49 ppm then gives exact minimum **280** on
\([52.55,104.49]\) ppm. The switched-policy guarantee gives exact
minimum **279** on \([0,49.23212989]\) ppm. The open interval between
them has width 3.31787011 ppm.

### Shared-setting rows and the history available to the controller

Keep the fixture \(f=(x,y,c,z)\in\{-1,1\}^4\) fixed on fresh unfiltered
copies, with class \(xycz\). The setting \((4,0)\) has disjoint
\(x,y\) rectangles, each with nominal agreeing mass \(A=14/125\) and
disagreeing mass \(B=6/125\). Each sign group splits uniformly into
two fine labels. Write \(\alpha=A-r/2\) and \(\beta=B+r/2\). Take the
balanced selective prefix row and multiply both \(x\) sign masses
by \(1+d\) and both \(y\) sign masses by \(1-d\), leaving neutral mass
unchanged. For \(|d|\le d_* = r/(2A-r)\) the row is normalized because
both pairs originally sum to \(A+B\). The largest agreeing group is
\((1+d_*)\alpha=A\). The smallest disagreeing group is at least \(B\)
since \(r<A-B\) gives \(d_*\le r/(2B+r)\). Consequently the total
incoming mass is \(2\beta-2B=r\), giving exact half-\(\ell^1\) TV
\(r\) even after uniform fine splitting. Single-rectangle settings
keep their \(A-r,B+r\) rows and idle settings stay nominal.

With full fixture support, preserving each group's posterior requires
its new likelihood vector to be proportional to the balanced one.
Normalization across independent flips of \(x,y\) forces the two
multipliers within each edge to coincide. Write them \(1+d_x,1+d_y\).
Summing the disagreeing and agreeing differences separately gives TV
lower bounds \(r+\beta(d_x+d_y)\) and \(r-\alpha(d_x+d_y)\).
Therefore \(d_x+d_y=0\), the neutral multiplier is one, and the TV
constraint requires \(|d_x|\le d_*\). The preceding direct construction
also works after disclosures have reduced fixture support.

Use signed score caps \((17,17,17,17,17,22)\) on
\((x,y,xc,yc,c,z)\). At a cap the outward mass consists of a blank
of mass \(\beta\) plus a disclosure of mass \(\alpha-\beta\) for
agreeing fixtures, with the corresponding single-setting masses
used on other ports. Both pieces at the shared setting get the
same edge multiplier. A hit or disclosure then has its balanced
likelihood multiplied by a fixture-independent constant. Neutral
labels, cap blanks and reports on disclosed edges all pool into stay.
Each stay contribution is constant on compatible fixtures, since
disclosed signs are known. The raw-label decoder from an oriented
augmented transition thus uses fixed conditional probabilities. A
hit or disclosure fixes the sign group and permits a uniform fine
split. On stay, use the relative weights of its contributing raw labels.

For shots 1 through 277, let \(V\) be the exact continuation
reliability, with \(V_0\) the stay value. Write \(G_x,G_y\) for the
sums of balanced predictive moving weights times \(V_{\rm child}-V_0\)
on the respective edges. Set
\[
 Q=2^{48},\qquad d_0=\lfloor Qd_*\rfloor/Q=66049021885/Q .
\]
The least gain over \(d\in\{-d_0,d_0\}\) is
\[
 G_x+G_y-d_0|G_x-G_y|.
\]
Choose a minimizing sign after the setting and before the report.
The choice is a function of remaining time and the augmented state.
It is the same for all compatible fixtures. The posterior therefore
has the balanced signed-count form at every prefix state. The minimum
is invariant under exchange of \(x,y\) with their companions. Fixture
sign flips permute labels and can flip the class, preserving the
optimal reliability. Use the signed and pair-exchange quotient from
the two-shot replay. For the final two shots, pull the earlier
two-shot construction back from a deterministically chosen canonical
representative. A raw penultimate transport reports its group in the
augmented record and needs only the uniform fine split. The selective
option uses the decoder described above. The final class shift also
uses a uniform fine split within each group. [Inherited two-shot proof](#full-record-joint-tv-converse-at-5278870000-ppm)

The raw law can keep the augmentation private by sampling its
conditional transition given the actual raw report and true fixed
fixture. At each fixture, current setting and complete accessible
raw past, averaging over compatible hidden paths mixes rows from
the same convex TV ball about the nominal row. The mixing argument
holds for any adaptive controller and any fixture-independent tape.
Equivalently, an observer with the augmented record can sample an
independent controller tape, decode each raw report online, and
make the controller's next setting choice. For a fixed oriented path
including the chosen settings, its joint likelihood with the decoded
raw labels and tape factors into augmented transition likelihoods
and fixture-independent factors for decoding, tape and controller
decisions. Thus those choices add no fixture information given that
oriented path. This gives the same joint distribution of fixture,
raw history and decision in both sampling orders. It covers
arbitrary randomization and the entire raw history. The Bellman
maximum over settings and the optimal final class decision bound
the reliability of every such simulation under the uniform fixture
prior. Averaging risk over this prior gives a lower bound on worst
fixture risk. Ignored paid shots pad any smaller hard cap, and TV
ball nesting extends exclusion to larger radii.

### Native enclosure and exact comparison

The last two layers use the authenticated two-shot enclosure
\(128/Q\) at this radius. At each prefix layer, every moving
predictive weight is rounded down to the \(Q\)-grid by integer
division before conversion to binary64. For either fixed choice of
\(d\), the scaled floored row shifts less than
\(4(1+d_0)/Q<5/Q\) from moves to stay. This is a TV bound since the
row remains stochastic. It acts on the exact continuation in
\([0,1]\). Both the minimum over rows and maximum over settings
preserve the sup norm enclosure.

For arithmetic on the stored values, take \(u=2^{-53}\). The
accumulated error stays below \(0.01\), so stored differences have
magnitude at most \(1.02\). The scaled moving weights sum to at
most \(2(A+B)=8/25\). These bounds keep intermediate magnitudes
below 2, allowing \(2u\) per elementary binary64 operation under
round-to-nearest with contraction disabled. Each two-term edge sum
costs at most \(10u\), including the propagated errors in the
differences. The shared expression is \(1+d_0\) Lipschitz in the
sum of the absolute errors of the two inputs. Its sum, difference,
product and subtraction add at most \((6+2d_0)u\), and the center
addition adds \(2u\). This totals less than \(2/Q\). The check
evaluating both rows directly uses exactly representable \(1\pm d_0\).
Each of its four weighted differences costs less than \(8u\),
including the extra weight multiplication. Four running additions
and the center cost at most \(10u\), also giving less than \(2/Q\).
All other prefix settings use at most two moving terms. The resulting
reliability allowance is
\[
 E=(128+277(5+2))/Q=2067/281474976710656 .
\]
The native root \(v\) is the exact dyadic `0x1.ccccbe4ea02b6p-1`.
Round reliability up by \(E\) before converting to risk. The printed
grid column is diagnostic. The exact result is
\[
 \frac{1-v-E}{2}
 =\frac{450361907903861}{9007199254740992}
 =\frac1{20}+\frac{9725834057}{45035996273704960}.
\]

The replay authenticates the inherited source, checks 400 Born rows
and 10,000 fine cells, checks 320 rational shared-setting rows covering
interior, cap and disclosed cases, and converts the capture to an
exact risk bound. The native options require a C++17 compiler with
OpenMP and OpenSSL, x86-64-v3 binary64 arithmetic and several GiB
of RAM. Each regenerates the capture from the 279-layer recurrence.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-structural-converse.py
python3 -B experiments/quantum-geometry/replay/flat-product-phase-structural-converse.py --native
python3 -B experiments/quantum-geometry/replay/flat-product-phase-structural-converse.py --direct
~~~

The 52.384866 ppm converse below narrows the transition interval.
The converse concerns the arbitrary causal conditional joint-TV
family. Stationary, separated and other restricted laws require
separate converses.

## Full-history joint-TV converse at 52.384866 ppm

At raw conditional joint half-L1 TV radius \(r=26192433/500000000000\)
(52.384866 ppm), every randomized 279-shot controller has worst-fixture
risk strictly above \(t=500000001/10000000000\) under an explicit causal
law. The exact transfer gives a margin greater than \(10^{-10}\) over
\(1/20\). The minimum paid cap is **279** on the closed interval
from zero through 49.23212989 ppm and **280** on the closed interval
from 52.384866 through 104.49 ppm. The transition is open between
49.23212989 and 52.384866 ppm, a width of 3.15273611 ppm.

The fixture \((x,y,c,z)\) stays fixed across fresh unfiltered copies.
Its class is \(xycz\). The controller can use all 25 settings, all
25 raw labels and the entire accessible past, with a fixture-independent
random tape. Every measurement is paid. The TV ball is evaluated
conditional on the true fixture, current setting and accessible raw
past, averaging the causal law's private state. The exact Born model
has agreeing and disagreeing group masses \(A=14/125\) and
\(B=6/125\), with two fine cells per sign group and mass \(1/25\)
per neutral fine cell. The shared setting \((4,0)\) probes \(x,y\).
The singleton settings \((2,3),(1,2),(0,1),(3,4)\) probe
\(xc,yc,c,z\), respectively. The 20 idle settings are nominal.

### Native reference at 52.4 ppm

Use \(s=131/2500000\) and the R124 two-increment reference. It keeps the
caps \((17,17,17,17,17,22)\) on \((x,y,xc,yc,c,z)\), the R123 balanced
routings and the R119 final two steps. At the shared setting the
reference can also spend all of \(s\) on one mark. Put
\(a_0=A-s/2\), \(b_0=B+s/2\) and \(S=A+B\). For this full allocation
the weakened mark uses the one-increment likelihood ray with weight
\(w=1-s/(a_0-b_0)\) and a constant blank of mass \(B+s-wb_0\).
The other mark uses the one-increment weight
\(v=1-s/(2b_0)-sS/(2a_0(a_0-b_0))\) and a two-increment ray with
agreeing and disagreeing masses
\(H=sSa_0/(2b_0(a_0-b_0))\) and \(L_2=sSb_0/(2a_0(a_0-b_0))\).
Their ratio is \((a_0/b_0)^2\). At the two-increment overshoot of one,
move to the cap with masses \((L_2a_0/b_0,L_2)\) and disclose the
residual agreeing mass. At overshoot of two, stay with mass \(L_2\)
and disclose the residual agreeing mass. At a disclosed mark its true
sign is already fixed on the support.

The reference selects a branch at each state, horizon and setting
using minimum continuation reliability, with deterministic tie-breaking.
Its shared choice does not require the true fixture or controller tape. The successor and report
kernel splits each group uniformly over its fine labels. The exact
posterior after an oriented transition has the likelihood of its
destination. Conditional on that transition and the setting, the
report decoder is fixture-independent. The augmented observer can
therefore simulate the raw controller with its independent tape.
The uniform-prior augmented risk lower bound applies to every raw
controller under the reference law.

The native replay takes input \(5240000000/10^{14}\), with 277 prefix
steps and two terminal steps. With \(Q=2^{48}\) and \(u=2^{-53}\), the
analytic enclosure charges \(128/Q\) for the R119 endgame. The
two-increment row loses less than \(9/Q\) in TV from flooring moving
weights and the two scales, with the lost mass assigned to stay.
The balanced and inherited rows cost at most \(5/Q\) in TV.
Within magnitudes below two, binary64 nearest rounding with
contraction disabled costs at most \(52u<2/Q\) for the new gain.
The stochastic updates and min/max operations propagate sup-norm
error additively. The conservative reliability allowance is
\((128+277\cdot32)/Q=281/8796093022208\).
The hexadecimal root `0x1.ccccb8995243fp-1` yields the exact
reference risk lower bound \(900725347874753/18014398509481984\).

### Retraction and partial-history bound

Fix 0<r<s<B and put lambda=r/s and delta=s-r. At any joint history and setting, let p be the true-fixture nominal grouped row and q the grouped marginal of the reference kernel K for (next private state, fine label). Define a law R at radius r by drawing from the kernel

    q_r(j) = p(j) + lambda (q(j)-p(j)),
    K_r(next, fine) = K(next, fine) q_r(j)/q(j),

where j is the group of fine. Every grouped mass q(j) is positive. This rule keeps the reference conditional law of (next, fine) given j at that joint history. Because the reference splits uniformly within j, the raw marginal is the same affine retraction on the 25 fine cells. Its TV from nominal is lambda TV(q,p) <= r. Conditioning on just the true fixture, setting and accessible history mixes such rows in a convex ball of radius r. Reference choices are evaluated with reference parameters even on an R history. Mutual absolute continuity of the joint kernels ensures the reference choices are defined on all R-supported histories. This defines a single law with a fixed fixture throughout and with no dependency on the controller's unseen tape.

The one-step conditional second moment under R of the ratio K/K_r is exactly 1 + sum_j (q(j)-q_r(j))^2/q_r(j). The ratio depends only on the physical group at that joint history, even if the hidden successor branches. For a reference row set d_j=|q(j)-p(j)|. On each of the donor and recipient sets the sum of d_j is at most s. If the nominal donors have masses at least D, each donor term is bounded by (delta/s)^2 d_j^2/(D-lambda d_j). Summing gives at most delta^2/(D-r) since d/(D-lambda d) is increasing on [0,s]. For recipients with nominal masses at least B, the function d/(B+lambda d) is also increasing on [0,s], giving at most delta^2/(B+r). Take D=A in the prefix and D=B in the last two steps. The idle row is nominal. The resulting conditional chi-squared bounds are

    c_prefix = delta^2 [1/(A-r)+1/(B+r)],
    c_end    = delta^2 [1/(B-r)+1/(B+r)].

Fix any adapted controller. Include its tape with the fixture at time zero under both laws. Every action is the same function of tape and past raw history under P and R, so the partial-history likelihood ratio L_t=dP_t/dR_t is a product of the per-step ratios. Conditioning on the full joint past shows that L_t^2 divided by the product of the first t bounds (1+c_i) is a nonnegative supermartingale with initial value 1. Hence

    chi^2(P || R) <= (1+c_prefix)^277 (1+c_end)^2 - 1 <= X/(1-X),
    X = 277 c_prefix + 2 c_end < 1.

The last inequality follows from 1/(1+c_i)>=1-c_i and multiplication of factors in [0,1]. This proof uses the joint partial history at every stage and allows arbitrary raw-history adaptation.

For the terminal error event E and e=R(E), apply Cauchy-Schwarz to (L_279-1)(1_E-e) to obtain P(E)-e<=sqrt(e(1-e) chi^2(P||R)). For a rational claimed strict lower bound t with 1/20<t<L<1/2, if e<=t then P(E)-e>=L-t and e(1-e)<=t(1-t). The following single exact inequality rules that out.

    (L-t)^2 > t(1-t) X/(1-X).

Expected error under the uniform prior lower-bounds worst-fixture error for this admissible law. Padding by ignored paid shots extends the exclusion to smaller caps, since the law is causal. TV nesting extends it to larger radii. The existing independent upper policy gives the minimum paid cap exactly 280 wherever the converse interval overlaps its guarantee through 104.49 ppm.

### The target grouped law lies outside the single-increment rays

For the balanced routing branches at the full-support initial shared setting, put a_0=A-s/2, b_0=B+s/2, a=A-r/2, b=B+r/2. For a reference routing branch with smaller multiplier 1-d, where d is the positive certified dyadic at s, the target marginal on a sign group of that edge has agreeing and disagreeing likelihoods a-lambda d a_0 and b-lambda d b_0. Their difference in the R124 dual inequality is

    b q_r(agree) - a q_r(disagree) = lambda d (s-r)(A+B)/2 > 0.

Agreement/disagreement here refers to the same oriented group at f and at the R124 involution flipping x and y. On either R124 full-allocation branch the untouched edge stays nominal after retraction, with corresponding positive difference r(A+B)/2. Thus the retraction of every possible initial reference branch gives a target grouped row outside the finite stay/single-increment likelihood cone audited by R124 at r. The caps only govern the reference private memory. The partial-history likelihood product supplies the target bound without a posterior closure assumption at r.

### Exact arithmetic and replay

At \(r=26192433/500000000000\), the radius difference is
\(7567/500000000000\). The exact bounds are
\[
c_{\rm prefix}=\frac{229037956}{33620936795311338512775},\quad
c_{\rm end}=\frac{229037956}{23999971414852230854625},\quad
\frac{X}{1-X}=\frac{284512359865335968716}{149263309065097653817627964247659}.
\]
The replay evaluates the squared inequality with rational arithmetic.
It checks all 400 nominal Born rows and 10,000 fine cells, the
two-increment menu at the reference radius, the exact transfer and
the previous R123 capture. The optional native replay recompiles the
reference and reproduces its pinned capture byte-for-byte. It uses
C++17, OpenMP, OpenSSL and x86-64-v3. The default native replay uses
four threads and needs several GiB of RAM.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-r125-converse.py
python3 -B experiments/quantum-geometry/replay/flat-product-phase-r125-converse.py --native
~~~

The 52.384866 ppm endpoint is a sufficient exclusion bound obtained
by transferring the reference risk. The sharp transition remains
open. The analytic endgame and rounding bounds are premises of
the replay.

### The physical next-grid upper bound and affine converse

This replay established minimum paid cap 279 on \([0,49.23797567]\) ppm
and 280 on \([52.369098335255740,104.49]\) ppm in the fixed-fixture
full-history conditional joint total-variation model. The later
sections give the improved endpoints.

For the 279-query upper endpoint, fix one arbitrary fixture
\((x,y,c,z)\in\{\pm1\}^{4}\), with class sign \(xycz\), on fresh
unfiltered copies. On each paid query, the 25-entry raw joint row is
within half-\(\ell^1\) distance \(t\) of the Born row conditional on
the fixture, the actual midpoint product PVM setting, and the entire
accessible raw past. This row averages any private state under the
same conditioning. The controller decides with a fresh independent
coin. The cap statement uses this conditional joint constraint.

The fixed R127 action table depends only on time and score. The scores
start at zero, are oriented by \((x,y,xc,yc,c,z)\), and freeze at absolute
caps \((14,14,14,14,5,14)\). The settings
\((4,0),(2,3),(1,2),(0,0),(0,1),(3,4)\) have candidate axes
\((0,1),(2),(3),(),(4),(5)\), respectively, using zero-based axis indices.
With \(k\) live axes the projected nominal row assigns
\((125-20k)/125\) to stay and \(14/125,6/125\) to the positive and
negative unit moves of each live axis. Each raw Born mass is at least
\(3/125\). The checker verifies these values on all 16 fixtures,
all 25 settings, and the live-axis masks. The source keys its
action table by sign orbits. In particular, its action at \(+e_i\)
and \(-e_i\) is the same at each time for \(i=0,1\). Both axes are
live at those singletons when the shared setting \((4,0)\) is chosen.
The terminal conditional loss is a function of score at each fixed
fixture and is \(1/2\) at zero because the clipped signed vote includes
\(\operatorname{sign}(s_z)\).

The authenticated native anchor gives error at most
\(B=54975535127/2^{40}\) at \(a=54132256/2^{40}\) for the same
controller. The inherited nominal capped-score Bayes bound and fixture
equivariance give error at least \(L=4958642471569/10^{14}\) at
zero for each fixture. Set \(r=4923797567/10^{14}\), \(m=6/125\)
and \(H=279\).

**A representative with the same target risk.** At \(r\), fix a fixture
and average the conditional raw rows over the raw histories with the
same time and oriented score. The setting is constant in this average.
Convexity preserves the row constraint, and induction in time preserves
each score marginal and the terminal risk. Use nominal rows at
unvisited scores. Projection gives a row \(p+r d\), where \(p\) is
nominal and \(d\) lies in the convex hull of zero and the transfers
\(e_i-e_j\) between distinct nonempty successor cells. Indeed, the
positive and negative masses of \(d\) coincide and are at most one.
Match them to form the transfers, and assign the unused weight to zero.

Draw one transfer independently at every time-score entry before using
the table. The entry used now is independent of the current score,
which depends only on earlier entries. The mixture of deterministic
tables therefore represents the projected law at \(r\). Each fixed
table gives an admissible raw law \(p+t d\) after projection for every
\(0\le t\le r\). Lift each transfer by choosing one raw label in each
cell and moving \(t\) from the donor label to the receiver label.
The raw floor exceeds \(r\), so the lift is feasible in every row.
The anchors apply to each table's own physical laws at \(a\) and zero.

**Ternary decoder and slack.** Use \(H\) independent symbols with
probabilities \((m+t,m-t,113/125)\). For a transfer \(e_i-e_j\),
symbols 1 and 2 select \(i,j\) respectively, and symbol 3 uses the row
\((p-m e_i-m e_j)/(113/125)\). For the zero transfer every symbol
uses \(p\). In both cases the decoder depends on time and score and
is independent of \(t\). Write \(P_t(w)\) for the ordered-word law
and \(P_t(i,j)\) for its count law. Use the portable multipliers
\(\lambda=1000100852498310636962282/10^{24}\) and
\(\mu=100847784533999594556/10^{24}\). For a word \(w\), set
\(e(w)=P_r(w)-\lambda P_a(w)+\mu P_0(w)\) and write \(b(w)\)
for its conditional loss. Its slack is
\(
e(w)_+(1-b(w))+(-e(w))_+ b(w)
\).
For equal-length prefixes \(X,Y\) whose decoded score laws have
at least \(\theta\) mass on the same score \(s\), compare \(Xu\)
and \(Yu\) for each common suffix \(u\). Their continuation loss at
\(s\) is identical. When their residual signs oppose, the combined
slack restricted to those two masses is at least
\(\theta\min(|e(Xu)|,|e(Yu)|)\). Slack is nonnegative on every
remaining portion of decoder randomness.

There is also a separate all-3 obstruction. Under symbol 3, the
zero transfer stays with probability at least \(85/125=17/25\),
and a nonzero transfer stays with probability at least \(79/113\).
The uniform lower bound is \(17/25\), also under history-dependent
direction choice. The decoded all-stay path ends at zero, so
\(b_{0,0}\ge(17/25)^{279}/2>0\). The exact enlarged-class witness
has negative residual at \((0,0)\) and \(b_{0,0}=0\).

**Prefix comparisons.** Take \(\theta=8/113\). Start at zero and
repeat the following at most four times on the portion that has
stayed at zero under each leading 3.

1. For a zero transfer or a transfer selecting a cell of weight at
   least \(14/125\), compare \(1,3\) or \(2,3\) and stop. In the
   zero case the rows coincide. In the other case the corresponding
   certain hit under 1 or 2 has mass at least \(8/113\) under 3.
2. The remaining transfers select both \(6/125\) cells, so the setting
   is shared and 1 and 2 reach the two negative singletons. If either
   singleton uses the shared setting next, a 3 from that singleton
   reverses its hit with probability at least \(8/113\). The branch
   \(33\) has probability at least \((85/113)(17/25)>8/113\) of
   staying twice. Compare \(13,33\) or \(23,33\) and stop.
3. Otherwise the negative singletons and, by sign equivariance,
   the positive singletons use nonshared settings next. Each such
   row has at most one \(6/125\) cell, so step 1 applies at each
   singleton. Charge one pair from \(11,13\) or \(12,13\) after the
   first symbol 1, and one pair from \(21,23\) or \(22,23\) after 2.
   The first symbol 3 gives each positive singleton probability
   \(14/113\). In each singleton branch, charge one pair from
   \(31,33\) or \(32,33\). The two pairs have the same count data as
   \(13,33\) and \(23,33\) respectively. These comparisons use
   disjoint portions of decoder randomness. The separate branch
   where the first symbol 3 stays at zero has weight \(85/113\)
   and continues to the next round.

At round \(k=0,1,2,3\), let \(G_k(X,Y)\) be the sum of the
opposite-sign minimum residual magnitudes for \(3^k Xu,3^k Yu\)
multiplied by \((8/113)(85/113)^k\). For each pair the checker
keeps suffix counts \(i,j\in[0,30]\) and uses multiplicities
\(\binom{n}{i}\binom{n-i}{j}\) at \(n=279-k-|X|\). Other suffixes
contribute nonnegative slack. Writing \(V_k=\min(G_k(13,33),G_k(23,33))\),
the stop deduction is the minimum of \(G_k(1,3),G_k(2,3),V_k\).
The continue deduction is the sum of the two minima from the
negative singleton branches and \((28/113)V_k\) from the positive
branches. The four stop paths and the all-continue path give the
integer floors \(2696905,2797461,2865239,2910925,2381064\) on the
\(10^{20}\) grid, including the preceding continue deductions.

Every ordered word of a given count has the same source probability
at each radius. Averaging over permutations gives a common \(b_{ij}\).
With \(E_{ij}=P_r(i,j)-\lambda P_a(i,j)+\mu P_0(i,j)\), the check
therefore imposes the linear constraint
\[
\sum_{i,j}\bigl((E_{ij})_+(1-b_{ij})+(-E_{ij})_+ b_{ij}\bigr)
\ \ge\ 2381064/10^{20}.
\]
It holds for each deterministic table and its mixtures. The
split-residual upper before this deduction is
\(\lambda B-\mu L+\sum_{i,j}(E_{ij})_+\), which exceeds \(1/20\)
by at most \(1970692/10^{20}\). Thus the worst risk at \(r\) is
at most \(4999999999999589628/10^{20}=1/20-410372/10^{20}\).
Radius nesting gives the bound throughout \([0,r]\). The inherited
nominal full-record lower bound
\(2276575517214829069/45515100937101770752>1/20\) for 278 paid
queries supplies minimality. Nominal readout is admissible at every
radius, and a smaller hard cap can pad to 278 queries.

The converse uses the authenticated 52.4 ppm anchor as the reference
law. A common decoder simulates each affine-retracted joint row,
including its next private state. The ternary donor mass is \(14/125\)
in the prefix and \(6/125\) for the last two queries. The exact
likelihood-ratio comparison includes the threshold tie and randomization
of the tests. When the first query uses the shared setting, a private mixture reports
a fraction of the active labels as neutral. Each
component satisfies the raw joint TV budget, and convexity preserves
that budget when averaging private state conditional on the full
accessible past and current setting. The coupling of the private
successor, internal report, and shown report charges at most
\(\lambda(|r-u_0|+10^{-8})\), where \(u_0=327244627/6250000000000\)
is the old branch's radius before relabeling and \(\lambda\) is its
mixture probability.

At 52.369098335255740 ppm, \(\lambda=10^{-13}\) gives uniform-prior
error strictly above \(1/20+10^{-21}\) for every controller capped
at 279 paid queries, including randomized controllers. At the
preceding \(10^{-15}\)-ppm grid point, 52.369098335255739 ppm,
the optimal randomized ternary test already exceeds the reference
risk lower bound at test mass \(1/20\).
At 52.369098335256972 ppm, \(\lambda=10^{-10}\) retains the
strict error bound \(1/20+10^{-17}\). Its charged comparison fails
at 52.369098335256971 ppm. Both comparisons use the same likelihood
threshold counts. The accepted 280-query policy supplies the cap
bound through 104.49 ppm.

Run the following from the experiment repository root. The optional
native switch verifies the upper-bound anchor by recompiling and
replaying the 279-layer propagation.

```sh
python3 -IB experiments/quantum-geometry/replay/flat-product-phase-r128-split-residual.py
python3 -IB experiments/quantum-geometry/replay/flat-product-phase-r127-converse.py
```

### Lifted full-history converse at 52.36218271 ppm

Use the pinned R131 direct anchor at \(s=52363/10^9\) and the target
\(r=5236218271/10^{14}\). Fix a causal anchor selector at \(s\) with
deterministic tie breaks. Retain the oriented counts and disclosures,
and retain the anchor information used for the two terminal choices.
For fixture \(f\), private prefix \(H\), and actual setting \(a\), write
\(K_s(f,H,a;H',j)\) for its joint row on private successors and raw
groups. Let \(p_j\) be the Born group mass and
\(q_j=\sum_{H'}K_s(f,H,a;H',j)\). Set
\[
q'_j=p_j+(r/s)(q_j-p_j),\qquad
K_r(f,H,a;H',j)=K_s(f,H,a;H',j)\,q'_j/q_j.
\]
Each \(q_j\ge 6/125-s>0\), so the scale is positive and the support of
the joint row is preserved. The selector, odds, cap splitting, and
endgame posterior all use \(s\). Sample the fine label uniformly in
the group after sampling \(H',j\).

All 25 settings have the fixed Born grouping of the anchor. The
shared setting \((4,0)\) probes \(x,y\). The singleton settings
\((2,3),(1,2),(0,1),(3,4)\) probe \(xc,yc,c,z\), respectively. For
\(k\) marks the sign groups have size 2 and Born masses \(A=14/125\)
or \(B=6/125\). The neutral group has size \(25-4k\). The other
20 settings are neutral. On each prefix report only its active
mark can change, so the signed local checks also cover concurrent
caps and disclosures on the other marks. Endgame rows lie in the
convex hull of nominal and single transports of \(s\), since the
donor and recipient masses of a grouped row within the TV ball
can be paired and their total is at most \(s\).

For a fixed raw transcript, update unnormalized fixture and private
history weights by summing \(W(f,H)K_r(f,H,a;H',j)\) over \(H\).
The factors for fine labels are the inverses of the selected group
sizes. For an independent controller tape, the probability of tapes
compatible with these actions, including the actual next action, is
a common factor for every \(f,H'\). Conditional on the fixture,
full fine transcript, and actual next setting, the row is a mixture
of private-prefix rows. Each has fine joint half-\(L^1\) distance
\(\frac12\sum_j|q'_j-p_j|=(r/s)\operatorname{TV}(q,p)\le r\),
and the mixture obeys the same inequality. This also holds for a
fixed compatible tape. Use a nominal version on null histories.

For the comparison put \(D=A\) on the 277 prefix steps, and \(D=B\)
on the last two. Write \(d=(p-q)_+/s\), \(u=(q-p)_+/s\) and
\(m=\sum_j d_j=\sum_j u_j\le1\). The probability row
\(c=(p-Dd-Bu)/(1-m(D+B))\) is nonnegative by the donor and recipient
Born floors. The three group decoder rows are \(d+(1-m)c\),
\(u+(1-m)c\), and \(c\). With input \((D-t,B+t,1-D-B)\) they
generate \(q\) at \(t=s\) and \(q'\) at \(t=r\). At both radii
sample the same conditional successor \(K_s/q_j\) and the same
fine-label law. This gives a common decoder of the complete private
and raw histories for both source products \(P\) and \(R\).
A padded controller, even with an independent random tape, induces
a single test \(g\in[0,1]\) of the 279 source symbols. Its error is
measured for a uniform fixed fixture with class \(xycz\).

The anchor gives \(E_Pg\ge L=900720068887219/18014398509481984\).
Choose \(\theta=P/R\) at the cell with 27 donor and 19 recipient
prefix draws and two neutral suffix draws. The integer comparison
over 232686 cells gives, at \(\tau=5000000000001/10^{14}\),
\[
6154576/10^{20}\le L-\theta\tau-\sum(P-\theta R)_+
   <6154577/10^{20}.
\]
Since \(E_Pg\le\theta E_Rg+\sum(P-\theta R)_+\), every controller
with at most 279 paid queries has \(E_Rg>\tau>1/20\), and its
worst-fixture error is at least its uniform-fixture error. Radius
inclusion and the 280-query policy with error at most
\(499999725/10^{10}\) through 104.49 ppm give minimum paid cap 280
on the closed interval \([52.36218271,104.49]\) ppm.

The existing direct replay also checks the lift with this option.

```sh
python3 -IB experiments/quantum-geometry/replay/flat-product-phase-r131-direct-converse.py --lifted
```

### A physical loss constraint from the all-neutral source word

Let \(r_0\) be the rational radius printed by the replay below. It is between
\(52.36218270265494\) and \(52.36218270265496\) ppm. The minimum paid cap
is 280 throughout \([r_0,104.49\,\mathrm{ppm}]\) under the fixed-fixture
full-history joint-TV model. The gain at the lower endpoint comes from
a constraint on tests of the product source.

Use the preceding anchor \(s=52.363\) ppm and its uniform-fixture risk
floor \(L=900720068887219/18014398509481984\) for cap 279. At each
private history and actual setting, let \(p\) be the grouped nominal row
and \(q_s\) the anchor row. Replace it by
\(q_r=p+(r/s)(q_s-p)\), preserving the private successor law conditional
on the report and the uniform splitting into fine reports. The anchor
floor \(q_s(j)\ge B-s>0\) makes the conditional rule well defined.
This scales the private-row total variation by \(r/s\). Mixtures over
hidden histories preserve the bound at every accessible fine history,
including after conditioning on any compatible controller tape.
A controller that stops before 279 can be padded with ignored reports.

For the common source decoder, let
\(d=(p-q_s)_+/s,\ u=(q_s-p)_+/s\) and \(m=\sum_j d_j=\sum_j u_j\le1\).
Write \(A=14/125,\ B=6/125\) and \(D=A\) for the first 277
steps, \(D=B\) for the last two. Then
\[
c=\frac{p-Dd-Bu}{1-(D+B)m}
\]
is a probability row by the anchor's checked donor and recipient
masses. Decode source symbols \(1,2,3\) with rows
\(d+(1-m)c,\ u+(1-m)c,\ c\), respectively. Source rows
\((D-t,B+t,1-D-B)\) yield the anchor and target grouped laws at
\(t=s\) and \(t=r\). Both use the same decoder and private successors.

At any setting the raw neutral group is the same across fixtures and
has nominal mass at least \(N=17/25\). Because the donor and recipient
supports are disjoint, the neutral-group mass of \(c\) is at least
\((N-Dm)/(1-(D+B)m)\). Conditional on source word \(3^{279}\), coupling
the neutral fine reports produces a common transcript measure with
mass at least \((71/105)^{277}(17/25)^2\) for each fixture. This holds
on each controller tape with its own sequence of actual settings.
A test for the uniform fixture sign makes error on half of this common
measure. If \(g\) is the uniform-fixture loss as a function of the
source word and \(P,R\) are the two product source laws, then
\[
P(3^{279})g(3^{279})=R(3^{279})g(3^{279})
\ \ge\ M=\tfrac12(71/125)^{277}(1921/3125)^2.
\]

At \(r=r_0\) put
\(x=(A-s)/(A-r),\ y=(B+s)/(B+r)\) and \(\theta=x^{27}y^{19}>1\).
Let \(T\) collect the count cells whose likelihood ratio exceeds
\(\theta\). In \(\mathbb E_Pg-\theta\mathbb E_Rg\), the sum over
positive terms is at most \(P(T)-\theta R(T)\) since \(g\le1\).
The all-neutral word contributes at most \(-(\theta-1)M\).
Therefore the target uniform-fixture risk is bounded below by
\[
 R(T)+\frac{L-P(T)+(\theta-1)M}{\theta}.
\]
This exceeds \(1/20\) by an amount strictly between
\(1620893/10^{82}\) and \(1620894/10^{82}\). The replay also checks
that the unrestricted product-source comparison alone fails at this
radius. The paid-280 policy through 104.49 ppm then gives the stated
minimum, using nesting in the allowed TV radius.

Run the direct converse replay above for the anchor and the next
command for the exact count tail and all-neutral correction.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-phase-neutral-history.py
~~~

### Direct full-history converse at 52.363 ppm

Evaluate the R125 reference directly at raw radius \(r=52363/10^9\),
using input `5236300000` over denominator \(10^{14}\). Recompute the
dyadic shared routings, both full allocations and all cap splits at
this radius. The first 277 paid queries use the signed-count and
disclosure kernel with caps \((17,17,17,17,17,22)\). The penultimate
query compares the balanced branch with the R119 transport branch
where the \(z\) magnitude is at most one. The last query uses the
R119 class shift at \(r\).

The prefix decoder uses the oriented successor before taking sign
and exchange orbits. Its joint likelihood with a raw group factors
as a fixture-independent coefficient times the successor likelihood
factor. Fine labels are uniform within each group. The augmented
observer can therefore generate the raw reports and run any
controller with its independent random tape. Every private-history
row at the actual setting lies in the radius-\(r\) TV ball. Averaging
it conditional on the fixture, the full accessible past and the
actual setting preserves the same bound. Ignored paid padding
extends the exclusion from 279 queries to every smaller cap.

With nearest binary64 rounding and contraction disabled, the
reference's reliability allowance is
\((128+277\cdot32)/2^{48}=281/8796093022208\).
The hexadecimal root `0x1.cccccc43c194dp-1` gives a uniform-prior
error lower bound \(900720068887219/18014398509481984\), strictly
above \(1/20\). Worst-fixture error is at least this large.
TV-ball inclusion extends the exclusion to every larger radius.
With the established 280-query policy through 104.49 ppm, the
minimum paid cap is 280 on \([52.363,104.49]\) ppm. The 279-query
policy through 49.23797567 ppm and the nominal converse at 278
give minimum cap 279 on \([0,49.23797567]\) ppm.

Run the exact capture and menu check from the experiment repository
root. It uses the analytic enclosure above and the pinned native
capture.

```sh
python3 -IB experiments/quantum-geometry/replay/flat-product-phase-r131-direct-converse.py
```

### Finite physical-prefix cuts at 49.23797569 ppm

The least paid hard cap is 279 on \([0,49.23797569]\) ppm and 280
on \([52.363,104.49]\) ppm. The transition remains open in
\((49.23797569,52.363)\) ppm, of width \(3.12502431\) ppm. The
new upper endpoint increases the preceding endpoint by \(0.00000002\)
ppm using the same policy.

Fix the fixture and the R127 policy above. In raw TV units put
\[
H=279,\quad m=6/125,\quad a=1691633/34359738368,\quad
B=54975535127/1099511627776,\quad L=4958642471569/10^{14}.
\]
The premises are risk at most \(B\) at anchor radius \(a\) and nominal
risk at least \(L\), both for this policy at every fixed fixture. Its
action at a given time and oriented score is deterministic. The
actual conditional rows satisfy half-\(\ell^1\) TV on all 25 joint
reports given the fixture, actual setting and entire accessible past.
The terminal coin is fresh and independent, so conditional loss is
a function of the terminal score. At zero that loss is \(1/2\).

**Physical realization.** Fix the target radius \(r\). Average the
raw conditional rows over histories given time and score. Convexity
preserves the TV constraint and induction preserves the score
marginals. Project a row to successor cells with nominal masses \(p\).
Its deviation divided by \(r\) is a mixture of zero and unit transfers
\(e_i-e_j\). Choose the transfer independently at each time-score
entry ahead of time. Because an entry occurs at most once on a path,
this mixture reproduces the projected target law. It suffices to
bound each deterministic transfer table.

For \(d=e_i-e_j\) let the decoder \(K\) send symbol 1 to \(i\),
symbol 2 to \(j\), and symbol 3 to the probability row
\((p-me_i-me_j)/(1-2m)\). For \(d=0\) every decoder row equals \(p\).
The projected floor \(m\) gives nonnegativity. For
\(q_t=(m+t,m-t,1-2m)\), we have \(q_tK=p+td\).
For any ternary row \(q\) within TV \(a\) of \(q_0\), TV contraction
gives \(\operatorname{TV}(qK,p)\le a\). In each nonempty successor
cell change one nominal raw representative by \((qK-p)_{\rm cell}\).
The lifted row sums to one and is nonnegative since all raw nominal
cells have mass at least \(3/125>a\). Its raw TV is exactly
\(\operatorname{TV}(qK,p)\). The construction also works at \(r\)
for \(q_r\) since \(r<3/125\).

For a predictable source law \(Q\), take its row \(q\) from the
private source history, then draw the current symbol, decode a
successor and sample a raw label conditional on that successor
from the lifted row. Before drawing the symbol the raw mixture
is the lifted row. Conditioning on the accessible raw past
averages such rows at the actual setting and retains the TV bound.
At all radii and for all these laws the same \(K\), time-score table
and terminal coin define \(b(w)\in[0,1]\), the conditional loss given
the ordered source word \(w\). The source transitions depend on
source prefixes alone. Conditional decoding along a fixed word
therefore uses only those kernels. With \(P_t=q_t^{\otimes H}\),
the representative risk is \(P_rb\), \(P_0b\ge L\), and \(Qb\le B\)
for every such predictable anchor law. This argument imposes a
physical necessary condition on \(b\) for the fixed policy.

**Finite family.** Keep \(q_a\) for the first \(H-1\) queries. At each
prefix count \((i,j)=(\#1,\#2)\) of length \(H-1\), independently
specify one of the six TV-ball vertices
\(q_0+a(e_h-e_\ell)\), \(h\ne\ell\), as the final row. These are
\(6^{\binom{H+1}{2}}=6^{39060}\) inequalities \(Qb\le B\).
Row mixtures belong to their convex hull by presampling a vertex at
each count. More generally the family indexed by vertex assignments
at every ordered prefix is finite and its convex hull gives every
predictable anchor source law.

Take nonnegative \(\lambda,\mu\) by solving the two residual ties at
counts \((19,10),(7,20)\) and rounding down on the \(10^{24}\) grid.
Define \(e=P_r-\lambda P_a+\mu P_0\) pointwise on ordered words.
At each prefix \(v\) transfer
\[
g_v=\min\{(-e(v1))_+,\ e(v2)_+,\ \lambda aP_a(v)\}
\]
from symbol 1 to symbol 2 in units of \(\lambda P_a(v)\).
This mixes \(q_a\) and \(q_0\), both in the vertex hull. The resulting
anchor law \(Q^*\) has residual \(e^*=P_r-\lambda Q^*+\mu P_0\).
The positive-part sum drops by \(\sum_v g_v\) since the changed
residuals approach zero without crossing it. The replay sums the
ordered-prefix multiplicities of each count. For
\(U^*=\lambda B-\mu L+\sum_w(e^*(w))_+\), the exact identity is
\[
U^*-P_rb=\lambda(B-Q^*b)+\mu(P_0b-L)+D^*,\qquad
D^*=\sum_w[(e^*(w))_+(1-b(w))+(-e^*(w))_+b(w)].
\]
Both anchor terms are nonnegative.

**Early overlap.** Retain only suffixes ending in 3, where
\(e^*=e\). Suppose two equal-length decoded prefixes have common
score mass \(\theta\). A common suffix gives the same continuation
from that score, so opposite residual signs charge at least
\(\theta\min(|e(w)|,|e(w')|)\) in \(D^*\). At zero either a zero
transfer or a selected cell of mass at least \(14/125\) gives a
\(1/3\) or \(2/3\) prefix comparison with overlap at least \(8/113\).
The only remaining case selects the two negative hits of the shared
action. Conditional on the leading 3, the decoder assigns mass
\(14/113\) to each positive singleton and \(85/113\) to the zero
score. It assigns zero mass to both negative singletons.

If either negative singleton next selects the shared action, its
3 reverses that hit with probability at least \(8/113\). The 33
branch stays twice with probability at least
\((85/113)(17/25)>8/113\), giving \(13/33\) or \(23/33\).
Otherwise each negative singleton and its positive counterpart use
a nonshared action. The matching signs have the same time-score
action by the R127 key. The two negative singletons give one
comparison from each of \(\{11/13,12/13\}\) and
\(\{21/23,22/23\}\). The two positive singletons independently give
\(31/33\) or \(32/33\), each weighted by \(14/113\). These comparisons
have the same residual count pairs as \(13/33\) or \(23/33\).
The positive-singleton submasses and the remaining zero-score
submass are disjoint inside the leading-3 branch. The negative
comparisons use the leading-1 and leading-2 branches. Thus even
when comparisons share a word, their score-history submasses can
be charged separately. Recur only on the zero-score part of 3,
with factor \(85/113\), for up to four rounds.

For each comparison use suffix counts \(0\le i,j\le30\). For suffix
length \(n\) there are \(\binom{n-1}{i}\binom{n-1-i}{j}\)
ordered suffixes with those counts and final symbol 3. All omitted
terms in \(D^*\) are nonnegative. The replay sums the charges and
takes the minimum over the four possible first-stop leaves and the
all-continue leaf. At raw \(r=4923797569/10^{14}\) the final transfer
deducts at least \(17912767/10^{20}\) and the early overlap at least
\(2136287/10^{20}\). Rounding the final-cut bound up and the overlap
down gives risk at most \(4999999999998833988/10^{20}\), strictly
below \(1/20\) by \(1166012/10^{20}\). Mixtures of transfer tables
and the worst fixed fixture obey the same bound. TV-ball nesting
and the nominal full-record 278-query converse give the stated
closed interval.

**Separate test at 49.23897567 ppm.** The two deductions are at
least \(21513206/10^{20}\) and \(2565677/10^{20}\), respectively.
The upper certificate there is \(5000000845595555203/10^{20}\).
To assess the relaxation, set \(T(t)=P_t(\#1-\#2\ge7)\),
\(s=(B-L)/(T(a)-T(0))\), \(c=L-sT(0)\), and
\(b(w)=c+s\mathbf1_{\#1-\#2\ge7}\). Exact sums give
\(0<c<c+s<1\) and \(P_rb\ge5000000828310524561/10^{20}\).
Every predictable anchor law has \(q(1)\le m+a\) and \(q(2)\ge m-a\).
Thus conditional increments \(+1,-1,0\) on symbols \(1,2,3\)
are stochastically dominated by the \(q_a\) increment. Coupling
with independent uniforms at each step yields \(Qb\le P_ab=B\).
The replay also checks that the final transfer misses every one
of the 273 prefix counts where the witness distinguishes \(v1\)
from \(v2\). Hence \(Q^*b=B\), and the tested early residual
inequality holds because \(D^*=U^*-P_rb\ge17287596317/10^{20}\).
The witness is an ordered test in the evaluated relaxation.
The physical 279-query feasibility at this radius remains open.

Run the following standard-library replay from the experiment
repository root with Python assertions enabled. It uses the
registered anchor source and capture, the inherited Born-row
audit, and integer and rational arithmetic for the new cuts.

~~~sh
python3 -IB experiments/quantum-geometry/replay/flat-product-phase-r133-prefix-cuts.py
~~~

### Divided-difference support on a branch at paid time 273

Use the frozen 279-shot R127 time-score policy on class-plus fixture
\((1,1,1,1)\) with fresh unfiltered copies and the 25 fine reports of
the midpoint product PVM. Use conditional joint half-\(L^1\) TV at
the actual setting and accessible raw history. Resolve the terminal
vote \(u\) on \(G=2^{40}\) by the independent coin, with conditional
loss \((G-u)/(2G)\).

Let \(q_t=(m+t,m-t,s)\) in the original letter order \(1,2,3\),
where \(m=6/125\) and \(s=113/125\). Draw the source letters
independently. Fix one time-score decoder table for every tilt. At a
nominal grouped row \(p\), a zero transfer uses \(K_1=K_2=K_3=p\).
For an ordered transfer from donor \(b\) to receiver \(e\), use
\(K_1=\delta_e\), \(K_2=\delta_b\), and
\(K_3=(125p-6\delta_e-6\delta_b)/113\). Each live mass is at least
\(6/125\). Split the grouped outcomes using the nominal conditional
fine-report law. The induced fine-report TV is \(t\) on a transfer row
and zero on a zero-transfer row.

Fix the prefix \(v=2^{117}1^{81}2^{75}\), vary shots 274 through 276
in order, and fix \(112\) on shots 277 through 279. On every required
prefix or tail letter, make the score-stay cell the receiver for 1
or donor for 2, pairing it with the first other live cell. Use the
singleton row when it is the only live cell. Given \(v\), this holds
the score at zero through time 273. The all-\((0,0)\) fine prefix
has conditional probability at least \(25^{-273}\) given \(v\).
The tail holds the shot-276 score until the terminal coin. The source
cylinder on which \(v\) and \(112\) are fixed has mass
\[
w(t)=(m+t)^{83}(m-t)^{193}.
\]
Conditional on this cylinder the three varied letters still have
product law \(q_t^{\otimes3}\). For \(\ell_{ijk}\) the conditional loss
on the full source word \(vijk112\), define
\(F(t)=\sum_{ijk}q_t(i)q_t(j)q_t(k)\ell_{ijk}\) and \(J(t)=w(t)F(t)\).

Set \(a=1691633/34359738368\), \(r=4923797569/10^{14}\),
\(q=q_0\), and \(d=(1,-1,0)\). The coefficient tensor is
\[
C=q\otimes d\otimes d+d\otimes q\otimes d+d\otimes d\otimes q+
  (r+a)d^{\otimes3}.
\]
Expanding the cubic product gives
\(F(r)-(r/a)F(a)+(r/a-1)F(0)=r(r-a)\langle C,\ell\rangle\).
The exact upper support of \(\langle C,\ell\rangle\) is \(108/125\).
For the full cylinder contribution this gives
\[
J(r)-\frac{w(r)}{w(a)}\frac{r}{a}J(a)
    +\frac{w(r)}{w(0)}\left(\frac{r}{a}-1\right)J(0)
\ \le\ w(r)r(r-a)\frac{108}{125}.
\]
The replay enumerates all \(7\cdot7\cdot21\cdot21\) tables through
the first two varied shots. It groups incoming coefficients by the
actual score and optimizes one common last row at each score. It then
evaluates the attaining table on all 27 ordered words. The lower support
\(-191280913260366689113/209715200000000000000\) is attained as well.
Linearity extends the two bounds to mixtures of the common tables.

For a rational witness of independence from the earlier loss facet
and the two comparison moments, start with the constant
\(1952101/3906250\), the loss vector from zero transfers on the varied
shots. Add increments \(113/256\) at \(113,223\) and \(-113/256\) at
\(123,213\). At \(133,233,333\) add respectively
\(-52863503/2^{40},105727119/2^{41},-3/2^{40}\).
All entries remain in \([0,1]\). The moments \(F(0)\) and \(F(a)\)
equal the original constant. The R144 loss facet in the original
letter order has coefficients \(-b_i b_j d_k\) with \(b=(18,-6,113)\)
and lower bound \(-1664\). Its value on the witness is zero.
The new contrast is \(12769/8000\), above \(108/125\) by \(5857/8000\).
Using \(1/2\) as the baseline gives a witness on the \(2^{-41}\) grid.
These comparisons concern the specified branch.

Run the standard-library replay from the experiment repository root.

~~~sh
python3 -IB experiments/quantum-geometry/replay/flat-product-phase-r146-reachable-dual.py
~~~

### Reachable ordered-state obstruction at paid shots 25 and 26

Take fresh unfiltered copies at one fixed fixture
\(f=(x,y,c_f,z)\in\{-1,+1\}^4\), with class \(xyc_fz\). Use conditional
joint half-\(L^1\) TV for the 25 displayed fine labels at the actual
setting and complete accessible history. The witness fixes
\(f=(1,1,1,1)\). The anchor radius is \(s=52363/10^9\) and the target
radius is \(r=13/250000\) (52 ppm). The other five scores stay zero.
The live cap is \(+22\) and \(+23\) records positive disclosure.

Use setting \((0,0)\) on shots 1 and 2 and require fine report
\((0,0)\) at both. On shots 3 through 26 use the singleton \(z\)
setting \((3,4)\) and require fine report \((3,4)\). Settings and
reports use zero-based indices. Stop and decide \(-1\) on the first
mismatch. Decide \(+1\) after 26 matches. At the witness fixture
\((3,4)\) is one of the two positive fine reports at the singleton.
The negative group has two fine reports and the neutral group has
21. Split each displayed group uniformly over its fine reports.

Put \(A=14/125\), \(B=6/125\), \(N=21/25\),
\(a=A-r\), \(b=B+r\), \(h=A-s\), and \(l=B+s\).
Write \(\delta=s-r\), \(\phi=\delta/(a-b)\),
\(\alpha=a\phi\), \(\beta=b\phi\), and \(c=\alpha+\beta\).
The independent base draws in order \(l,h,N,\star\) have laws
\(P=(l,h,N,0)\) and \(Q=(l-c,h-\delta,N-c,\delta+2c)\).
The idle fine draws are uniform and independent of the base symbols.
During shots 3 through 24, \(S\) records the ordered star positions
and \(D\) counts the starred outward reports whose hidden increment
was reversed. After \(n\) matches in that block the score is \(n-2D\).
On 22 consecutive base \(h\) draws with those matching reports it
is \(+22\). Under \(Q\) a reversed star in place of the final \(h\)
reaches \(+20\) with the same displayed prefix. Both incoming scores
are reached before the controller pays for shot 25.

For each of those scores let \(p_e,q_e\) be the two conditional laws
on \(e=(\text{successor},\text{retained group},\text{displayed fine report})\).
The call \(C(u)=\sum_e(q_e-up_e)_+\) of the agreeing-cap row is
at least that of the interior row for every \(u\geq0\). The replay checks
the breakpoints of both functions. Each call is affine between its
breakpoints and constant beyond the largest one. At \(u=1\) the
interior call is \(c=363/399350000\) and the cap call is
\(2c=363/199675000\). The three cap cells with positive target mass
and zero anchor mass have grouped masses \(c-\delta,c,\delta\)
at \((22,N,-),(21,-,N),(22,N,+)\), respectively.

On the branch with the first 24 base symbols all \(h\), fix another
\(h\) at shot 25. With the retained positive group and exact fine
report \((3,4)\), its conditional branch probabilities are
\((h-l)/(2h)\) to disclose and \(l/(2h)\) to stay live. Both branches
have positive mass under \(P\) and \(Q\). They share the full base word
\(h^{25}\), the 23 retained singleton groups \(+\), the complete
displayed transcript, and \((S,D)=(\varnothing,0)\). Both pay for shot
26 at the same setting. The following entries are exact conditional
probabilities under either law, with the exact report \((3,4)\) and
retained group \(+\) required in each event.

| Incoming score at shot 26 | Successor \(+22\) | Successor \(+23\) | New disclosure |
| --- | ---: | ---: | ---: |
| \(+22\), live | \(48052363/2000000000\) | \(31947637/1000000000\) | \(31947637/1000000000\) |
| \(+23\), disclosed | \(0\) | \(111947637/2000000000\) | \(0\) |

A single row keyed by the shared continuation inputs cannot realize
both probabilities for successor \(+22\). Under \(P\) the marginal
probability of the exact displayed report is \(h/2\) at either
incoming score. Under \(Q\) it is \(a/2\) at either score. Summing over
the private histories compatible with the public prefix preserves
the fine marginals and their TV bounds.

The stopped controller has risk \(1/2\) under both laws for the
uniform fixture prior. It uses only \(z\) reports, and each \(z\)
value has four fixtures of each class. **The whole-history
279-versus-280 minimax claim at 52 ppm remains open.**

The replay prints the full joint row certificate, including grouped
and per-fine-label masses. It uses the pinned sibling
`flat-product-phase-product-converse.py` for the exact Born rows.
This shot-25/26 replay is separate from the time-273 support-function
experiment.

~~~sh
python3 -IBS experiments/quantum-geometry/replay/flat-product-phase-r147-ordered-obstruction.py
~~~

### A second support cut at paid time 271

Use the same 279-shot controller family and fine-report law. At the
common paid shot 271 row, source letter 1 gives score +1 and letter 2
holds score zero. The two rows feed separate reachable branches of
the same controller. Hold the time-273 loss vector fixed at all 27
ordered words while the new branch uses the replay's common tables.
The sharp support on the earlier branch is
\[
\left[-672/125,\ 1114027793260366689113/209715200000000000000\right].
\]
For the contribution to stopped loss, its three-tilt difference
uses the factors in the replay and equals
\(w(r)r(r-a)\langle C,\ell\rangle\), with \(w\) the actual
source cylinder likelihood. The replay evaluates the sharp bounds,
gives a separating rational witness, and verifies the shared
completion with the time-273 branch. This is an exact result for
the specified common decoder tables. The 279-shot minimax question
remains open.

~~~sh
python3 -IB experiments/quantum-geometry/replay/flat-product-phase-r149-time271-cut.py
~~~

### Coupled support at the common shot-276 row

The two reachable branches share a row decision at paid shot 276. Write
\(S_{273}\) for the full earlier divided-difference loss on the
time-273 branch, and \(S_{271}\) for the divided-difference loss on the
time-271 branch restricted to the shared row's score-stay event. With
the fixed registered decoder family and actual row transitions,
\[
S_{273}+\frac{23488102400000000000}{661042961260366689113}S_{271}
\le \frac{108}{125}.
\]
One common decoder attains each of two supporting-line endpoints. The
corner formed by the separate supports exceeds the bound by \(7/125\).
The full 279-shot minimax comparison remains open.

~~~sh
python3 -IBS experiments/quantum-geometry/replay/flat-product-phase-r150-coupled-branch-dual.py
~~~

### A uniform terminal decision bound at 52 ppm

At the exact shot-279 physical row, condition on the displayed past
and the controller tape. A common decoder gives the same bounded
decision function on the fine reports for all outer source symbols.
The row split forces
\[
\kappa d_\star(B) \ge (c-\delta)d_l(B)+\delta d_h(B)+c d_N(B)
\]
for each decision event \(B\). The difference is \(\delta\) times
the nonnegative inner-star decision coordinate. The replay exercises
zero, partial, and full allowed outflow at this row.

Combining the row inequality with the nominal anchor and the
predictable source comparison gives the controller-uniform Bayes
error lower bound \(49968359695200876932667/10^{24}\) at 52 ppm.
The replay evaluates the positive-part sum in exact integer
arithmetic. The bound is below the worst-case target \(1/20\).
Whether a 279-shot controller meets the target remains open.

~~~sh
python3 -IBS experiments/quantum-geometry/replay/flat-product-phase-r153-terminal-uniform.py
~~~

### Uniform decision bounds at the last two paid rows

Apply the common-decoder split to the nonregular row at paid shot 278
and the terminal row at paid shot 279. In the predictable source
comparison, use prefix cutoff 100 and multiplier \(500289/500000\).
The resulting controller-uniform Bayes error lower bound at 52 ppm is
\(49969079787728363637450/10^{24}\).

The replay certifies the bound and reconstructs a scalar test satisfying
the ordered-word relaxation with both terminal splits and proxy error
below \(1/20\). The existence of a 279-shot physical controller meeting
the target remains open.

~~~sh
python3 -IBS experiments/quantum-geometry/replay/flat-product-phase-two-endgame-uniform.py
~~~
