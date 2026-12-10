# Hard budgets for adaptive phase readout

Use the calibrated 16-state sign-switch family, independently prepared
copies of one fixed unknown state, and the full labelled outcomes.
A setting may depend on earlier outcomes and on private randomization.
A hard budget counts all measured copies. The aim is worst-state
PPT/NPT error strictly below \(1/20\).
[State, calibrated law and fixed experiments](flat-product-phase-confidence.md)

The minimum is exactly 312 on either of the two triangle menus.
With all 25 settings available, the minimum lies between 245 and
280 inclusive. An eight-state prior supplies the lower bound for
the full setting menu. A policy that chooses between two triangles
during the experiment gives the upper bound.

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
full model. The exact unrestricted minimum remains open.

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
\(495363000907606/10^{16}\). The 245 lower bound above still
applies to policies using any of the 25 settings.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-adaptive-hard-cap.py
~~~
