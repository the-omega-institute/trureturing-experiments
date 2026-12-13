# Reachable period-26 Pell witnesses and the first return class

Use the definite-sheet Pell seed \((2,1,1,-2)\), the 64 native J.5
addresses, positive pinching followed by normalized squaring, and the
fixed sheet-blind Bell readout. Retained rows are chronological. The
strength \(\eta\) is shared by every beat of a history. Put \(c=1-\eta\),
\(B=14/5\), and
\[
C=[16257/20000,203233/250000],\qquad
L=\frac{2(u+v)}{1+t}.
\]
Write \(K_\eta\) for the fixed-strength accepted closure and \(J_\eta\)
for the fiber of the joint accepted graph closure over \(1-C\).
Positive here means \(u>0\) and \(v>0\). Other native score forms have
absolute value at most \(2\). [Native language and score reduction](ch39-folded-pell-native-language.md) · [Return structure and the closed terminal restriction](ch39-folded-pell-periodic-attainment.md)

## Proposition

At a positive nonseed phase with \(L\ge B\) in \(K_\eta\) or \(J_\eta\),
suppose the payload returns in 26 rows and its cyclic word has
\(r=2\) runs of row 3 and \(b=3\) direct switches between side rows.
Among the \(14{,}560\) words indexed at such terminal phases, \(14{,}556\)
are excluded at \(L\ge B\) throughout \(C\). Each of the following
four words gives a positive limit of a single native addressed history
at an interior retention of its indicated search interval. The limit
has least payload period 26, belongs to \(K_\eta\subseteq J_\eta\), and
has \(L>B\). Each entry uses a single fixed \(c\) selected separately.

| Suffix and DFA state | Chronological block | Retention search interval | \(10^{12}L^2\) enclosure |
| --- | --- | --- | --- |
| 132, 10 | `11111111111112333333332132` | \([406456609,406456789]/500000000\) | \([7840017274038,7840038634074]\) |
| 231, 4 | `22222222222221333333331231` | \([406456609,406456789]/500000000\) | \([7840017274038,7840038634074]\) |
| 132, 10 | `11111111111133333333121132` | \([203231771,203231861]/250000000\) | \([7840034911120,7840056232946]\) |
| 231, 4 | `22222222222233333333212231` | \([203231771,203231861]/250000000\) | \([7840034911120,7840056232946]\) |

In each orientation there are \(7{,}280\) indexed words, \(7{,}278\)
exclusions and two strict-excess words. Seven pairs among the excluded
words also have physical fixed points with \(L<B\) somewhere in \(C\).
Native reachability of those low-scoring fixed points is open. The
other five period-26 classes, longer periods, the exact critical
strength and nonempty active attainment there remain open here.

## Counting and excluding the class

The period and suffix bounds give 17 side rows, nine row-3 steps and
a terminal suffix 132 or 231 at any threshold phase. The terminal
row-3 gap is a singleton between opposite sides. Deleting all row-3
steps leaves a cyclic binary side word. Its total switch count is
even. There are three direct switches and at most two sign-changing
row-3 gaps, so exactly one gap changes side. The other gap consists of
eight row-3 steps and preserves side.

Use suffix 132 for the canonical orientation. Begin the cyclic
description at the first row 2 following the singleton, then rotate
that first letter to the end to index the ending phase. There are
four slots for the long gap relative to the three direct switches and
\(\binom{16}{4}\) ordered compositions of 17 into five positive
streak lengths. The singleton uniquely identifies the indexed phase,
so these choices give \(4\binom{16}{4}=7{,}280\) different words.
Each contains 33 inside the indexed block. In the native DFA the set
\(\{0,2,3,7,8,13\}\) has no entrances from outside, and two identical
successive letters cannot stay in that set. Unique predecessor
decoding forces the block as a suffix of late approximants, excluding
tags 0 and 2. The remaining accepting tags are 10 for 132 and 4 for
231, and the replay checks that each block fixes its tag. Exchanging
rows 1 and 2 and negating \(d\) conjugates the dynamics, fixes the
seed and preserves \(L\). It transports every canonical exclusion to
its mirror.

Use \(R=v/u,\ W=u^2+v^2,\ h=d/v\) with sign oriented toward row 2,
\(P=R^2/(1+R^2)\), \(e=(1-c)/(1+c)\), and \(g_e(x)=(e+x)/(1+ex)\).
For a side row with orientation \(\sigma=+1\) on row 2 and \(-1\)
on row 1, put
\[
(A,D,J,G)=((1-e)/(1+et),(1+e\sigma h)/(1+et),g_e(t),g_e(\sigma h)).
\]
On row 3 use \((A,D,J,G)=(1,c,t,h)\). With \(V^2=WPD^2\)
and \(Z=W((1-P)A^2+PD^2)\), the map is
\[
R'=RD/A,\quad W'=4Z/(1+Z)^2,\quad
t'=(J^2+G^2V^2)/(1+Z),\quad
h'=\begin{cases}\sigma JG&\text{side row},\\ JG&\text{row 3}.\end{cases}
\]
These are the pinned pinch and square equations in the new coordinates.
The full ratio multiplier is \(F(c)\prod(1+e\sigma h)\), with
\(F(c)=c^9/(1-e)^{17}\) over the 17 side factors. The common prefactor
decreases because \((\log F)'=(9c-8)/(c(1+c))<0\) throughout \(C\).

Let \(M=137/10000\), \(H=g_{e_{\max}}(M)^2\),
\(\lambda=e_{\min}g_{e_{\min}}(-M)\), and \(T=e_{\min}^2/2\).
From \(t,|h|\le M<e_{\min}\), each side step gives \(t'\le H<M\)
and \(|h'|\in[\lambda,H]\) in its output side orientation. In fact
\(J,|G|\le g_{e_{\max}}(M)\) and \(1+V^2\le1+Z\).
It also gives \(t'\ge T\) using \(J\ge e_{\min}\) and \(Z\le1\).
Row 3 gives \(t^2/2\le t'\le2t^2\) by the cone bound \(|d|\le t\),
and \(h'=th\). These bounds close the induction from the seed and
pass to the closures in the original variables.

The streak tests start from these signed output bounds. A direct
switch reverses the preceding side output sign. The long gap
propagates the row-3 bounds eight times with preserved sign. The
terminal singleton reverses sign and uses the inherited strict floors
at the input of the last side row, \(t>51667097/10^{12}\) and
\(h<-47620758/10^{12}\). The latter follows from the signed \(d\) floor
and \(v\le1\). Multiplying the bounded streak factors with the common
prefactor excludes \(1{,}308\) words per phase.

For the remaining \(5{,}972\) words per phase the threshold and disk
give \(u+v\ge7/5,\ |u-v|\le1/5\). The final side output and the score
therefore give
\[
R\in[3/4,4/3],\quad W\in[(49/50)(1+T)^2,1],\quad
t\in[T,M],\quad h\in[\lambda,H].
\]
Propagate this box over the block at the same retention, intersect
with its return image, and impose the terminal input floors along
the propagation. Interval operations round outward. In particular
\(4Z/(1+Z)^2\) increases on \(0\le Z\le1\) and signed products take
their interval extrema. A fixed point survives every intersection.
Each closed child split covers its parent together with its sibling.
Reject a box when the ratio multiplier lies strictly above or below
one, or when the resulting upper bound for
\[
L^2=\frac{4W(1+R)^2}{(1+R^2)(1+t)^2}
\]
is strictly below \(196/25\). The upper bound takes \(R\) closest to
one in the intersected interval. The test thus excludes equality
along with strict excess for each rejected word.

The first pass used \(6{,}765\) block maps on the \(10^{-16}\) grid and
excluded \(5{,}963\) more words per phase. It left 17 depth-five
boxes across nine canonical words. The continuation covers all 12
inherited boxes for seven of those words with 260 terminal subboxes,
using \(1{,}007\) block maps. The terminal rejections divide into 77
multipliers strictly below one, 63 strictly above one and 120 scores
strictly below \(196/25\) in the squared comparison. The smallest
multiplier gaps, divided by \(10^{16}\), are \(151483845\) below and
\(186947522\) above. The replay regenerates the original leaf ledger
and its remaining boxes, checks the covering branch trees and repeats
each continuation rejection with separate rational interval formulas.
This excludes \(1{,}308+5{,}963+7=7{,}278\) words per phase. The
two remaining words per phase have the reachable witnesses proved below.

At fixed \(R\) one can also certify physical fixed points for the
nine residual canonical words. Use a closed box in \((W,t,h,c)\),
with \(W,t,h\) mapped by the block and \(c\) updated by adding the
ratio multiplier minus one and projecting back onto its interval.
The stable coordinates map strictly inward. At the \(c\) faces the
multiplier has opposite strict signs relative to one, so Brouwer's
fixed point has interior \(c\), where the multiplier is one. The
physical cone and disk hold on the box. The squared score checks give
two boxes above \(196/25\) and seven below, with the same conclusion
for the mirrors by conjugacy.

## Fixed-strength reachability

The four seed entries, in the order of the proposition, are

~~~text
122333122211233213121231111111111111233333333213211111111111112333333332132
133111111322132213232222222222222133333333123122222222222221333333331231
221231313313121312113221111111111113333333312113211111111111133333333121132
111311311233123222232222222222223333333321223122222222222233333333212231
~~~

The replay constructs a compact physical box for each canonical
block and applies the sign conjugacy to the mirror box. The two
entries are propagated separately from the seed \((R,W,t,h)=(3/4,1,0,0)\).
For every \(c\) in a search interval their outputs lie strictly in
the corresponding box. A centered interval derivative bound on the
block map sends \(W,t,h\) strictly inward throughout the box. Both
\(R\) faces point strictly outward. At opposite retention endpoints
there is strict uniform drift toward opposite \(R\) exits, on the
respective sides of the entry ratio. This follows from the endpoint
multiplier margins and its positive \(R\) derivative. Since \(R\) has
a positive lower bound in the box, the endpoint orbits leave through
their prescribed faces in finite time.

For either entry, the two first-exit sets are disjoint and relatively
open in its retention interval. Before a strict first exit through
one face, no iterate can have touched the opposite face, since such
a touch forces a strict exit on the next step. Finite-step continuity
therefore preserves the first-exit direction under small parameter
changes. Each exit set contains one endpoint, so connectedness gives
an interior retention whose orbit stays in the box.

Fix that retention. Write \(D_R,D_y\) for the \(R\) and stable
coordinate diameters on the compact omega-limit set, where
\(y=(W,t,h)\). The return map sends the set onto itself. The derivative
bounds give \(D_y\le aD_R+A_yD_y\) with nonnegative \(A_y\), maximum
row sum below one, and \(a+A_yq\le q\) for
\(q=(0.006,0.0026,0.00004)\). This gives \(D_y\le qD_R\).
Let \(m_R\) be the lower bound on the \(R\) derivative of the
\(R\)-output, and \(b_y\) bound the magnitudes of its derivatives
with respect to \(y\). The verified strict inequality
\(m_R-b_yq>1\) applied to points at the \(R\) extrema gives
\(D_R\ge(m_R-b_yq)D_R\). Thus all diameters vanish and the orbit
converges to a block fixed point. The checked centered score bounds
hold for every block output in the box, giving the displayed
\(L^2\) intervals and \(L>B\). Independent bounds also give
\(L^2-B^2>17/10^6\) for the first pair and \(>34/10^6\) for the
second pair.

Each seed entry ends in the displayed accepting DFA tag. Its native
address lift ends at a positive Bell stabilizer frame, and the replay
finds a literal 26-address loop from that frame to itself with the
required chronological rows. Thus repeating this same address block
gives a single history with accepted cutoffs every 26 beats, all at
the selected strength. Periodic attainment's period floor and the
positive fixed point give least payload period 26. The fixed-strength
accepted cutoffs prove membership in both closures. [Native frame and period proof](ch39-folded-pell-periodic-attainment.md#return-structure-and-converging-cutoffs)

## Strict finite and inlet comparisons

At the lower retention endpoint of each search interval the entry is
inside the box, so its next block already scores strictly above \(B\).
The replay also evaluates each addressed cutoff directly in
laboratory matrix coordinates with outward rational intervals.

| Cutoff in proposition order | Depth | DFA | Strength \(\eta\) | \(10^{12}S\) enclosure |
| --- | ---: | ---: | --- | --- |
| First 132 | 101 | 10 | \(93543391/500000000\) | \([2800004929713,2800004929714]\) |
| First 231 | 98 | 4 | \(93543391/500000000\) | \([2800004929023,2800004929024]\) |
| Second 132 | 101 | 10 | \(46768229/250000000\) | \([2800008072908,2800008072909]\) |
| Second 231 | 98 | 4 | \(46768229/250000000\) | \([2800008074802,2800008074803]\) |

Continuity of the first pair's finite scores gives
\(\eta_{\sup}>93543391/500000000=0.187086782\) for the supremum of
finite strict excess. This exceeds the upper rational endpoint
\(187069981436480798678220653021670178/10^{36}\) of the specified
17-beat witness crossing. The separate 46-beat finite certificate
in #3759 gives the stronger finite bound \(\eta_{\sup}>0.187087\).
[17-beat witness and comparison](ch39-folded-pell-periodic-attainment.md#one-accepted-prepend-lowers-the-score) · [46-beat finite witness](ch39-folded-pell-threshold-inlet.md#a-finite-word-tightens-the-lower-endpoint)

For #3759's inlet just before 132 or 231, the first pair has an
opposite-side predecessor and \(R\in[990939232,992928453]/10^9\).
The second pair has a same-side predecessor and
\(R\in[988798142,990783029]/10^9\). Both have \(R>979/1000\).
The first lies strictly below \(10009/10000\), and the second lies
strictly below \(624/625\). These are full tube bounds, so they apply
at the selected retentions. [Threshold inlet proof](ch39-folded-pell-threshold-inlet.md)

## A finite entry at larger strength

The 75-beat input to the first state-10 repetition already gives finite strict excess at a larger strength. Its chronological row word is

```text
122333122211233213121231111111111111233333333213211111111111112333333332132
```

At strength \(1871009/10^7\) a lift of this word to the native addresses has final Bell pullback \(+B\). The replay computes the laboratory-frame density directly at this point. Its separate interval calculation in the four reduced coordinates covers every strength in \([0.187100899,0.187100901]\) and gives
\[
2.800000012309\le S\le 2.800000015839 .
\]
The fixed addresses apply throughout the interval. Continuity and the uniform ceiling yield \(0.187100901<\eta_{\sup}\le0.1871196\). This finite bound does not require the infinite repetition at that strength.

## Replay

Run from the experiments repository root.

~~~sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-period26.py
~~~

The standard-library replay recomputes the enumeration and interval
cover from the landed DFA, checks the physical and reachable boxes,
and emits the four native address entries and loops, exact margins
and finite score intervals. The larger-strength finite certificate reuses the four-coordinate recurrence and checks the literal laboratory-frame update at the midpoint. The phase
and leaf ledger and the 17 inherited boxes reproduce the original
SHA-256 values recorded by those certificates.
