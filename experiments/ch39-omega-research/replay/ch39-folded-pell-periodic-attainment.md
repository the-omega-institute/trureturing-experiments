# Return periods and finite attainment in the fixed Pell experiment

Every return word of a reachable payload with both plus coordinates
positive has length at least 26 on the near-threshold interval. At
length 26 the sole surviving count pair is 17 side rows and nine row-3
steps. One accepted prepend with those counts lowers the score at an
active crossing of a finite witness.

## Native model and terminal restriction in the closures

Use the definite-sheet Pell seed, the 64 native J.5 addresses, one
shared pinching strength \(\eta\), positive pinching followed by
normalized squaring, and the fixed sheet-blind Bell readout. Retained
rows are chronological. Put
~~~math
I=[46767/250000,3743/20000],\qquad c=1-\eta\in[c_-,c_+]
=[16257/20000,203233/250000].
~~~
In the co-moving Pauli coordinates \((x,a,b,z)\), let
~~~math
(u,v,t,d)=\frac{(2x,a+b,1-z,a-b)}{1+z},\qquad
p_0=(4/5,3/5,0,0),\qquad L=\frac{2(u+v)}{1+t},\qquad B=14/5.
~~~
The 16-state DFA starts at 0 and accepts at \(A=\{0,2,4,10\}\).
Accepted words realize \(L\) in magnitude. Their additional \(x+z\)
score in states 4 and 10 and all scores of rejected words are bounded
by 2. The seed gives \(B\), so the fixed-strength supremum is the
maximum of \(L\) on the closure \(K_\eta\) of accepted payloads. Let
\(J_\eta\) be the fiber at \(\eta\) of the joint closure of their word
graphs over \(I\). Prefixes and backward decoding use the all-row
closure, since intermediate DFA states may be rejected.
[Native language and score reduction](ch39-folded-pell-native-language.md)

In either \(K_\eta\) or \(J_\eta\), every nonseed payload with \(L\ge B\)
has suffix 132 or 231. Its prefix belongs to a reachable closure over
a compatible entrance state in the corresponding fixed or joint sense.

| Suffix | Compatible entrance to accepting state |
| --- | --- |
| 132 | \(4\to10,\ 7\to2,\ 8\to2,\ 14\to10,\ 15\to10\) |
| 231 | \(3\to0,\ 9\to4,\ 10\to4,\ 12\to4,\ 13\to0\) |

For a limit, pass to a subsequence with a constant short word or a
fixed final triple and convergent inputs to that triple. The limiting
variables obey the closed cone and the same preceding row equations.
The condition \(L\ge B\) makes the final-pinch comparison nonpositive
at the limit itself. The strict margins in the suffix proof exclude
the wrong triples and give \(t>51667097/10^{12}\) and
\(d<-47620758/10^{12}\) immediately before the final pinch, with \(d\)
oriented toward that retained side row. This applies even when the
approximating scores approach \(B\) from below. Compactness gives a
uniform strict score gap below \(B\) for the nonempty wrong-suffix
class on \(I\). On \([467799/2500000,3743/20000]\) the upper comparison
also excludes the opposite-side branches, leaving only the seed
maximizer in both closures.
[Threshold and suffix comparison](ch39-folded-pell-threshold.md#forced-three-row-suffix-near-the-threshold)

## Exact period exclusion

Put \(e=(1-c)/(1+c)\), \(k=1-e\), \(T=2/125\) and \(D=3/200\).
The pinch and normalized square give
~~~math
\begin{aligned}
(U,V,J,K)&=\frac{(ku,\ v+\sigma e d,\ e+t,\ d+\sigma ev)}{1+et}
&&\text{on rows 1 and 2 with }\sigma=+1,-1,\\
(U,V,J,K)&=(u,cv,t,cd)&&\text{on row 3},\\
(u',v',t',d')&=\frac{(2U,2V,J^2+K^2,2JK)}{1+U^2+V^2}.
\end{aligned}
~~~
Positivity gives \(u^2+v^2\le1\) and \(|d|\le t\). The caps \(t\le T\)
and \(|d|\le Dv\) follow by induction, along with positivity of \(u,v\)
on each finite word. On a side row, with \(E=21/200>e\), we have
\(J\le E+T\) and \(|K|\le eV+t\). Using
\((1+V)/(1+V^2)\le5/4\) gives
\(t'\le E^2+(5/2)ET+2T^2<T\) and the relative minus bound follows
from \(|d'|/v'\le(E+T)(E+D)/(1-ED)<D\). On row 3,
\(t'\le2T^2<T\) and \(d'/v'=t(d/v)\). The caps pass to the closure.

For \(\rho=v/u>0\), the row-3 factor is \(c<1\) and a side-row factor
lies between the decreasing functions of \(c\)
~~~math
A_\pm(c)=\frac{1\pm eD}{1-e}
=\frac{1\pm D+(1\mp D)c}{2c},\qquad A_-(c)>1.
~~~
A return therefore has positive counts \(m,n\) of side and row-3 steps.
The independent bounds \(A_-(c_+)^m c_-^n\) and \(A_+(c_-)^m c_+^n\)
enclose one through length 26 only for \((15,8)\) and \((17,9)\).
Every mixed return has a cyclic 3-to-side transition, including
across the starting point. The cap after that row 3 is \(TD\) for the
relative minus magnitude, so replacing one upper side factor by
\((1+e(c_-)TD)/(1-e(c_-))\) makes the upper product for \((15,8)\)
strictly smaller than \(9993/10000\). This excludes all positive
returns of length at most 25. Four fixed-strength reachable witnesses
attain length 26 with strict threshold excess in the first return class.
[Period-26 witnesses and class certificate](ch39-folded-pell-period26.md)

The derivative of \(A_+(c)^{15}c^8\) has the sign of
\(8(1-D)c-7(1+D)<0\) on the interval, so
\(A_+(c)^{15}c^8<999966/10^6\). Independent endpoint bounds give
\(A_-(c)^{29}c^{15}>1005238/10^6\). These same-retention estimates
give a uniform drift to zero when a fixed mixed block with
\(m/n\le15/8\) is repeated, and to infinity when \(m/n\ge29/15\).
Pure row-3 and pure side blocks have the same respective obstructions.
Fixed words before and after the repeated block preserve the drift
since their multipliers are bounded above and away from zero.
The disk bound \(L\le2(1+\min(u,v))\) and the other native score bound
of 2 give a limiting score upper bound of 2, uniformly on \(I\).
The remaining count filter \(15/8<m/n<29/15\) excludes every block
of length at most 25 and permits only \((17,9)\) at length 26.

## Return structure and converging cutoffs

A positive nonseed payload has a unique continuous predecessor in the
all-row closure. A row-3 output has \(t'<1/1000\). Both side rows
have \(t'>1/200\) and \(\operatorname{sign}(d')=\sigma\), by the
caps and \(e>103/1000\). To undo the square, set
\(s=\sqrt{1-u'^2-v'^2}\), \((U,V)=(u',v')/(1+s)\), and take the
nonnegative roots \(J\pm K=\sqrt{2(t'\pm d')/(1+s)}\).
Undo the decoded pinch by dividing \(V,K\) by \(c\) on row 3.
On a side row the predecessor is
\(((1+e)U,V-\sigma eK,J-e,K-\sigma eV)/(1-eJ)\).
The denominators and both recovered plus coordinates are positive
on the admissible image.

The seed is isolated uniformly in strength. In a nonempty output
with \(u'>3/4,\ v'>1/2\) the square gives \(U>3/8,\ V>1/4\).
The side-pinch disk \(U^2/k^2+V^2\le1\) or the row-3 disk
\(U^2+V^2/c^2\le1\) then gives \(1-U^2-V^2>1/40\), and hence
\(1-u'^2-v'^2>1/6400\), separating such outputs from the seed.
Iterating the inverse shows that a sequence approaching a finite
payload eventually uses its exact word, even with varying strengths.
A sequence approaching a positive nonfinite payload has depths
tending to infinity and eventually shares each fixed-length suffix
of its backward itinerary. Finite payloads have no nonempty return.

At a positive returning payload the least predecessor period divides
every return length. Unique decoding gives every nonempty return
word as a positive power of one shortest word \(b\) with
\(|b|\ge26\). If the endpoints of pairs \(w_j,w_jh_j\) at the same
strength within each pair converge jointly to a common positive
nonseed payload, any fixed block \(h\) appearing infinitely often
as \(h_j\) returns that payload by continuity. Thus for each length
bound, sufficiently late nonempty gaps up to that bound are powers
of \(b\), or are absent in the case of no return. For accepted
cutoffs of one history converging to a nonseed maximizer, gaps
eventually have length at least 26. They tend to infinity in the
absence of a return, and uniformly bounded gaps force eventual
repetition of \(b\) throughout the row tail.

For approximants in an accepting DFA state \(q\) at a periodic
maximizer, the suffix \(b^j\) occurs eventually for each \(j\), so
\(q\) is in every image of \(\delta_b^j\). The stable image of a
finite deterministic map consists of its cycle states. Exhausting
the 43 transformations and composing with 132 or 231 gives
accepting cycles of length one or two. The possible accepting states
are \(\{2,10\}\) for 132 and \(\{0,4\}\) for 231. The state-tagged
payload returns under \(b\) or \(b^2\).

Conversely, convergence at the boundaries of a finite-entry
\(b\)-repetition and an accepting phase of the boundary DFA cycle
give accepted row-word cutoffs. For the lift to one addressed
history, use the native frame graph. Each retained row has 192
frames. The relation between two row classes has constant equal
in- and out-degrees, 32 for the same row and 16 otherwise. After
division by the degree each step is doubly stochastic. The block
product acts on one boundary class and is doubly stochastic too.
A vertex's reachable set has zero outgoing weight and therefore
zero incoming weight from outside. A positive edge into the vertex
then closes a path inside that set. Starting from an accepting
frame at a realizable boundary and repeating such a cycle gives
one addressed history with accepted gaps at most \(192|b|\),
conditional on boundary convergence and an accepting phase. The
one-or-two bound concerns DFA states.

## One accepted prepend lowers the score

Let \(w=3333\,1^{11}\,32\) and \(h=(213131)^4\,31\). The word \(h\)
has counts \((17,9)\) and sends state 0 to itself. The words \(w\)
and \(hw\) both enter suffix 132 at state 4 and end in state 10.

Put \(N=187069981436480798678220653021670177\),
\(\eta_-=N/10^{36}\), and \(\eta_+=(N+1)/10^{36}\).
The replay encloses \(L(w)-B\) strictly above zero at \(\eta_-\)
and strictly below zero at \(\eta_+\). The component of strict
excess containing \(\eta_-\) has a right endpoint in the open
interval. Throughout the entire closed interval,
~~~math
-211428216/10^{12}<L(hw)-B<-211428215/10^{12}.
~~~
This certificate uses signed projective interval arithmetic, with
exact outward rounding on a dyadic grid and a coordinate conversion
check against the landed square map. It applies to the chosen prepend
at an active crossing of the chosen witness. Existence of a different
improving prepend for every active candidate remains open.

## Finite scores and limiting payloads

A finite word and an infinite-depth payload can tie in score.
Let \(D_\eta\) be the intersection over \(N\ge1\) of the joint
fibers of closures of accepted graphs of length at least \(N\).
The finite-word isolation and bounded-depth compactness identify
\(D_\eta\) with the nonfinite points in \(J_\eta\). The gap
\(\max_{D_\eta}L<\max_{J_\eta}L\), using \(-\infty\) for an empty
fiber, is equivalent to every joint maximizing payload being finite.
With the gap, a level strictly between the scores excludes all
sufficiently deep nearby words by joint compactness. The same
finite list of scores, restricted to words maximizing at \(\eta\)
by continuity, gives the maximum for both closures near \(\eta\).

Let \(\eta_*\) be the supremum of strengths admitting finite
strict excess above \(B\). The fixed-strength maximum there is
\(B\), attained by the seed, by continuity of each finite word
score and density. Nonempty active attainment means that a word
has a strict-excess component with right endpoint \(\eta_*\).
A finite equality tie is a separate possibility. With finite active
attainment, \(\eta_*\) would be algebraic since the score equation
at such a crossing is a nonzero polynomial equation after clearing
the positive normalization. A strict joint tail gap at \(\eta_*\)
forces finite active attainment by the local finite envelope.

If there is no finite active crossing at \(\eta_*\), any sequence
of wordwise right endpoints approaching it has depths tending to
infinity. Compactness then gives a joint equality payload with an
infinite itinerary along a subsequence. An arbitrary moving-strength
sequence of strict excesses gives \(L\ge B\) at a joint limit.
Equality in the crossing construction comes from taking each word to
its own equality endpoint. Fixed-strength membership of a joint
equality payload, exact critical strength and finite nonempty active
attainment there remain open.

## Replay

Run from the experiment repository root.
~~~sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-periodic-attainment.py
~~~
The replay uses the DFA and square map from landed #3752. The
closed terminal argument invokes the current #3753 suffix proof.
The new checks cover rational period bounds, native transformations,
and the two-word crossing comparison.
