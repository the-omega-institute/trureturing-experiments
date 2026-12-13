# Pell returns at the critical strength and a periodic itinerary without a return

In the fixed Pell experiment, no positive threshold phase in the
period-26 class \((r,b)=(2,3)\) returns at the global critical
strength. At a weaker strength, there are infinitely many strict-excess
points in a joint depth-tail fiber with a periodic backward row itinerary
and no payload return.

Use the definite-sheet seed \((2,1,1,-2)\), the 64 native addresses,
one shared retention \(c=1-\eta\) per history, and the fixed sheet-blind
Bell readout \(S\). Write \(B=14/5\), \(L=2(u+v)/(1+t)\), and
\(C=[16257/20000,203233/250000]\). The accepting tags realize \(L\)
in magnitude. All other score forms have magnitude at most 2.
Let \(K_\eta\) be the fixed-strength accepted payload closure and
\(J_\eta\) the fiber of the joint closure of the accepted word graphs
over \(1-C\). Its depth tail is the intersection of the fibers obtained
by imposing each finite lower bound on word length.
[Native language and score reduction](ch39-folded-pell-native-language.md) ·
[Closures and predecessor decoding](ch39-folded-pell-periodic-attainment.md)

## Exclusion at the global critical strength

Let \(\eta_*\) be the supremum of strengths at which some finite
native history has \(|S|>B\), and put \(c_*=1-\eta_*\).
Four substitutions at positions 18, 20, 24 and 33 of the earlier
addressed 75-beat row word give a new finite witness. Its native
address lift ends at tag 10 and preserves the positive Bell readout.
At \(\eta=0.187100940568263\), the literal signed score exceeds \(B\)
by an amount in \([2457586,2457587]/10^{22}\). At the next grid point
\(0.187100940568264\), the excess lies in
\([-1024752,-1024751]/10^{22}\). The derivative of the squared
score is strictly negative throughout that interval. This word has
a unique crossing in the interval. By continuity at the lower
endpoint, \(\eta_*>0.187100940568263\).

The all-depth ceiling gives \(\eta_*\le 0.1871196\). At the upper
endpoint the joint closure has only the seed at \(L\ge B\). A sequence
of finite strict excesses approaching that endpoint would have a joint
limit with \(L\ge B\) distinct from the uniformly isolated seed. Thus
\[
0.187100940568263<\eta_*<0.1871196,\qquad
0.8128804<c_*<0.812899059431737.
\]
[75-beat witness](ch39-folded-pell-period26.md#a-finite-entry-at-larger-strength) ·
[Uniform ceiling](ch39-folded-pell-threshold.md#revised-uniform-ceiling) ·
[Joint terminal restriction](ch39-folded-pell-periodic-attainment.md#native-model-and-terminal-restriction-in-the-closures)

A positive length-26 return has 17 side rows and nine row-3 steps.
In class \((2,3)\) it has two cyclic row-3 runs and three direct
side switches. At a threshold phase of either closure the suffix is
132 or 231. The indexed class certificate excludes 14,556 of the
14,560 resulting words on all of \(C\). The survivors are
\[
\texttt{11111111111112333333332132},\qquad
\texttt{11111111111133333333121132}
\]
and their row-1/row-2 mirrors. Apply the existing directed-rounding
return-box test to each canonical word on the entire closed retention
interval \([0.8128804,0.812899059431737]\). Begin at the inherited
threshold-phase box. Intersect with each return image, enforcing the
terminal pinch floors and requiring a ratio multiplier of one and
\(L^2\ge196/25\). An undecided box after four maps is bisected in its
ratio coordinate. The closed children cover the full parent and
retain the same parameter interval. The first word takes 42 maps,
with five leaves above unit multiplier and four below threshold
score. The second takes 27 maps, with three leaves of each kind.
The mirrored words are excluded by row exchange. This proves the
claim in both \(K_{\eta_*}\) and \(J_{\eta_*}\).
[Indexed class certificate](ch39-folded-pell-period26.md#counting-and-excluding-the-class)

## Periodic backward itinerary without a return

Take the first word above as the chronological block \(a\), and use
the 75-row entry
\[
w=\texttt{122333122211233213121231111111111111233333333213211111111111112333333332132}.
\]
The first tag-10 period-26 certificate gives a native address lift of
\(w\) and a literal address loop for \(a\). Put
\(I_0=[0.812913218,0.812913578]\), let \(F_c\) be the block map, and
let \(T\) be the certified compact box in \((R,W,t,h)\), with
\(R=v/u\), \(W=u^2+v^2\), and \(h=d/v\) oriented toward row 2.
For every \(c\in I_0\), the entry payload \(x_0(c)\) is interior to \(T\).
The three \(W,t,h\) coordinate ranges map strictly inward, and the
two \(R\) faces map strictly outward in \(R\). At the two endpoints of
\(I_0\) the entry orbit exits by opposite faces. Every output from
\(T\) has \(L^2-B^2>17/10^6\).
[Exact entry, face, score and address checks](ch39-folded-pell-period26.md#fixed-strength-reachability)

Set \(x_n(c)=F_c^n(x_0(c))\) and let \(S_n\subset I_0\) consist of
retentions keeping \(x_0,\ldots,x_n\) in \(T\). Before a first exit,
the orbit cannot touch the opposite face, since that would force an
exit there on the next step. Finite-step continuity therefore makes
the two disjoint first-exit sets relatively open. Connectedness gives
a trapped retention, so the \(S_n\) are nested nonempty compact sets.
For large \(n\) they
exclude the endpoints. Set \(c_n=\min S_n\). If the whole segment
were interior, a slightly smaller retention would belong to \(S_n\).
An \(R\)-face touch at time \(k<n\) forces exit at \(k+1\), so
\(x_n(c_n)\) lies on an \(R\) face. Nested compactness gives
\(c_n\uparrow c_0=\min\bigcap_n S_n\in\operatorname{int} I_0\).

Along a diagonal subsequence the \(x_{n-j}(c_n)\) converge for each
fixed \(j\ge0\) to \(p_{-j}\in T\). Continuity gives
\(F_{c_0}(p_{-j-1})=p_{-j}\), with \(p_0\) on an outward face.
The approximants are the addressed cutoffs \(wa^{n-j}\) in tag 10 at
their respective retentions \(c_n\). Their depths diverge, placing
every \(p_{-j}\) in the joint accepted depth tail at \(1-c_0\).
Each point is a block output from \(T\) and has the certified strict
score margin. Its suffix is 132 with inlet tag 14 and an opposite-side
row before the inlet. The replay bounds its inlet ratio by
\([990939232,992928453]/10^9\), strictly inside
\((979/1000,10009/10000)\).
[Inlet bounds](ch39-folded-pell-threshold-inlet.md) ·
[Inlet check on the full box](ch39-folded-pell-period26.md#strict-finite-and-inlet-comparisons)

Unique positive predecessor decoding gives the left-infinite sequence
of repeated blocks \(a\) at this cut. Its least row period is 26 since
the two row counts 17 and 9 are coprime. If a word of length \(m>0\)
returned \(p_0\), repeating it 26 times would give the decoded
suffix \(a^m\). Hence \(F_{c_0}^m(p_0)=p_0\), and unique decoding
identifies \(F_{c_0}(p_0)\) with \(p_{-(m-1)}\in T\).
This contradicts \(F_{c_0}(p_0)\notin T\). A return of \(p_{-j}\)
would likewise fix it under a power of \(F_{c_0}\) and thus fix \(p_0\)
under that power. A repetition among the \(p_{-j}\) would itself be
such a block return, so the points are distinct.

The backward limit set and the omega-limit set of \(x_n(c_0)\) are
both compact and mapped onto themselves by \(F_{c_0}\). On their
union, the certified stable-coordinate diameter bound
\(D_{W,t,h}\le (0.006,0.0026,0.00004)D_R\) and the strict expansion
after accounting for those coordinates make the separation of the
images of the two \(R\) extrema greater than \(D_R\) whenever \(D_R>0\).
Both images lie in the union, so all diameters vanish. The two
sequences converge to the same fixed point in \(K_{1-c_0}\).

The exit-face construction gives joint membership using moving
retentions. Fixed-retention steering places the same nonreturning
points in the tag-10 depth tail at the single strength
\(1-c_0\in(0.187086422,0.187086782)\), below the critical window.
The remaining return classes and longer periods at \(\eta_*\),
and general nonempty active attainment at \(\eta_*\) remain open.
[Fixed-strength proof and replay](ch39-folded-pell-fixed-retention.md)

## Replay

Run `python3 experiments/ch39-omega-research/replay/ch39-folded-pell-critical-return.py`
from the repository root. It uses the period-26 replay modules, verifies
the two closed exclusion covers, checks both finite witnesses,
and recomputes the strict face, score, inlet and native address premises.
The exit-face argument uses compactness and needs no numerical
selection of the trapped retention.
