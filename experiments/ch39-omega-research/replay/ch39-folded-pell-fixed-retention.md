# Fixed-strength Pell steering and nonreturn

Every marked point of the weaker period-26 backward orbit from #3763
is a limit of accepted histories of unbounded depth at the **same**
strength \(\eta_0\in(0.187086422,0.187086782)\), in tag 10. Each point
has least backward row period 26, squared Bell score greater than
\(196/25+17/10^6\), and no positive-length payload return. The
steering lemma below also applies to arbitrary finite suffixes.

Use the definite-sheet seed \((2,1,1,-2)\), the 64 native addresses,
normalized squares after pinching, and the fixed sheet-blind Bell
readout. Each history uses a single retention \(c=1-\eta\) in
\(C=[16257/20000,203233/250000]\). For an accepting tag, the native
language supplies an address lift attaining \(L=2(u+v)/(1+t)\) as
a positive Bell score. Prefixes can use any row. [Native language](ch39-folded-pell-native-language.md)

For an accepting tag \(\tau\), the fixed-strength depth tail is the
intersection over \(N\) of the closures of tag-\(\tau\) outputs of
length at least \(N\) at \(c\). The joint depth-tail fiber permits
retentions in \(C\) tending to \(c\) along the approximating sequence.
Use the co-moving coordinates \(R=v/u>0\), \(x=\log R\), and
\(z=(s,t,h)\), where \(s=\sqrt{1-u^2-v^2}\) and \(h\) is the
normalized difference \(d/v\) in the orientation
positive after row 1. These are continuous coordinates on positive
plus payloads, with \(u=\sqrt{(1-s^2)/(1+R^2)}\), \(v=Ru\), and
\(d=vh\).

## Recurrence and terminal matching

Write \(M=137/10000\), \(P=R^2/(1+R^2)\), and \(e=(1-c)/(1+c)\).
The row factors are
\[
(A,D,J,G)=
\left(\frac{1-e}{1+et},\frac{1+\sigma eh}{1+et},
      \frac{e+t}{1+et},\frac{e+\sigma h}{1+\sigma eh}\right)
\]
on a side row (\(\sigma=1\) for 1, \(\sigma=-1\) for 2), and
\((1,c,t,h)\) on row 3. Put
\[
Y=(1-s^2)PD^2,\qquad Z=(1-s^2)((1-P)A^2+PD^2).
\]
Then \(R'=RD/A\), \(s'=(1-Z)/(1+Z)\),
\(t'=(J^2+G^2Y)/(1+Z)\), and \(h'=\sigma JG\) on a side row
or \(JG\) on row 3. The physical seed gives \((R,z)=(3/4,0)\).
[Physical update and rational derivative bounds from #3765](ch39-folded-pell-unbounded-crossings.md#matched-terminal-slope)

For the auxiliary dynamics use the signed rectangle
\[
\mathcal D=[-1/4,1/4]\times[0,M]\times[-M,M].
\]
This gives invariance for the recurrence on the entire rectangle,
including auxiliary data with \(Z>1\). In fact \(3/5\le Z\le
(101/100)^2<5/3\), so \(|s'|\le1/4\). The bounds \(0\le Y\le Z\)
and \(|J|,|G|\le(e_{\max}+M)/(1+e_{\max}M)\) on the sides give
\(t',|h'|\le M\), and on row 3 one can use \(|J|,|G|\le M\).
Physical histories still have \(s\ge0\). The same derivative
majorants apply to the signed rectangle since \(s\) enters the update
through \(s^2\) and the bounds use \(|s|\).

At fixed \(c\), the transverse Lipschitz bounds are
\(\alpha=16/25\) in \(z\) and \(\beta=4/25\) in \(x\).
The log increment is \(\gamma=11/100\) Lipschitz in \(z\).
Row 3 adds \(\log c\) to \(x\), and a side row has multiplier in
\([11/10,6/5]\). Only \(Y,Z\) depend on \(P\), and
\(|\partial_P Y|,|\partial_P Z|\le(101/100)^2\).
Together with the lower bound \(1+Z\ge8/5\) and the factor bounds
\(|J|,|G|\le3/25\), the quotient rule gives
\(\|\partial_P z'\|_\infty<2\). Thus the recurrence extends to \(R=0\)
in \(z\), replacing \(R\) by zero costs at most \(2R^2\) in one
transverse step, and the \(x\)-derivative bound can be sharpened to
\(\min(\beta,4R^2)\) using \(\partial_x P=2P(1-P)\).

For two trajectories through \(N\) common rows with equal terminal
\(x\), let \(D_i=\|z_i-\bar z_i\|_\infty\). Backward telescoping gives
\[
|x_i-\bar x_i|\le\gamma\sum_{j=i}^{N-1}D_j.
\]
Put \(q=7/10\) and \(E=\max_{0\le i\le N}q^{-i}D_i\). For \(i<N\),
\[
q^{-i-1}D_{i+1}\le
\frac{\alpha+\beta\gamma/(1-q)}q E
=\frac{524}{525}E.
\]
Consequently \(D_i\le q^iD_0\) at every cut, and the difference in
inlet log ratios is at most \(\gamma D_0/(1-q)\).
At any fixed transverse inlet in \(\mathcal D\), the terminal
log-ratio map of a finite suffix is continuous and onto, since it
differs from its input by a bounded sum of increments. The estimate
makes it injective, and its behavior at both infinities makes it
strictly increasing. Its inverse is continuous. For a suffix \(b\),
write \(Z_b(x)\) for the continuous terminal transverse value of the
guide starting at \(z=0\) and ending at log ratio \(x\).

## Fixed-retention steering lemma

**Lemma.** Fix \(c\in C\) and any finite chronological row suffix
\(b\). At this exact \(c\) the words
\[
3^n(1\,3^m)^j3^r1^\ell b
\]
have dense terminal log ratios, even after imposing any finite
lower bound on depth. Here \(n\ge4\) and \(\ell\ge2\) are even,
\(m\ge3\) and \(r\ge1\) are odd, and \(j\ge1\). The prefix before
\(b\) ends at tag 9.

The DFA follows \(3^4\) to 14, and \(33\) fixes 14. The word \(13\)
fixes 14, so \(1\,3^m\) fixes 14 for all allowed \(m\).
An odd row-3 run takes 14 to 9, where \(11\) fixes the tag.
The terminal tag of the whole word is therefore the image of 9
under \(b\).

### Inverse phases of a long row-1 run

At \(R=0\) let \(z_*\) be the fixed point of row 1. It exists by
contraction on \(\mathcal D\). Its log multiplier is
\(A_*=\log((1+eh_*)/(1-e))>0\). For a guide starting at \(z=0\)
through \(1^\ell b\), let \(I_\ell(x)\) be the initial log ratio
that gives terminal \(x\). Then
\[
I_\ell(x)+\ell A_*\longrightarrow\Theta_b(x)
\]
locally uniformly, and \(\Theta_b\) is continuous and strictly
increasing.

To see the convergence, restrict \(x\) to a compact interval.
The ratio at the end of \(1^\ell\) is bounded because \(b\) is
fixed and all row multipliers have positive lower and upper bounds.
At cut \(i\) in the run this gives \(R_i\le H(10/11)^{\ell-i}\)
with a constant \(H\) independent of \(\ell\). Contraction against
\(z_*\) gives
\[
\|z_i-z_*\|_\infty\le
\alpha^i\|z_*\|_\infty+\frac{2R_i^2}{1-\alpha}.
\]
Here \(R_j\le R_i\) for \(j\le i\) within the run. In the
telescoping sum for \(I_\ell(x)+\ell A_*\), subtract \(A_*\) from
each side increment. Deleting the first and last \(N\) side
increments leaves a middle sum bounded in absolute value by
geometric tails in \(\alpha^N\) and \((10/11)^{2N}\), using
\(\gamma\). The first \(N\) increments converge uniformly to the
boundary iterates from \(z=0\), since their input ratios tend
uniformly to zero. For the last \(N\) increments and the fixed
suffix \(b\), compare any two guides with the same terminal \(x\)
on their whole common suffix \(1^{\min(\ell,\bar\ell)}b\).
Their transverse distances in the retained final segment tend
uniformly to zero by terminal matching, hence so do the differences
in its increments. This gives the uniform Cauchy criterion on the
compact interval.

For strict increase, compare two guides ending in that interval
and write \(X_i=|x_i-\bar x_i|\). During the run,
\(D_{i+1}\le\alpha D_i+\beta_i X_i\), where
\(\beta_i=\min(\beta,4\max(R_i,\bar R_i)^2)\) and \(D_0=0\).
Forward telescoping gives
\[
X_i\le X_0+\gamma\sum_{k<i}D_k
\le X_0+\frac{\gamma}{1-\alpha}\sum_{k<i}\beta_k X_k.
\]
Iteration bounds \(X_i\) by
\(X_0\exp(\gamma\sum_{k<i}\beta_k/(1-\alpha))\).
The geometric ratio bound controls the full sum independently of
\(\ell\), and the same recurrence controls \(D_\ell\) by a constant
times \(X_0\). The fixed suffix \(b\) adds a finite Lipschitz factor
by the one-step bounds. Hence \(|x-\bar x|\le K|I_\ell(x)-I_\ell(\bar x)|\)
with \(K\) uniform in \(\ell\). The increasing inverse maps
retain strict increase in the limit.

If the actual inlet has transverse value \(z_{\mathrm{in}}\), its
inverse at any terminal \(x\) differs from \(I_\ell(x)\) by at most
\(\gamma\|z_{\mathrm{in}}\|_\infty/(1-q)\) by terminal matching.
Therefore for any \(x_-<x_+\), it suffices to put
\(x_{\mathrm{in}}+\ell A_*\) in a compact subinterval of
\((\Theta_b(x_-),\Theta_b(x_+))\), with \(\ell\) large and
\(z_{\mathrm{in}}\) small. Monotonicity puts the terminal log
ratio in \((x_-,x_+)\).

### Phases realized by the native prefix

Fix an odd \(m\ge3\) and put \(g_m=1\,3^m\). Its boundary map at
\(R=0\) contracts by \(\alpha^{m+1}\). The part of \(\mathcal D\)
with \(s,h\ge0\) is invariant under rows 1 and 3 on this boundary.
Row 1 gives \(t,h>0\), since \(e>0\) and \(J,G\ge e\) there.
Row 3 gives \(t'=t^2/(2-s^2)>0\) and \(h'=th>0\) when \(t,h>0\).
At the block fixed point the inlet \(h_m\) therefore satisfies
\(0<h_m\le M^{m+1}\). The block log increment there is
\[
B_m=m\log c-\log(1-e)+\log(1+eh_m)<0.
\]
The inequality follows from the block multiplier bound
\(\lambda_m=(6/5)c^m<1\).

After \(3^n\) the seed has \(R_n=(3/4)c^n\), \(t=h=0\),
and \(0\le s\le3R_n^2\). This last bound follows inductively from
\(s'\le s/4+R^2\) on these row-3 steps and \(3c^2>7/4\).
Along \(g_m^j\), the ratio at successive block inlets is bounded
by \(R_n\lambda_m^i\), and within each block by \(6/5\) times
its inlet ratio. The sum of squared ratios over all those steps
is \(O_m(R_n^2)\) uniformly in \(j\).
Compare the transverse trajectory to the repeated boundary map
from zero. Its initial error is at most \(3R_n^2\) and its
one-step error satisfies \(D_{i+1}\le\alpha D_i+2R_i^2\).
Summing the geometric bound gives \(\sum D_i=O_m(R_n^2)\),
so the sum of the log increments differs from that of the
boundary trajectory by \(O_m(R_n^2)\).

The boundary sum is \(jB_m+\kappa_m+o(1)\) as \(j\to\infty\).
Here \(\kappa_m\) sums the deviations of the successive boundary
block increments from \(B_m\). The series is absolutely
convergent by contraction and the log Lipschitz bound.
The final \(3^r\) adds \(r\log c\) exactly. It sends transverse
values to zero uniformly for bounded inlet ratios, because the
zero-ratio row-3 map fixes zero, and the error is bounded by
\(\alpha^r\|z_0\|_\infty+2R_0^2\sum_{i=0}^{r-1}\alpha^{r-1-i}c^{2i}\)
with \(R_0,z_0\) the inlet to \(3^r\).
Thus at entry to \(1^\ell\) the transverse value tends to zero
and the adjusted log ratio is
\[
x_{\mathrm{in}}+\ell A_*=
\log(3/4)+\kappa_m+(n+r)\log c+jB_m+\ell A_*+o(1).
\]
The error tends to zero as \(n,j,r\to\infty\) with \(m,c\) fixed.

### Density of the phases

Let \(H_m\) be the closed additive group generated by \(2\log c\),
\(B_m\), and \(2A_*\). Write \(n+r=1+2a\) and \(\ell=2d\).
For every lower bound on \(n,r,j,\ell\), the closure of the values
\(2a\log c+jB_m+2dA_*\) is \(H_m\).
Indeed, all sufficiently large \(a\) admit a split
\(n=2a_1,\ r=1+2a_2,\ a_1+a_2=a\) with both counts above the
required bounds. If the generators are commensurate, either
negative generator forms a positive integer zero combination with
the positive one. Adding both zero combinations to any integer
representation raises every coefficient arbitrarily. Otherwise
one negative generator has an irrational ratio with the positive
one. Fix the unused negative count above the required bound.
The fractional parts of the positive multiples of the absolute
irrational ratio are dense, including after any finite cutoff.
Choosing the corresponding positive count by integer translation
gives the desired approximation, with both counts arbitrarily
large because the generator signs are opposite.

Put \(v_0=-2\log c>0\). Each \(H_m\) is the line or a discrete
grid of spacing \(v_0/d_m\) for an integer \(d_m\ge1\), since it
contains \(v_0\). If all sufficiently large odd \(m\) gave grids
of spacing at least \(\epsilon>0\), their denominators would
belong to a finite set. Then the residues of \(B_m\) modulo \(v_0\)
would also belong to a finite set. On odd \(m\) those residues
are the residues of \(\log c-\log(1-e)+\delta_m\), with
\(\delta_m=\log(1+eh_m)>0\) tending to zero. They approach one
residue on the circle without equaling it for all large \(m\),
which is impossible for a finite set. Thus some group is dense
or the spacings are arbitrarily small.

Given \((x_-,x_+)\), choose \(m\) so the translated group
\(\log(3/4)+\kappa_m+\log c+H_m\) meets the interior phase
interval in the inverse calculation. Keep this \(m\) fixed
while choosing arbitrarily large counts with phases near that
point. Their errors tend to zero and their transverse inlets
tend to zero. The inverse comparison yields the claimed terminal
ratios and depths, all at the original \(c\).

## Fixed-strength nonreturn

Let \(a=\) `11111111111112333333332132` and \(F_c\) be its
block map. The exit-face construction of #3763 gives
\(c_0\in(0.812913218,0.812913578)\) and points \(p_{-j}\) for
\(j\ge0\) in its compact tube \(T\), with
\(F_{c_0}(p_{-j-1})=p_{-j}\) and \(F_{c_0}(p_0)\notin T\).
Specifically, the finite entry is interior to \(T\), the three
transverse faces map inward, and the ratio faces map strictly
outward in the ratio. At the retention endpoints the entry orbits
exit by opposite faces. The two first-exit classes are relatively
open by finite-step continuity and absence of any earlier touch
of the opposite outward face. Connectedness then gives a trapped
retention. For the nested compact sets of retentions trapped
through depth \(n\) in block iterates, their least retentions
\(c_n\) increase to \(c_0\) in the open interval. For all large
\(n\) the final iterate at \(c_n\) touches a ratio face. Otherwise
the segment would be interior and could be continued in retention
to the left, since an earlier touch forces exit on the next step.
Diagonal limits of the cutoffs \(n-j\) give the stated orbit and
its outward face at \(j=0\). All \(p_{-j}\) are block outputs
from \(T\), hence have squared excess \(>17/10^6\).
[Exit-face certificate from #3763](ch39-folded-pell-critical-return.md#periodic-backward-itinerary-without-a-return)

Fix \(j\) and \(k\ge1\). The orbit of \(p_{-j}\) enters \(a^k\)
at \(p_{-j-k}\) in the working rectangle. With suffix \(b=a^k\)
the steering lemma gives finite words at \(c_0\) with terminal
log ratio as close to \(x(p_{-j})\) as desired. The first \(a\)
sends 9 to 10 and \(a\) fixes 10. Hence all these words lift
to native histories with the positive Bell readout. Compare
both trajectories through \(b\) to their guides at their own
terminal ratios. The final transverse difference is bounded by
\[
q^{26k}+\|Z_b(x_{\mathrm{word}})-Z_b(x(p_{-j}))\|_\infty
\]
using the signed rectangle's diameter \(1/2\) for each inlet
comparison. For each \(k\), continuity of the guide permits a
log-ratio tolerance making the second term less than \(1/k\)
and the log-ratio difference less than \(1/k\). Taking \(k\to\infty\)
places \(p_{-j}\) in the fixed-strength tag-10 depth tail.
For sufficiently large \(k\), the finite histories also have
strict excess at \(c_0\) by continuity of the score.

In fact, given any positive payload with an admissible backward
orbit repeating \(a\) in the working rectangle, membership in the
fixed-strength accepted closure is equivalent to the following
ratio test. For every \(k\) and every tolerance, there is an accepted
word with suffix \(a^k\), terminal tag 10, and terminal log ratio
within that tolerance. For necessity, positive predecessor
decoding forces any sufficiently close approximant to share
\(a^k\). The image of the DFA under \(a\) is \(\{10,14\}\), whose
only accepting tag is 10. For sufficiency, the guide comparison
above applies to words passing the test and gives depth-tail
membership.

Unique positive predecessor decoding identifies the backward
rows with repetitions of \(a\). Its least period is 26, since
a shorter least period would divide 26 and make \(a\) a power
with exponent dividing both its 17 side rows and its nine row-3
steps. If a finite row word of length \(m>0\) returned \(p_0\),
repeating it 26 times would give the decoded chronological
suffix \(a^m\) and hence \(F_{c_0}^m(p_0)=p_0\). The unique
predecessor through the last \(m-1\) blocks would identify
\(F_{c_0}(p_0)\) with \(p_{-(m-1)}\in T\), a contradiction.
A return at any marked earlier point likewise implies a block
power fixes it, so that power also fixes \(p_0\). A repetition
among the marked points would itself give a block return.
Thus the points are distinct and none has a positive-length
payload return. Their common backward limit is the fixed point
established by the expansion and stable-coordinate diameter
bounds in #3763.
[Positive predecessor decoding](ch39-folded-pell-periodic-attainment.md#return-structure-and-converging-cutoffs) ·
[Backward limit](ch39-folded-pell-critical-return.md#periodic-backward-itinerary-without-a-return)

The strength furnished here is below the finite strict-excess
lower witness for the global critical strength. The result is
about a weaker fixed-strength fiber. The remaining return classes
and finite active attainment at the critical strength are open
in this argument.

## Four-state fiber corollary

**Corollary.** Fix \(c\in C\) and an accepting tag \(\tau\). Let \(p\)
have positive plus coordinates and belong to the tag-\(\tau\) joint
depth-tail fiber at \(c\). Suppose that for arbitrarily long
suffixes \(v\) a joint approximating sequence for \(p\) uses
that suffix with entrance tag in \(Q=\{4,9,10,14\}\). Then \(p\)
belongs to the tag-\(\tau\) fixed-strength depth tail at \(c\).
The suffixes may be periodic or aperiodic.

For each such suffix \(v\) of length \(N\), pass to a subsequence
with common entrance tag \(u_0\in Q\). The inlet log ratios
are bounded, since the terminal ratios tend to a positive
value and the row multipliers have uniform positive lower
and upper bounds on \(C\). The transverse coordinates are
in the compact rectangle. A subsequential inlet limit therefore
maps to \(p\) through \(v\) at \(c\), by continuity in \(c\).
From tag 9 the connectors \(1,\varepsilon,12,2\) reach
\(4,9,10,14\), respectively, with \(\varepsilon\) the empty word.
Apply steering with \(b\) equal to the connector for \(u_0\)
followed by \(v\). At fixed \(c\) this gives accepted tag-\(\tau\)
histories of diverging depths and terminal log ratios tending
to \(x(p)\). Their inlets to \(v\) have a convergent subsequence
by the same compactness argument. The resulting fixed-strength
tag-\(\tau\) limit has the same terminal \(x\) as \(p\), and its
transverse distance from \(p\) is at most \(q^N/4\) by
terminal matching. Both inlet limits have physical \(s\ge0\),
so their transverse diameter bound is \(1/4\).

The fixed-strength depth tail is closed, so these limits
converge to \(p\) as the suffix lengths tend to infinity.
Also \(Q\) is closed under every row. Choose one finite history
from each constructed family with terminal coordinates tending
to those of \(p\) as \(N\) grows. For any desired shorter suffix
length, these histories eventually enter that suffix in \(Q\).
There are finitely many words of that length, so a subsequence
shares a suffix of that length and converges to \(p\).
Constant-strength histories are admissible joint histories, giving
equality of the positive fixed and joint depth tails under the
stated four-state suffix condition.

## The untagged threshold fibers

Work in the comparison band for the fixed Pell preparation, pinches, normalized square and sheet-blind Bell readout. Let \(K_\eta\) be the fixed-strength accepted payload closure and \(J_\eta\) the joint graph closure fiber. These fibers forget the DFA tag. Let \(B=14/5\). The fixed-strength steering lemma permits approximation of any positive terminal ratio with arbitrarily deep histories at a single retention. A fixed connector may follow its tag-9 prefix. Matched terminal ratios contract transverse differences by at least the factor \((7/10)^N\) over a common suffix of length \(N\).

**Proposition.** Every nonseed payload \(p\in J_\eta\) with \(L(p)\ge B\) belongs to \(K_\eta\). If it arose in the joint depth tail, it belongs to the fixed-strength depth tail. The approximants for this depth-tail conclusion can end in tag 10 for suffix 132 and tag 4 for suffix 231.

The positive plus coordinates follow from \(L\ge B>2\) and the disk bound. The terminal restriction gives suffix 132 or 231. First consider a joint approximating sequence of bounded depth. Pass to one fixed accepted row word and take the limit of its score and payload at \(c=1-\eta\). It realizes \(p\) directly.

For approximants of unbounded depth, fix any \(N\ge3\) and pass to a subsequence with the same length-\(N\) suffix \(v\). Pass to a further subsequence with convergent inlet coordinates for this finite suffix. The inlet ratio is bounded above and away from zero by the bounds on the row multipliers and the positive limiting terminal ratio. The limiting inlet, propagated through \(v\) at retention \(c\), gives \(p\).

The native DFA is closed on \(Q=\{4,9,10,14\}\). Put \(A=\{4,14\}\) and \(D=\{9,10\}\). Every row switches between \(A\) and \(D\). From \(A\), final row 2 reaches tag 10. From \(D\), final row 1 reaches tag 4. Choose the inlet class of \(v\) so its final row has the appropriate preceding class. The steering prefix ends in tag 9, in \(D\). Use the empty connector for \(D\) and row 1, which reaches tag 4, for \(A\). Steering followed by that connector and \(v\) gives accepted fixed-\(c\) words of arbitrarily large depth whose terminal ratios approach the ratio of \(p\). This step uses every selected suffix row and may change the terminal tag from the original joint approximants.

Pass to a convergent subsequence of the fixed-strength inlets to \(v\) as above. The two limiting trajectories through \(v\) have the same terminal ratio. Their transverse inlet distance is at most \(1/4\) because both are physical. Their output distance is bounded by \((7/10)^N/4\). The resulting fixed-strength limit lies in the depth tail. Let \(N\) tend to infinity and use its closedness.

**Corollary.** At the global active critical strength there is a nonseed accepted fixed-strength closure point that attains \(14/5\). Take finite strict excesses with strengths tending to the supremum. The upper and lower bounds put the critical strength in the comparison band. Compactness gives a joint limit with \(L\ge B\), and the uniform isolation of the seed excludes it as the limit. The proposition transfers the limit to \(K_{\eta_*}\). Continuity of each finite word's score implies that at \(\eta_*\) no finite word strictly exceeds \(B\), since such a word would remain strict at a higher strength. The same upper bound extends to \(K_{\eta_*}\). Thus the transferred limit attains equality. Whether it is realized by a nonempty finite word remains open.

## Replay

Run from the repository root with standard Python 3 and assertions enabled.

```sh
python3 experiments/ch39-omega-research/replay/ch39-folded-pell-fixed-retention.py
```

The replay recomputes the #3763 exit-face, score, and addressed
loop premises, runs the native language checks, and uses the
#3765 rational derivative audit in place. The new exact checks
cover the low-ratio estimates, the signed rectangle bound,
the prefix identities for all allowed exponents, the block
period and accepting tag, and the four-state connectors.
The inverse-phase limits, density, and diagonal approximation
are proved above. They require no numerical selection of \(c_0\).
