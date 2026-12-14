# Book #8453 · Tag-4 comparison of L and E

Let \(I\) be the closed bracket
\[
\left[
0.1871010966621635361442339354994812366283408444686970436993084599703193,\quad
0.187101096662163536144233935499481236628340844486726034276229843177192744057248
\right].
\]
Set \(R_0=1.00155661247005355152590421080527037820301919654065\),
\(r=4.627\cdot10^{-29}+3.4\cdot10^{-42}\), and
\(J=[R_0/(1+2r),R_0(1+2r)]\). All rows are chronological. Use the
definite-sheet seed \((2,1,1,-2)\), all 64 J.5 addresses, pinching followed
by trace-normalized squaring, a single retention \(c=1-\eta\) per history,
and the fixed sheet-blind readout \(ZZ+ZX+XZ-XX\). The root is DFA tag 0
and the rooted chart inlet is \((R,s,t,h)=(3/4,0,0,0)\).
[Native language](sources/ch39-folded-pell-native-language.md)

For the admitted tag-4 tails \(L,E\) defined below and every
\((\eta,R)\in I\times J\),
\[
H_L(\eta,R)-H_E(\eta,R)
\in [9629457639599,9629457639600]\,10^{-100}.
\]
Here \(H\) is the squared Bell score of the attainable positive arm.
The same enclosure holds for \(H_U(\eta)-H_E(\eta,R_U)\) when \(U\)
is a rooted row history ending in the full continuation \(V\) below,
ends at accepting tag 4 at a compatible even depth, and has actual
terminal ratio \(R_U\in J\). For \(U\), \(H_U\) denotes the score on its
positive native address lift. The negative lift, when realized, has
the same squared score and the remaining forms have absolute score
at most 2. The replay also bounds \(H_E(\eta,R)>7\) on the rectangle,
so the positive lift attains the largest squared readout of such a
row history.

For each fixed \(\eta\in I\) and each fixed positive-width interval
strictly inside \(J\), there is such a history with ratio in that
interval at every sufficiently large prescribed even depth. The
sufficient depth may depend on \(\eta\) and on the interval.

## Admission and compatible depths

The file `inputs.json` records the entire chronological endings.
Tail \(E\) uses the period `32` at tag 2 followed by the 71-row ending
\(b_E\). Its reachable entry is `2` from the root. Tail \(L\) uses
the period `31` at tag 0 followed by the 124-row ending \(w\). Define
\(V=(31)^{150}w\). The two pure guides use
\(B_E=(32)^{180}b_E\) and \(B_L=V\). The finite guides have 431 and 424
rows, respectively, and share the last 73. The input words and guide
inlet brackets come from the approved R541 comparison. The source
hashes and R541/R542 provenance are in the data file. [Exact data](inputs.json)

The landed 16-state transition table verifies the entry, the two
period loops and the tag-4 ending of each. Any finite suffix of either
left-infinite itinerary occurs at the end of an accepted rooted word
by taking sufficiently many periods. Thus each suffix has a reachable
reverse preimage of tag 4. The fixed-strength all-tag realization
theorem gives both profiles at each \(R>0\) in the fixed-strength
tag-4 depth tail, with the specified suffixes preserved.
[All-tag realization](sources/ch39-folded-pell-all-tags-closure.md#suffix-profiles-and-a-finite-depth-score-envelope)

The replay checks that every DFA edge changes parity, with even cut
tags \(\{0,4,5,6,7,8,14,15\}\). The action of \(V\) on tags 0 through
15 is
\[
(4,9,9,9,4,4,4,4,4,9,9,9,9,9,4,4).
\]
Since \(|V|=424\), an even-depth rooted word ending in \(V\) ends at
tag 4. An odd-depth rooted word carrying \(V\) ends at rejected tag 9.
For example, `1V` reaches tag 9. Applying fixed-length steering with
continuation `1V` yields rejected odd-depth histories with ratios in
the interior of \(J\). Their physical squared scores are at most 4.

For the accepted existence statement, apply fixed-length steering
with continuation \(V\), a single \(\eta\), and the target log-ratio
interval. That theorem steers with a prefix of \(S\) row pairs ending
at tag 0 for every sufficiently large \(S\). The total depth
\(2S+424\) runs through all sufficiently large even depths. A
positive-width interval may be handled using an open interval in
its interior.
[Fixed-depth steering](sources/phase-word-proof.md#ratio-hits-at-every-sufficiently-large-compatible-depth)

## Exact signed calculation

Use the landed functions `step` and `squared_score` in the
\((R,s,t,h)\) chart. Pure guides have transverse inlet zero. For
each guide the two exact inlet endpoints in `inputs.json` give
terminal ratios strictly below and above the full target interval,
uniformly on \(I\). The terminal map at fixed \(c\) and transverse
inlet is continuous and strictly increasing, so its inverse
inlet for each \(R\in J\) lies between those endpoints. Propagating
the resulting inlet boxes gives simultaneous enclosures at every
cut. [Landed row and score](sources/ch39-folded-pell-finite-excess.py)
[Terminal matching](sources/ch39-folded-pell-fixed-retention.md#recurrence-and-terminal-matching)

On each shared row put \(X=(R,z)\), \(z=(s,t,h)\), and take deltas in
the order \(L-E\). For an intermediate expression \(f\), carry the
two values and coefficients \(D_f\) such that \(\delta f=D_f\delta X\).
Coordinates use the corresponding unit row and common constants use
zero. The rules are
\[
D_{fg}=g_LD_f+f_ED_g,\qquad
D_{f/g}=(D_f-(f_E/g_E)D_g)/g_L,\qquad
D_{f^2}=(f_L+f_E)D_f.
\]
For \(p(q)=q/(1+q)\), \(D_{p(q)}=D_q/((1+q_E)(1+q_L))\).
These identities follow by cross multiplication and apply also at
coincident input values. The checker obtains the block matrix
\(\left(\begin{smallmatrix}m_i&a_i\\ b_i&J_i\end{smallmatrix}\right)\)
for each native row by calling the same landed operator with these
arithmetic rules.

At the terminal cut the common ratio gives \(\delta R_n=0\).
The relation \(\delta R_i=K_i\delta z_i\) then follows by backwards
substitution from \(K_n=0\) and
\[
K_i=\frac{K_{i+1}J_i-a_i}{m_i-K_{i+1}b_i},\qquad
\delta z_{i+1}=(J_i+b_iK_i)\delta z_i .
\]
The checker starts with the transverse score coefficient row \(A_n\)
from the landed squared score at the common terminal ratio, and uses
\(A_i=A_{i+1}(J_i+b_iK_i)\). Thus the guide score difference is
exactly \(A_0\delta z_0\) at the cut preceding the shared rows.
The minimum matching denominator is bounded below by
\(812898482373\cdot10^{-12}\). Each division checks positivity.
Landed integer-grid intervals with step \(10^{-166}\) enclose
every operation across the closed rectangle.
[Landed interval arithmetic](sources/interval_guide.py)
[Replay](replay.py)

For a block \(b\) with \(n_s\) sides and \(n_3\) centers write
\(W(b)=5(5/8)^{n_s}(17/40)^{n_3}\). The weighted transfer theorem
bounds the absolute squared-score difference between its pure guide
and a physical trajectory carrying \(b\) at the same retention
and terminal ratio by \(W(b)\). Its continuity limit gives the same
bound for either admitted tail. The proof uses the whole matched
suffix in each transfer. For \(B_E\) the counts are \((227,204)\).
For \(V\) they are \((232,192)\). The replay adds the symmetric
cost \(W(B_E)+W(V)<10^{-115}\) before rounding the difference to units
of \(10^{-100}\). Either \(L\) or any qualifying \(U\) can use the
same guide \(V\). The replay also verifies
\(\lvert H_U-H_L(\eta,R_U)\rvert\le 2W(V)<10^{-115}\).
[Weighted transfer](sources/weighted-transfer.md#signed-transport)
[Exact receipt](receipt.json)

## Optimized E and the endpoint

The inherited `231` optimizer localization puts the global maximizing
ratio of \(E\) inside the central band \([3/4,4/3]\). On this band the
finite pure guide has log-score curvature at most \(-3/10\) with
respect to \(\log R\). With the two endpoints of each secant taken
equal, the same arithmetic differentiates the landed operations.
For the optimizer calculation, the replay uses a mean-value enclosure
of the inverse guide inlet at \(R_0\). At fixed \(c\), write \(F_c\)
for the terminal ratio as a function of inlet, \(p\) for the midpoint
of the known inlet bracket, and \(u_*\) for the inlet mapping to \(R_0\).
The equality \(u_*=p+(R_0-F_c(p))/F_c'(\xi)\) for \(\xi\) in that
bracket gives a tighter inlet enclosure with a positive derivative
denominator. Evaluating the derivative on the tighter interval gives
\(\lvert d\log H_{B_E}/d\log R\rvert\le1039\cdot10^{-45}\) at \(R_0\),
less than \(3r/40\).
[Curvature and localization](sources/ch39-folded-pell-profile-curvature.md)
[Exact receipt](receipt.json)

Outside the interior of \(J\) in the central band,
\(d=|\log(R/R_0)|\ge\log(1+2r)>r\). The log-score drop of the guide
from \(R_0\) is at least
\(3d^2/20-3rd/40\ge 3r^2/40>10^{-58}\).
The score at \(R_0\) exceeds 7. With \(\ell=3r^2/40<1\), the additive
drop exceeds \(7\ell/2>2W(B_E)\). Transfer therefore places the
maximizer of \(E\) strictly inside \(J\). At that optimizer's ratio
the common-ratio bound gives
\(\max_R H_L(\eta,R)-\max_R H_E(\eta,R)>9.62\cdot10^{-88}\)
throughout \(I\).

At the inherited tail crossing \(\tau\in I\), the full accepted
fixed-strength depth-tail maximum is \(T=196/25\). Since \(L\) is
admitted there, it follows that \(T-\max_R H_E(\tau,R)>9.62\cdot10^{-88}\).
The sign of \(H_U(\tau)-T\), the globally maximizing itinerary,
and equality of the finite strict-excess supremum with \(\tau\)
remain open here.

## Reproduction

Use Python 3.10 or newer and a shell with `pipefail`. Run from the
`certificate` directory, including one extracted from the archive.

~~~sh
set -o pipefail
sha256sum -c SHA256SUMS
python3 -IBS replay.py | cmp - receipt.json
~~~

The package includes byte-identical copies of the landed row, score,
tag and arithmetic sources. The replay calls the row, score and
automaton operators and selects a finer grid for the interval class.
Its new code proves the matched contrast and the inverse-inlet and
slope bounds. Native lifting, fixed-strength tail realization, the
weighted transport constants, curvature, fixed-depth steering and
the crossing are inherited premises. The bundled sources preserve
their original wording and provenance links.
