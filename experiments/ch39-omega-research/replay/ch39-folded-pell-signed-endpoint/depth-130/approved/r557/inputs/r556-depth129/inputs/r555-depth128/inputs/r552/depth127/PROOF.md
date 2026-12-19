# Book #8453 · Fixed-strength weak-hit screen at depth 127

At the full accepted fixed-strength depth-tail crossing \(\tau\), every accepted native root-0 word of chronological depth 127 has squared Bell score strictly below \(T=196/25\).

Use the definite-sheet seed \(qq^{\mathsf T}/10\) for \(q=(2,1,1,-2)\), all 64 native J.5 addresses, chronological pinching followed by trace-normalized squaring, and the fixed sheet-blind \(ZZ+ZX+XZ-XX\) readout. Use the same retention \(c=1-\eta\) at every row.

## Inclusive localization and native tag 10

The depth-independent inclusive localization used at depth 126 applies to any depth-127 weak hit \(H_w(\tau)\ge T\). It supplies the 58 canonical length-74 endings and their exchanges, and the outward closed terminal-ratio window
\[
J^+=[340812054696626934419691248504601621552,\ 
340812054696626934419691248567679116636]/2^{128}.
\]
The native DFA starts at tag 0 and flips parity at every row. At the row-53 split all eight odd tags are reachable. Each sends every canonical ending to tag 10, and every exchanged ending to tag 9. Thus the accepted weak-hit cover uses the canonical rows as written. The replay checks all 1,856 actions on the 16 inlet tags. The inherited arm reduction supplies the squared Bell arm
\[
H(R,u,t)=\frac{4(1+R)^2(1-u)}{(1+R^2)(1+t)^2},\qquad u=s^2.
\]
The opposite Bell arm has the same squared score. The remaining native readouts are bounded in absolute value by 2.

The three-row ratio screen starts from \(R=3/4\), uses the audited outward multipliers, and merges prefixes only within their center count and trailing three rows. The multiplicity for a prefix of length \(n\) with \(k\) centers and context \(v\) of length \(m\) is \(\binom{n-m}{k-\#_3v}2^{n-m-k+\#_3v}\). Every closed overlap at the 74-row split has 43 total centers. The replay checks both the direct and rebased comparison bounds against profile \(E\) and cuts a suffix when the smaller upper bound is strictly negative.

The inputs are the [depth-126 result](../../sshx-r551-sharp-consumers.8Lb8AlWv/native-run-root/6b1fac161b5baad663a4e811/attempt-1/result.json) and the [inclusive localization audit](../../sshx-r548-after-restart.6YwqxkxV/depth120-123-equality/AUDIT.md).

## A matched profile at the same strength and ratio

The profile \(P\) repeats \(\mathtt{32}\) on the left and has this 127-row ending.

~~~text
2232311322311322311322311322323113223113223113223113223113132231132231132231132231131322311322311322311322311322312312312132132
~~~

The root entry \(\mathtt{32}\) reaches tag 8, the period \(\mathtt{32}\) fixes tag 8, and the ending reaches accepting tag 10. Each finite suffix of this profile has an accepting reverse preimage in the rooted language. The fixed-strength all-tags closure theorem realizes the profile at every positive terminal ratio. Consequently \(H_P(\tau,R)\le T\).

The pure guide prepends 245 copies of \(\mathtt{32}\) to the ending and starts at \((r,0,0,0)\) with \(r\) variable. Over the entire closed strength bracket, the pure guide's two certified inlet endpoints give terminal ratios on opposite sides of \(J^+\). Continuity gives a matched guide at the actual terminal ratio of each hypothesized weak hit. The weighted transfer cost from the guide to \(P\) is \(5(5/8)^{n_s}(17/40)^{n_3}\), where \(n_s\) and \(n_3\) are the guide's side and center counts. The replay adds this cost outward to the matched score intervals.

For each suffix still under consideration, propagate \(J^+\) backward using the positive row multipliers, then propagate the invariant transverse box
\([0,1/16]\times[0,137/10000]\times[-137/10000,137/10000]\)
forward through the suffix. Intersect the enclosures at each cut and repeat for three rounds. Each backward division and forward intersection preserves every trajectory ending in \(J^+\) at the chosen fixed strength. Disjointness between the resulting inlet-ratio interval and every compatible prefix hull excludes the suffix.

Otherwise compare the candidate and guide along their shared terminal rows. At each shared row the two-point secant maps their exact state difference by
\[
\Delta R'=m\Delta R+a\Delta v,\qquad \Delta v'=b\Delta R+D\Delta v,\qquad v=(u,t,h).
\]
At the common terminal ratio start with \(p'=0\). Backward elimination writes \(\Delta R=p\Delta v\) using \(p=(p'D-a)/(m-p'b)\). Substituting this equality into each transverse map and pulling back the score secant gives an outward enclosure of \(H_w-H_P\) after transfer. A strictly negative upper contradicts \(H_w(\tau)\ge T\). At a branch that still overlaps, prepending each of \(\mathtt{1},\mathtt{2},\mathtt{3}\) partitions its remaining histories. At length 127 the root-state recurrence can test the actual word directly.

The recurrence, secant arithmetic and transfer theorem come from the [archived matched comparison](../../sshx-r547-rooted-bound-and-layer-cuts.V3UFkQuh/admitted-tail-after-2311/proof.md). Numerical search selected the comparison ending. The proof uses outward certificates and native DFA actions.

## Exact bounds and rooted control

The initial frontier has \(58\cdot3^{53}=1124228248725441154014209934\) accepted joins. The three-row screen leaves 1,566 overlapping classes and an upper bound of 125609517437690499553034240 joins, all with 43 centers. The comparison against \(E\) has 29 negative and 29 positive minimum upper bounds, with no zero upper. Its largest negative upper is \(-135800973864183049592/10^{105}\). A positive upper retains the class for the next screen.

The new suffix tree starts with the 29 retained roots. Its 191 nodes comprise 54 ternary splits, 124 strictly negative matched-score leaves, and 13 backward inlet-ratio exclusions. Its leaves partition \(29\cdot3^{53}=562114124362720577007104967\) rooted joins before the 43-center restriction. The deepest leaf has 102 rows. The largest negative upper for \(H_w-H_P\), including transfer, is
\[
-61736496790756490789709490170565743999655086/10^{160}.
\]
The smallest pivot lower bound rounded down to a multiple of \(10^{-12}\) is \(812898482373/10^{12}\). Each inlet-ratio exclusion has strictly positive separation from every prefix hull that passed the coarse terminal-ratio test.

Every branch closes before a singleton test is needed. As a control, the literal 127-row ending printed above belongs to the initial overlapping cover. Its tag path at rows \(0,53,127\) is \((0,10,10)\), and it has 43 centers. Starting at the actual root state and using the closed strength bracket, two interval implementations certify the following outward bounds on \(10^{35}\).

| Quantity | Lower numerator | Upper numerator |
|---|---:|---:|
| \(R_{127}\) | 98758888233412020002177058762362420 | 98758888233412020002177058762362421 |
| \(H_w-196/25\) | -39032014300252905461925304555832 | -39032014300252905461925304555831 |

The ratio is strictly below \(J^+\), and the squared Bell arm has strictly negative excess.

## Replay

~~~sh
set -o pipefail
env -i PATH=/usr/bin:/bin LC_ALL=C python3 -IBS replay_depth127.py | cmp - depth127-evidence.json
~~~

The receipt gives the exact interval numerators, signed bounds, suffix-tree partition, rooted control and archived input hashes. [Replay source](replay_depth127.py) · [Exact receipt](depth127-evidence.json)
