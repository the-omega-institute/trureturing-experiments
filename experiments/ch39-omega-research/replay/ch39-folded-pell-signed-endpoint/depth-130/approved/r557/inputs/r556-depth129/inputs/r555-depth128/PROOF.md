# Book #8453 · Exact native depth 128

At the archived full accepted fixed-strength depth-tail crossing \(\tau\), every accepted native root-0 word of exactly 128 chronological rows has squared Bell score strictly below \(196/25\). The ratio certificate excludes every candidate for the inclusive condition \(H_w(\tau)\ge196/25\), including equality.

## Inherited closed-window implication

The native model uses the definite-sheet seed \(qq^{\mathsf T}/10\) with \(q=(2,1,1,-2)\), all 64 J.5 addresses, chronological pinching followed by trace-normalized squaring, and the fixed sheet-blind \(ZZ+ZX+XZ-XX\) readout. The chart starts at \((R,s,t,h)=(3/4,0,0,0)\). Each physical word uses one \(c=1-\eta\) for all 128 rows with \(\eta\) in the archived closed strength bracket. The eligible squared arm is \(4(1+R)^2(1-s^2)/((1+R^2)(1+t)^2)\), including the opposite sign. The remaining readout forms have absolute value at most 2. [R552 depth 126](inputs/r552/depth126/AUDIT.md) · [R552 depth 127](inputs/r552/depth127/PROOF.md)

The early guide cap and fixed-terminal-ratio strength inequality carry an inclusive hit at \(\tau\) to a strict hit at the earlier strength \(\alpha\) by a positive gain of at least \((2/5)(e(\tau)-e(\alpha))\), where \(e(\eta)=\eta/(2-\eta)\). The matched curvature bound and signed comparisons with admitted profiles of score at most \(196/25\) give a necessary closed terminal window. The signed exclusions use upper bounds uniform over the allowed cut states. Their suffix partition ends at length 74, so they apply to the 128-row word with its actual earlier history. Under the inclusive premise, the word must end in one of the 58 archived suffix pairs and have
\[
 R\in J^+ =
 [340812054696626934419691248504601621552,\,
   340812054696626934419691248567679116636]/2^{128}.
\]
The depth-128 ratio exclusion uses the common R552 frontier. Its analytic inputs are the closed crossing bracket, the inclusive localization and the native recurrence. [Localization](inputs/weak-hit-localization.md) · [Exact depth-126 receipt](inputs/r552/depth126/depth126-exact.json) · [Exact depth-127 receipt](inputs/r552/depth127/depth127-evidence.json)

## Native parity at the cut

Every DFA edge flips parity. At row 54, the reachable tags are \(0,4,5,6,7,8,14,15\). The checker evaluates both orientations of all 58 suffixes on all 16 tags. For each reachable cut tag the canonical 74-row ending sends it to rejecting tag 14, and the \(\mathtt{1}\leftrightarrow\mathtt{2}\) exchange sends it to accepting tag 4. The 58 distinct physical suffix cylinders give \(58\cdot3^{54}=3372684746176323462042629802\) accepted row-word joins before the ratio test. This census includes the 29 pairs with strictly negative signed uppers from R552. [Source DFA](inputs/depth124/reference-L/sources/ch39-folded-pell-native-language.py)

## Depth-128 ratio comparison

Set \(D=2^{128}\) and \(M=137/10000\). In the native chart \(t\in[0,M]\) and \(h\in[-M,M]\). Put \(c_{\min}=1-\eta_{\rm hi}\), \(c_{\max}=1-\eta_{\rm lo}\), \(e_-=e(\eta_{\rm lo})\) and \(e_+=e(\eta_{\rm hi})\). At row 3, the ratio multiplier is \(c\) and \(h'=th\). At a side of sign \(\sigma\), the multiplier is \((1+\sigma e h)/(1-e)\) and \(h'=\sigma\phi_e(t)\phi_e(\sigma h)\), where \(\phi_e(z)=(e+z)/(1+ez)\). Row 1 has sign \(+1\), and row 2 sign \(-1\). The side multiplier and \(\phi_e(z)\) increase in \(e\) and their respective arguments \(\sigma h\) and \(z\) over the relevant box. All products below enclose trajectories with one fixed retention through the entire word. [Native chart source](inputs/depth124/reference-L/sources/ch39-folded-pell-finite-excess.py)

With \(a=(1-e_-M)/(1-e_-)\) and \(b=(1+e_+M)/(1-e_+)\), the global bounds for a depth-128 word with \(k\) centers are \((3/4)c_{\min}^ka^{128-k}\) and \((3/4)c_{\max}^kb^{128-k}\). Both decrease with \(k\), so the respective \(k=42\) lower and \(k=44\) upper cover all other center counts apart from 43.

All 58 physical suffixes share the last 69 rows, with 23 centers.

~~~text
231132231132231132231132232311322311322311322311322311321321321231231
~~~

If \(k=43\), the first 59 rows have 20 centers and 39 sides. Start the common suffix with lower ratio \((3/4)c_{\min}^{20}a^{39}\) and \(h\in[-M,M]\). At each of the 69 rows, update the signed \(h\)-interval with the native recurrence and multiply the current ratio lower bound by the lower row gain, flooring on \(D\) after each step. All bounds in the table are outward numerators on \(D\). Positive gaps use the adjacent endpoint of the closed window.

| Total centers | Direction | Bound numerator | Gap numerator |
|---|---:|---:|---:|
| \(k\le42\) | Above | 440550502006802351592304050458940417536 | 99738447310175417172612801891261300900 |
| \(k=43\) | Above | 346950849283054572898050247637907591273 | 6138794586427638478358999070228474637 |
| \(k\ge44\) | Below | 297745387662218588235518402162248804562 | 43066667034408346184172846342352816990 |

All joins are strictly disjoint from \(J^+\). The binomial count gives 1895365818036340035873144832 joins above and 1477318928139983426169484970 below. A second calculation reconstructs the signed suffix partition from the archived ledgers and uses the R552 three-row context interval method on each full physical suffix. It gives the same counts for each suffix separately, across 81,432 prefix classes, with zero closed overlaps. [Primary stdout](depth128.stdout) · [Three-row stdout](trial.stdout)

## Original 124-row reference

The original reference \(L\) uses the rooted loop \(\mathtt{31}\) at tag 0 and a 124-row ending to tag 4. The original exact comparison replay reproduces its admitted same-ratio score gain over \(E\) in \([9629457639599,9629457639600]/10^{100}\). The reference existence argument uses a 424-row continuation with the 124-row ending and fixed-strength steering at all sufficiently large compatible even depths. That quantifier allows a sufficient depth depending on the strength and interval. The distinct archived finite depth-124 phase anchor reaches tag 4 with terminal ratio above \(J^+\). The depth-128 exclusion uses its own exact center-count bounds. [Reference proof](inputs/depth124/reference-L/proof.md) · [Reference stdout](reference124.stdout) · [Finite anchor receipt](inputs/depth124/landed-exact.json)

## Reproduction

From this directory run the portable primary certificate and the archived reference replay with Python 3.11 or newer.

~~~sh
set -o pipefail
env -i PATH=/usr/bin:/bin LC_ALL=C python3 -IBS verify_depth128.py | cmp - depth128.stdout
env -i PATH=/usr/bin:/bin LC_ALL=C python3 -IBS inputs/depth124/reference-L/replay.py | cmp - reference124.stdout
~~~

The optional three-row replay uses the original absolute archive paths. The paths and SHA-256 digests are in [trial-origin.json](inputs/trial-origin.json), with copies of the inputs under [trial-archive](inputs/trial-archive/). Each retained capture has its own stdout, stderr and numeric exit file. [Capture verification](verification.stdout)

~~~sh
set -o pipefail
env -i PATH=/usr/bin:/bin LC_ALL=C python3 -IBS trial_depth128.py | cmp - trial.stdout
~~~
