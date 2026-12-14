# Book #8453 strict endpoint at native depth 130

At the archived full accepted fixed-strength depth-tail crossing \(\tau\), every accepted native root-0 word of exactly 130 chronological rows has squared Bell score strictly below \(196/25\).

The model uses the definite-sheet seed \(qq^{\mathsf T}/10\) with \(q=(2,1,1,-2)\), all 64 native J.5 addresses, chronological pinching followed by trace-normalized squaring, and the fixed sheet-blind \(ZZ+ZX+XZ-XX\) readout. Each word uses one retention \(c=1-\eta\) throughout. The chart starts at \((R,u,t,h)=(3/4,0,0,0)\) with \(u=s^2\). The eligible squared arm is
\[
H(R,u,t)=\frac{4(1-u)(1+R)^2}{(1+R^2)(1+t)^2}.
\]
Its opposite sign has the same square. Every other absolute readout is at most 2.

## Inherited necessary ratio test

The inherited inclusive localization takes \(H_w(\tau)\ge196/25\), including a tie, to the 58 pairs of length-74 suffixes and the closed terminal window
\[
J^+=[340812054696626934419691248504601621552,\,
340812054696626934419691248567679116636]/2^{128}.
\]
The localization encloses arbitrary older histories. Its fixed-terminal-ratio strength comparison carries an inclusive hit at \(\tau\) to a strict earlier hit. The original closed rational strength bracket and the native chart invariance inequalities are exact inputs to the replay. [R556 proof](inputs/r556-depth129/PROOF.md) · [Inclusive localization](inputs/r556-depth129/inputs/r555-depth128/inputs/weak-hit-localization.md)

The 56-row prefixes from tag 0 reach the eight even tags. The replay checks 1,856 actions of both suffix orientations on all 16 tags. From each even cut tag the canonical suffix goes to rejecting tag 14 and its exchange goes to accepting tag 4. The cover therefore has \(58\cdot3^{56}=30354162715586911158383668218\) distinct rooted joins with physical endings in `231`.

The invariant box has \(u\in[0,1/16]\), \(t\in[0,M]\), \(|h|\le M\), where \(M=137/10000\). The ratio gains are \(c\) on a center and \((1+\sigma e h)/(1-e)\) on a side of sign \(\sigma\), with \(e=\eta/(2-\eta)\). The global center-count envelopes decrease with the center count. For at most 43 centers the lower ratio bound exceeds \(J^+\) by at least \(57960078027791023449767160568983503898/2^{128}\). For at least 45 centers the upper ratio bound falls below it by at least \(70539308166639143908171060381774526388/2^{128}\).

The inherited recurrence groups prefixes by center count and last three rows. For each row the preceding three rows enclose \(h\), using the invariant interval at the start of that context and the seed when the context is shorter. It propagates positive gains with outward rounding and merges only equivalent prefix keys. The grouped suffix calculation and direct row-by-row calculation agree on the counts for each suffix. The grouped replay at depth 129 agrees with the archived depth-129 output.

| Ratio enclosure versus \(J^+\) | Classes | Joins |
|---|---:|---:|
| Strictly above | 28,188 | 14807020246133477947975139328 |
| Strictly below | 54,810 | 12241030858486671812878396410 |
| Closed overlap | 1,566 | 3306111610966761397530132480 |

Every overlap has 44 centers. [Exact ratio receipt](captures/ratio130.stdout)

## Signed comparison on the overlap

The archived direct and rebased log comparisons with admitted profile \(E\), expressed in the physical exchange orientation, remove 29 length-74 cylinders. The maximum of their strictly negative upper numerators is \(-135800973864183049592\) on \(10^{105}\). This removes 1653055805483380698765066240 joins from the ratio-overlap ceiling. [Archived signed-input scope](inputs/r556-depth129/inputs/original-endpoint/PROOF.md)

For the remaining 29 suffixes, use the exchange of the R552 depth-127 comparison profile. The rooted entry `1` reaches tag 1, the period `31` fixes tag 1 and the exchanged ending reaches accepting tag 4. Each finite suffix of the profile has a reverse preimage from an accepting tag along an admitted rooted continuation. The archived fixed-strength all-tags closure theorem realizes this profile at every positive terminal ratio. Its squared score at \(\tau\) and a matched ratio is at most \(196/25\). The replay certifies that the two inlet endpoints of the 617-row guide strictly straddle all of \(J^+\) for the entire closed strength bracket. For a word with \(n_s\) sides and \(n_3\) centers the inherited matched transfer cost is \(5(5/8)^{n_s}(17/40)^{n_3}\). The signed bounds include this cost. The replay also evaluates the admitted profile \(L\) when needed by its comparison order. Every signed leaf closes using the mirrored depth-127 profile. [Depth-127 construction](inputs/r556-depth129/inputs/r555-depth128/inputs/r552/depth127/PROOF.md) · [All-tags closure](inputs/r556-depth129/inputs/r555-depth128/inputs/depth124/reference-L/sources/ch39-folded-pell-all-tags-closure.md) · [Matched transfer](inputs/r556-depth129/inputs/r555-depth128/inputs/depth124/reference-L/sources/weighted-transfer.md)

At each suffix, divide the terminal ratio interval backwards by positive row gain intervals, then propagate the invariant transverse box forward and intersect at every cut. Three passes retain all trajectories with terminal ratio in \(J^+\). A positive separation of the backward inlet from every prefix hull that passed the coarse ratio screen excludes the suffix. Otherwise the two-point secant on the common terminal rows maps differences in \((R,u,t,h)\) exactly. Starting with zero terminal ratio difference, backward elimination of each ratio difference through a strictly positive pivot gives the score difference at the cut. The outward upper for the physical score minus the admitted profile includes one transfer error. A strictly negative upper rules out an inclusive endpoint hit. At every split the three possible preceding rows partition the cylinder.

The exact tree has 323 nodes with 98 ternary splits, 216 signed leaves and 9 inlet-ratio leaves. Its deepest leaf has length 126. The largest signed upper is \(-156181323209435744/10^{160}\). The smallest pivot lower bound rounded down on \(10^{12}\) is \(812898482373/10^{12}\). The smallest inlet gap is at least \(211926761/10^{12}\). Every remaining cylinder is covered, leaving zero joins and excluding ties at \(\tau\). [Exact signed receipt](captures/signed130.stdout) · [Partition verification](captures/verification.stdout)

## Reproduction

Run `bash verify_captures.sh` from this directory with Python 3.11 or newer. It verifies the pinned archive, reproduces the original R556 depth-129 stdout and the depth-130 ratio stdout, and compares the integer-division variant of the signed verifier byte for byte with the original depth-130 signed stdout. The two signed verifiers use the same enclosure recurrence. The variant obtains the exact outward endpoints directly by integer division with positive denominators. The original signed calculation can also be replayed with `env -i PATH=/usr/bin:/bin LC_ALL=C python3 -IBS verify_signed130.py 130`. The retained files include the original stdout, stderr and numeric exits. [SHA-256 manifest](SHA256SUMS)
