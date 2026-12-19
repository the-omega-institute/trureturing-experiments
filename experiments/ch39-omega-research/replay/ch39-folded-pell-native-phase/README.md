# Book #8453 native phase replay

The finite experiment reproduces the R536 and R538 depth-124 bound of **317,140,711** joins after the anchor. Its single-run test excludes **855** additional joins. The independently audited four-run exclusion removes a disjoint **278,761,920** joins. Together they give a conditional upper bound of **38,377,936** joins across **17** suffix pairs.

The independent [four-run proof](four-runs.md) excludes another
278,761,920 joins. The two prefix classes are disjoint, and their
combined conditional ceiling is **38,377,936**.

## Replay

Run from the experiments repository root with Python 3.10 or later.

~~~sh
python3 -EBS experiments/ch39-omega-research/replay/ch39-folded-pell-native-phase/replay.py > depth-124.json
sha256sum depth-124.json
~~~

The expected SHA-256 is `8ecaf15232d255f279f461099f61692ee103985b38c69ffe58ce6a0e16d8c74b`.
The replay loads the original interval, recurrence and DFA definitions
by their pinned SHA-256 values and reads the archived signed suffix data.
The [all-depth argument](asymptotic.md) states the phase identity and the compatible-parity steering result.

The matched optimizer excludes the `2322…` pair from depth 74 and localizes the `1322…` pair to two contexts from depth 88. The prepend induction reduces these to one necessary class from depth 91. With the same fixed seed, one retention per word and inherited closed physical-ratio window at the full accepted depth-tail crossing, matched dominance and rooted ratio tests exclude all remaining weak hits through depth 153, including equality. From depth 154, a weak hit must end in one of eight length-153 suffixes in even normalization. Odd words exchange rows 1 and 2. Finite attainment remains open. [Proof and replay](residual-optimizer/README.md#matched-dominance-through-depth-153)

The inherited matched cover then leaves two parity-correct length-257 endings.
The rooted replay covers depths 265–278 with the fixed Pell seed,
native root 0, sheet-blind Bell reader and one retention per word. All
31,381,053,048 words in the two cylinders at those depths stay strictly below the squared threshold across the
closed band and have terminal ratios outside both closed windows. At the
inherited full accepted fixed-strength depth-tail crossing under the matched
cover and localization hypotheses, a remaining nonempty weak hit needs depth
at least 279. [Rooted exclusions and incremental replay](residual-optimizer/README.md#rooted-boundary-through-depth-278)

## Finite scope

The ratio window is \(J=[R_0/(1+2r),R_0(1+2r)]\) with the exact \(R_0,r\) in the inputs. The experiment uses the native definite-sheet seed and positive-arm chart, a fixed strength over each word, and the physical DFA start tag 0. The depth-124 candidate bound assumes the R528/R529 cover of the possible strict Bell excesses at the crossing by 58 canonical length-74 suffixes and their mirrors. It uses the R529 signed pair exclusions and outward necessary inlet cuts as supplied certificates. The replay checks that the exact terminal window is contained in the archived outward window and that all even-depth candidates in this cover use the mirrored suffix and terminal tag 4. The analytic proof of the phase rule and the eventual compatible-depth construction is in a separate note. [Proof](asymptotic.md)

The phase test runs all 242 word and strength combinations through depth 4 at the two exact bracket endpoints. It checks the ratio identity, reflection, and the sign of each phase correction, with both sign relations represented at gaps of lengths 0, 1 and 2. The rational selector uses closed comparisons \(J_-q^K\le (3/4)g^dF\le J_+q^K\). It also tests constructed windows with the exact trajectory ratio at either endpoint and windows whose unique selected integer differs from the actual center count.

At depth 124, the uniform per-side bounds force \(K=42\) for a ratio hit. For each of the 29 pairs admitted by the signed cut, write \(k\) for the required center count in its length-50 prefix, \(m=50-k\), \(z\) for the number of zero internal gaps, and \(u\) for the number of those gaps with equal neighboring sides. The class size for \(m\ge1\) is
\[
2\binom{m-1}{z}\binom{k+1}{m-z}\binom zu\,2^{m-1-z}.
\]
The first choices select the zero gaps and place the centers into the positive gaps and two end gaps. The remaining choices select the first side sign, the equal neighboring sides at zero gaps, and the sign relation at positive gaps. The replay checks this formula against enumeration of all 3,280 words through depth 7, including the empty word and the one all-center word per depth. It keeps every class whose closed signed ratio interval overlaps the necessary cut. The historical screen keeps 317,140,712 joins across 24 pairs out of 2,389,419,341,829,465,555,599,360 joins at \(K=42\) after the signed cut. Direct evaluation of the archived anchor gives a terminal ratio in \((1.0019141141025814,1.0019141141025815)\) on the full bracket, safely above \(J\).

## Original bounded extension

The tested class in each surviving pair has \(z=u=m-1\), so its physical prefixes are exactly \(3^a i^m3^{k-a}\) with \(0\le a\le k\) and \(i\in\{1,2\}\). The replay covers all 856 joins in this family using 140 distinct prefixes and all 24 surviving mirrored suffixes. Over the entire closed strength bracket, 480 prefixes are disjoint from their necessary cut, including the anchor. For the other 376 joins the terminal ratio is disjoint from \(J\). All seven pairs whose only live class was of this form are now excluded under the same finite hypotheses.

## Disjointness at depth 124

Every join has a unique length-50 physical prefix and length-74 physical suffix. The four-run exclusion uses a single mirrored suffix. For the 18-center, 32-side prefixes of that suffix, the 38 one-run exclusions have \((z,u)=(31,31)\). The four-run exclusion has three positive internal gaps and all 28 zero gaps join equal neighboring sides, giving \((z,u)=(28,28)\). Thus the exclusions are disjoint at the shared suffix, and the physical suffix distinguishes every other one-run exclusion. The R5322 anchor appears once in the 856 one-run tests, with a different suffix from the four-run cut, so the post-anchor deduction is \(855+278{,}761{,}920\). The shared suffix retains **4,263,182** joins. [Shared replay](#replay).

The four-run audit covers every allocation of centers and side signs in its class by bounding all 4,495 compositions of the 32 sides. Its largest inlet upper bound is \(0.611381172849287206642522144656\), below the necessary inlet lower bound \(0.61152651699785619069387386722834859\). [Four-run proof](four-runs.md).


The combined bound applies at depth 124 on the archived closed strength bracket and assumes the archived depth-tail crossing at \(196/25\) together with the R528/R529 coverage and necessary cuts. The remaining joins may include ratio-window hits. Strict Bell excess at the crossing remains open.

## Finite laboratory witnesses near full retention

Five fixed-retention native words have signed Bell score above 14/5. The
portable replay checks the finite words and their outward score enclosures.
[Witnesses and replay](left-limit-finite-family/README.md)

## Fractional phase near full retention

The least scaled length at the optimal quadratic coefficient depends on the
limiting fractional phase. The [native witness replay](phase-envelope/README.md)
checks both parity choices and the finite histories used in the phase analysis.

## Seventh-order deficit near full retention

For the fixed Pell seed, fixed laboratory reader, native gates and shared
retention, the infimum of the deficit over all finite words has seventh-order
coefficient 8147/32768. The exact checkers reproduce the local series and the
finite native block identities. The proof gives the uniform lower estimate
and finite witness for every sufficiently small positive strength.
[Proof and replay](seventh-order/README.md)

## Eighth-order deficit near full retention

For the same fixed Pell laboratory and shared retention, the signed and
absolute infima have eighth-order coefficient 1436639/4194304. The lower
bound holds at all depths. The positive-reader construction uses finite
words of length O(1/η) for every sufficiently small η > 0.
[Derivation and replay](eighth-order/README.md)

## Ninth-order deficit near full retention

With the same seed, reader, alphabet and shared retention, the signed and
absolute infima are \(P_8(\eta)+(19062249/33554432)\eta^9+O(\eta^{10})\).
Every finite word exceeds the exact eighth-order budget for sufficiently small
positive \(\eta\). A positive-reader word of length \(O(\eta^{-1})\) gives the
matching estimate uniformly in fractional phase.
[Derivation, replay and review receipts](ninth-order/README.md)

## Exact finite Pell threshold

The projective recurrence gives a nonzero integer polynomial for each
nonempty word's equality at squared score 196/25. The replay verifies four
prime restrictions on any root's minimal polynomial.
[Derivation and exact replay](projective-threshold/README.md)

## Tenth-order deficit near full retention

For \(\eta=1-c\) the signed and absolute infima are
\(P_9(\eta)+(131665715/134217728)\eta^{10}+O(\eta^{11})\).
Every finite word exceeds the exact ninth-order budget for sufficiently small
positive \(\eta\). Positive-reader witnesses of length \(O(\eta^{-1})\) give
the matching estimate uniformly across fractional phase and count switches.
[Proof, independent reviews and replay](tenth-order/README.md)

## Eleventh-order deficit near full retention

Under the same laboratory assumptions the signed and absolute infima are
\(P_{10}(\eta)+(908470699/536870912)\eta^{11}+O(\eta^{12})\).
For sufficiently small positive \(\eta\), every finite word exceeds the exact
tenth-order budget. Positive-reader words of length \(O(\eta^{-1})\) give the
matching upper estimate uniformly across phase and count switches. The global
crossing remains open.
[Proof, independent reviews and replay](eleventh-order/README.md)

## Twelfth-order deficit near full retention

The signed and absolute finite-word infima have degree-twelve coefficient
50102424777/17179869184 with remainder \(O(\eta^{13})\). Two groups of
fine blocks tune the positive-reader witness to phase accuracy
\(O(\eta^{20/3})\). The witness has length \(O(\eta^{-1})\) for every
sufficiently small positive \(\eta\).
[Proofs, independent audits and replay](twelfth-order/README.md)

## Thirteenth-order deficit near full retention

The signed and absolute finite-word infima extend to
\(P_{12}(\eta)+(173804898101/34359738368)\eta^{13}+O(\eta^{40/3})\).
The lower estimate is uniform over all finite words, and the R597 upper
review verifies the positive-reader construction at every sufficiently
small positive defect, including count switches and phase resets.
The fixed-strength global crossing and finite attainment remain open.
[Proof, both R597 reviews and replay](thirteenth-order/README.md)

## Fourteenth-order deficit near full retention

In the same fixed Pell model both finite-word loss infima extend to
\(P_{13}(\eta)+(4882184322501/549755813888)\eta^{14}+O(\eta^{57/4})\).
The R598 lower review covers every finite word with a uniform
\(O(\eta^{15})\) lower error. The R598 upper review verifies the
positive finite witness using the inherited compact-box estimates and
initial bracket. The fixed-retention global crossing and finite
attainment remain open.
[Both reviews and exact replay](fourteenth-order/README.md)

## Fifteenth-order deficit near full retention

Both finite-word loss infima extend to
\(P_{14}(\eta)+(1085256269027/68719476736)\eta^{15}+O(\eta^{241/16})\).
The R600 lower review gives a uniform \(O(\eta^{16})\) lower error.
The R600 upper review gives a positive-reader word of length
\(O(\eta^{-1})\) at each sufficiently small positive real \(\eta\),
including exact switches, with phase error \(O(\eta^{241/32})\).
[Both reviews, exact native attachment and replay](fifteenth-order/README.md)

## Sixteenth-order deficit near full retention

Both finite-word loss infima extend to
\(P_{15}(\eta)+(3989643753390221/140737488355328)\eta^{16}+O(\eta^{17})\).
The R602 reviews establish a uniform all-word lower bound and a
positive-reader word of length \(O(\eta^{-1})\) for every sufficiently small
positive real \(\eta\), with phase error \(O(\eta^9)\).
[Both reviews, exact native attachment and replay](sixteenth-order/README.md)

## Seventeenth-order deficit near full retention

Both finite-word loss infima extend to
\(P_{16}(\eta)+(28779052168727927/562949953421312)\eta^{17}+O(\eta^{18})\).
The R603 all-word lower bound and independently approved native upper
construction apply in the fixed Pell model at sufficiently small positive
real defect. The upper words have length \(O(\eta^{-1})\) with a phase
miss of \(O(\eta^9)\) across the count and reserve switches.
[Lower and upper proofs, native attachment and replay](seventeenth-order/README.md)

## Eighteenth-order deficit near full retention

For both losses, the finite-word infimum is
\(P_{17}(\eta)+(415450938806449365/4503599627370496)\eta^{18}+O(\eta^{19})\).
R605 verifies the uniform lower estimate and the resized native interior
bank. The upper words have positive readout, length \(O(\eta^{-1})\),
and one-sided phase miss \(O(\eta^{19/2})\) at sufficiently small real defect.
[Lower and upper proofs, native attachments and replay](eighteenth-order/README.md)

## Nineteenth-order deficit near full retention

For both losses the finite-word infimum is
\(P_{18}(\eta)+(748194148681583201/4503599627370496)\eta^{19}+O(\eta^{20})\).
R607 independently verifies the all-word lower bound and twelve native
attachments. Disjoint banks of decreasing size give positive-reader words
of length \(O(\eta^{-1})\) with one-sided phase miss \(O(\eta^{10})\).
[Lower and upper proofs, refined phase banks and replay](nineteenth-order/README.md)

## Twentieth-order deficit near full retention

For the fixed Pell laboratory, both finite-word loss infima equal
$P_{19}(\eta)+(42991309999525928349/144115188075855872)\eta^{20}+O(\eta^{21})$.
A word-uniform lower estimate and a matching addressed word with phase error
$O(\eta^{11})$ give the expansion. The matching words have length
$O(\eta^{-1})$ for all sufficiently small positive $\eta$.

[Exact lower and upper certificates and replay](twentieth-order/README.md)

## Twenty-first-order deficit near full retention

Both finite-word loss infima in the fixed Pell laboratory equal
$P_{20}(\eta)+(616176452095844629867/1152921504606846976)\eta^{21}+O(\eta^{22})$.
Independent checks reproduce the lower estimate and an addressed finite word
of length $O(\eta^{-1})$ with phase error $O(\eta^{11})$.

[Exact certificates and replay](twenty-first-order/README.md)

## Twenty-second-order deficit near full retention

The two finite-word Pell loss infima equal
$P_{21}(\eta)+(4414406098033311665169/4611686018427387904)\eta^{22}+O(\eta^{23})$.
An exact addressed construction matches the word-uniform lower bound with
phase error $O(\eta^{12})$.

[Exact lower and upper certificates and replay](twenty-second-order/README.md)

## Twenty-third-order deficit near full retention

Both normalized loss infima have coefficient
15846115126991367625575/9223372036854775808 at degree 23. The
lower bound is uniform over finite word lengths. The positive-score
construction uses length below 31/η.
[Exact coefficient and replay](twenty-third-order/README.md)

## Twenty-fourth-order deficit near full retention

Both normalized loss infima have coefficient
3653751445089615902873721/1180591620717411303424 at degree 24.
The lower proof is uniform over finite word lengths. A positive-score
native construction uses the seventh bank and length below 31/η.
[Exact coefficient and replay](twenty-fourth-order/README.md)

## Twenty-fifth-order deficit near full retention

Both normalized loss infima have coefficient
6602135370126709463648755/1180591620717411303424 at degree 25.
A finite native word with positive score gives a matching upper bound
at every sufficiently small positive defect.
[Exact coefficient and replay](twenty-fifth-order/README.md)

## Twenty-sixth-order deficit near full retention

Both loss infima have coefficient 381729128261329194155258345/2^75 at
degree 26. The eighth bank reaches a phase error of order 14 in a positive
native family of length below 31/η.
[Exact coefficient and replay](twenty-sixth-order/README.md)

## Twenty-seventh-order deficit near full retention

Both loss infima have coefficient 1373174357077153206768748539/2^76 at
degree 27. The positive native witness has length below 31/η and one-sided
terminal phase error of order 14.
[Exact coefficient and replay](twenty-seventh-order/README.md)

## Twenty-eighth-order deficit near full retention

Both loss infima have coefficient 78465481079418551915457511657/2^81 at
degree 28. The ninth bank reaches a one-sided terminal phase error of
order 15 in a positive native family of length below 31/η.
[Exact coefficient and replay](twenty-eighth-order/README.md)

## Twenty-ninth-order deficit near full retention

Both loss infima have coefficient 558404099176442216236121586477/2^83 at
degree 29. The positive length-bounded construction uses the ninth
phase bank. [Exact coefficient and replay](twenty-ninth-order/README.md)

The degree-30 calculation recenters the degree-15 term of the phase target. Both exact replays give the same 31 loss coefficients and preserve the degree-29 prefix. [Exact coefficient and replay](thirtieth-order/README.md)

In degree 31 both exact computations agree on the 32 coefficients and the native construction attains the matching remainder. [Exact coefficient and replay](thirty-first-order/README.md)

For \(0\le\eta\le2^{-30}\), the R642 all-word loss envelope retains a
clipped quadratic penalty in the terminal phase for either loss convention.
At \(\eta=2^{-30}\), it gives an exact physical-window minimum of
6,940,592,359 native steps with 2,107,599,938 centers about either C38 or C39
for every closed budget in \([2^{-56}\eta^4,2^{-11}\eta^4]\). At that length
a positive-reader word with the winning suffixes lies in the necessary
phase band and still exceeds both windows at the upper budget.
The global fixed-retention crossing remains open.
[Proof, independent replay and counterexample](shortest-duration/README.md)

R644–R646 extend the common closed budget range to \([3443\cdot2^{-200},56367047507451\,\eta^4/10^{16}]\). The exact duration window is \([b_n,b_{<n})\), with strict enclosures for both endpoint values. [Precise bounds and replay](shortest-duration/precise-duration/README.md)

The common-retention loss has a matching positive witness and all-word bound [through degree 54](degree54/README.md) and [through degree 55](degree55/README.md). Those packets use the same pinned native model and record every rational coefficient.

The [degree-56 packet](degree56/README.md) replays the new positive witness and the all-word bound using the degree-54 and degree-55 inputs above.
