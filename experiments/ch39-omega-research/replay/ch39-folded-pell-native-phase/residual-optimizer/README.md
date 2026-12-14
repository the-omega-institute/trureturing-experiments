# Matched Pell optimizer and finite exclusions at the fixed-strength crossing

For Book #8453, fix the definite-sheet Pell seed \((2,1,1,-2)\) with chart \((R,s^2,t,h)=(3/4,0,0,0)\), the native root tag 0, one retention over the whole word, and the sheet-blind Bell readout \(ZZ+ZX+XZ-XX\). At the full accepted depth-tail crossing \(\tau\), a weak hit requires squared score \(H_w(\tau)\ge196/25\), including equality. The replay uses the exact closed strength bracket and the inherited inclusive localization and tail admission. [Optimizer proof](archive/sshx-r562-structural-and-delivery.AOheYuGZ/residual-tail-optimizer-derivative/proof.md) · [Prerequisite proof](archive/sshx-r561-freeze-and-structure.9wk3sANQ/two-residual-suffix-pairs/proof.md)

The `2322…` suffix pair is excluded at every depth \(d\ge74\). The `1322…` pair is excluded at depths 74–87. At \(d\ge88\), any remaining weak hit needs one of two contexts immediately before its literal length-74 suffix.

| Physical depth | Terminal tag | Suffix starts with | Necessary preceding contexts |
| --- | ---: | --- | --- |
| Even | 4 | `1322` | `1132231132231`, `2132231132231` |
| Odd | 10 | `2311` | `2231132231132`, `1231132231132` |

A remaining hit must satisfy \(|\log R_w-\log R_*|<2.1\times10^{-50}\) about either admitted optimizer. The receipt gives both literal suffixes and the exact outward closed ratio window for the phase test. The optimized bounds include the gain from varying the terminal ratio. The rooted score is evaluated at the word's actual terminal ratio. [Optimizer receipt](archive/sshx-r562-structural-and-delivery.AOheYuGZ/residual-tail-optimizer-derivative/optimizer-receipt.json) · [Independent optimizer audit](archive/sshx-r564-optimizer-and-scope.mNr5Pfpo/optimizer-two-context-audit/audit-receipt.json) · [Optimizer approval](archive/sshx-r564-optimizer-and-scope.mNr5Pfpo/native-run-root/6b1fdee5c66b32fe7f5b2302/attempt-1/result.json)

## All-depth prepend reduction

At the same crossing, every nonempty prepend of the even-normalized context `2132231132231` is excluded. Any remaining finite weak hit has depth at least 91, or at least 92 in the even orientation. Its chronological ending must be `231132231132231` followed by the pinned 74-row suffix beginning `1322`, with the inherited terminal-ratio conditions. At odd depth exchange rows 1 and 2 throughout the ending. Finite attainment in this class remains open. [Prepend proof](archive/sshx-r564-optimizer-and-scope.mNr5Pfpo/alternating-period-dominance/proof.md) · [Independent review](archive/sshx-r566-final-context-and-proof.QdsaAD8b/prepend-visit-induction-audit/audit.md)

The automaton tracks the native cut tags by reverse preimages and has 88 reachable states and 264 labelled transitions across the two contexts and orientations. After entry into any of the 18 signed suffix cylinders, further prepends leave that suffix fixed and supply an inlet in the same invariant box. This extends the signed comparisons to every visit. The six new short rooted stops are outside the inherited closed terminal-ratio window. Over that window the admitted period-`31` profile with three `132231` blocks before the 74-row suffix improves the profile with two blocks by more than \(4\times10^{-103}\) in squared score. The direct guide comparison gives outward endpoints `[50266, 50267]` in units of \(10^{-107}\). Fixed-strength native steering yields arbitrarily deep rooted histories in each orientation exceeding the original profile's maximum. [Prepend receipt](archive/sshx-r564-optimizer-and-scope.mNr5Pfpo/alternating-period-dominance/prepend-receipt.json) · [Independent audit receipt](archive/sshx-r566-final-context-and-proof.QdsaAD8b/prepend-visit-induction-audit/audit-receipt.json) · [Native proposal](archive/sshx-r564-optimizer-and-scope.mNr5Pfpo/native-run-root/6b1fdee5e3228be4e95d1cd8/attempt-1/result.json) · [Native approval](archive/sshx-r566-final-context-and-proof.QdsaAD8b/native-run-root/6b1fe2d78c0e645412a01e67/attempt-1/result.json)

## Period-four comparison and the depth-114 residual

Write \(S\) for the pinned length-74 suffix in the even orientation and \(U=\texttt{132231}\). Among the admitted left-infinite profiles \((31)^\infty U^k S\) for \(k\ge0\) and \(U^\infty S\), the profile with \(k=9\) is the strict pointwise maximum at equal strength and terminal ratio. The receipt gives the exact rational bounds under `range.eta` and `range.terminal_ratio`, both inclusive. The admitted period-four profile \(W\), with period `3231` and the ending specified in the receipt, exceeds that maximum. The even period fixes tag 0 and its ending reaches tag 4. For the odd orientation, connector `2` reaches tag 2, the exchanged period `3132` fixes tag 2, and the exchanged ending reaches tag 10. Native steering also supplies arbitrarily deep rooted witnesses in both orientations exceeding the period-`31` family. [Original proof](archive/sshx-r566-final-context-and-proof.QdsaAD8b/remaining-depth91-endpoint/proof.md) · [Comparison receipt](archive/sshx-r566-final-context-and-proof.QdsaAD8b/remaining-depth91-endpoint/comparison-receipt.json)

At the crossing, admission bounds the score of \(W\) by \(196/25\). The full-bracket matched comparison, including outward transfer error, bounds the score of every word ending in \(U^5S\) below that of \(W\) by more than \(1.85\times10^{-114}\). The same fixed-cut argument discards contexts with a strictly negative upper score difference at a prepend visit. Extra prepends preserve the invariant inlet box at the cut. The replay expands all three rows at each live visit and checks the rooted terminal ratio whenever the score bound leaves the branch live. Depth 90 initializes the induction. Across depths 91–112 the 129 comparisons give 86 permanent score discards and 43 rooted ratio exclusions. [Native proposal](archive/sshx-r566-final-context-and-proof.QdsaAD8b/native-run-root/6b1fe2d7d1b8a48c7de173f3/attempt-1/result.json)

The independent audit reruns the matched comparisons with exchanged rows and computes rooted ratios in both orientations using the projective coordinates of the Pell seed. It also checks all six depth-113 rooted stops obtained by prepending one row to the two surviving length-112 endings. Every checked stop lies strictly outside the inherited closed ratio window. The residual therefore excludes weak hits, including equality, through depth 113. From depth 114, any remaining finite weak hit must satisfy the inherited terminal-ratio condition and have one of the following contexts immediately before the literal suffix. Finite endpoint attainment in those contexts remains open. [Independent audit receipt](archive/sshx-r567-prepare-and-endpoint.SmtgFsMZ/remaining-depth91-audit/audit-receipt.json) · [Native approval](archive/sshx-r567-prepare-and-endpoint.SmtgFsMZ/native-run-root/6b1fe6aba86a394810ad4b4d/attempt-1/result.json)

| Physical depth | Terminal tag | Suffix starts with | Necessary preceding context |
| --- | ---: | --- | --- |
| Even | 4 | `1322` | `13223113223113132231132231132231132231` |
| Even | 4 | `1322` | `23223113223113132231132231132231132231` |
| Odd | 10 | `2311` | `23113223113223231132231132231132231132` |
| Odd | 10 | `2311` | `13113223113223231132231132231132231132` |

## Matched dominance through depth 153

At the same crossing, let \(A\) and \(B\) be the two even-normalized length-112 endings in the table, including \(S\). The condition on retention is that a single \(\eta\) in the original closed bracket applies to the entire history, with \(c=1-\eta\). At the crossing the full accepted fixed-strength depth-tail maximum of \(H\) is \(196/25\). The chart uses the physical ratio \(R=(a+b)/(2x)\) in Pauli coordinates \((x,a,b,z)\), with squared score
\[
H=\frac{4(1+R)^2(1-s^2)}{(1+R^2)(1+t)^2}.
\]
The inherited closed ratio window has denominator \(2^{128}\) and endpoint numerators \(340812054696626934419691248504601621552\) and \(340812054696626934419691248567679116636\). The independent replay recovers both outward endpoints from the tighter localization. The exact strength and retention brackets are under `closed_eta` and `closed_retention` in the independent receipt. The proof uses the inherited terminal matching, \(7/10\) transverse contraction at matched terminal ratio, and fixed-strength exact-tag steering and profile admission. [Terminal matching](../../ch39-folded-pell-fixed-retention.md#recurrence-and-terminal-matching) · [Exact-tag admission](../../ch39-folded-pell-all-tags-closure.md) · [Independent receipt](archive/sshx-r569-eight-suffixes-and-formal.V57uJ6Li/through153-and-eight-residual-audit/independent-receipt.json)

In both orientations the admitted profiles satisfy \(W<P_0<P_1<P_2<P_3<P_4<P_5\) pointwise in squared score at matched \((\eta,R)\) in the closed rectangle. At each visited suffix, a strict negative upper bound against the chosen admitted profile excludes the entire cylinder. Every older prepend retains the suffix and changes its inlet only within \(0\le s^2\le 1/16,\ 0\le t\le137/10000,\ |h|\le137/10000,\ R>0\). For a suffix retained by the score test, a rooted ratio disjoint from the closed window excludes the stop at that depth. Taking all three prepends of every retained suffix covers every longer continuation. The replay performs 239 comparisons over depths 112–153, discards 152 cylinders, and excludes all 87 tested rooted stops by strict ratio separation. The counts include two depth-112 entry checks. It compares its depth-113 tests to the earlier six-stop audit and discards all three one-row prepends of \(B\) permanently. It follows that no finite weak hit, including an equality at \(196/25\), remains through depth 153. [Original proof](archive/sshx-r567-prepare-and-endpoint.SmtgFsMZ/post112-context-dominance/proof.md) · [Independent review](archive/sshx-r569-eight-suffixes-and-formal.V57uJ6Li/through153-and-eight-residual-audit/REVIEW.md)

At depth \(d\ge154\), a finite weak hit must end in one of eight depth-153 suffixes. In even normalization, put \(X=\texttt{3113132231132231}\,A\) and \(V=\texttt{1322}\,X\). Each suffix is \(rU^3V\) with
\[
 r\in\{\texttt{131},\texttt{231},\texttt{113},\texttt{213},\texttt{313},\texttt{123},\texttt{223},\texttt{323}\}.
\]
The native root is 0. Use these suffixes at even depth with terminal tag 4, and exchange every 1 and 2 at odd depth with terminal tag 10. Each suffix reaches its required terminal tag from every parity-compatible cut tag. The cylinder \(\texttt{113}U^3V\) beats \(P_4\) by more than \(4.2\times10^{-174}\) at matched parameters even though its depth-153 rooted ratio lies in \([0.983798096166,0.983798096167]\), below the closed window. [Original receipt](archive/sshx-r567-prepare-and-endpoint.SmtgFsMZ/post112-context-dominance/dominance-receipt.json) · [Native independent approval](archive/sshx-r569-eight-suffixes-and-formal.V57uJ6Li/native-run-root/6b1febee51a4b6505e748455/attempt-1/result.json)

## Rooted exclusion through depth 260

Use the same seed, root tag, fixed retention, inclusive threshold and crossing as above. The comparison and rooted interval bounds use the full inherited rectangle, with the exact rational endpoints under `strength_eta_closed` and `terminal_ratio_J_plus_closed` in the independent receipt. Write \(F=U^3V\), \(B=\texttt{13223231}\), \(D=BU^3\), \(E_6=\texttt{13}F\) and \(E_7=BU^4E_6\). The admitted profile \(P_9=D^\infty E_7\) repeats \(D\) to the left. Its period fixes the cut tag after the connector `11` at even depth, and the reflected period fixes the cut tag after `112` at odd depth. The corresponding endings reach tags 4 and 10. The admitted-profile cap is \(196/25\) at \(\tau\).

Starting from the eight depth-153 suffixes, the replay covers depths 153–257 with 578 matched comparisons. Strict upper bounds below \(P_9\) discard 386 suffix cylinders at every older depth. The other 192 comparisons require rooted ratio exclusions and retain all three prepends for the next layer. Two length-257 endings survive the cover. The independent Pauli interval replay explicitly reflects odd physical words and encloses the terminal ratio for each of the 78 rooted prepends over the entire strength bracket. All 78 reach the required tag and have ratios strictly outside \(J^+\). [Independent review](archive/sshx-r572-gluing-and-publication.hMDcx8cA/d261-cut-independent/review.md) · [Original boundary receipt](archive/sshx-r572-gluing-and-publication.hMDcx8cA/d261-cut-independent/independent-boundary.json)

| Depth | Rooted stops | Strict lower bound on separation from \(J^+\) |
| --- | ---: | ---: |
| 258 | 6 | 0.07746788 |
| 259 | 18 | 0.12241840 |
| 260 | 54 | 0.020002625 |

Any finite weak hit at the crossing therefore has depth at least 261 and ends in \(\texttt{131}U^3D^2E_7\) or \(\texttt{231}U^3D^2E_7\) at even total depth. At odd total depth exchange rows 1 and 2 throughout the ending. Both even endings send all eight reachable odd-prefix tags to 4. Both reflected endings send all eight reachable even-prefix tags to 10. The cuts at 236, 210, 184, 152 and 0 rows before the terminal are linked chronologically by \(D,D,BU^4,E_6\) in the even normalization. Whether an arbitrary older prefix can realize a single physical orbit with a weak hit at the crossing remains open. [Native independent approval](archive/sshx-r572-gluing-and-publication.hMDcx8cA/native-run-root/6b1ff8262df566fa646ea15d/attempt-1/result.json)

## Rooted boundary through depth 264

At the same full accepted fixed-strength crossing \(\tau\), assume the inherited
matched-profile admission and cover, so that any remaining finite weak hit has
terminal ratio in the original closed \(J^+\) and ends in one of the two length-257
endings above. The closed strength bracket for \(\eta=\tau\) and \(J^+\) have the
exact rational endpoints in [depth-261-inputs.json](depth-261-inputs.json). Use
the definite-sheet Pell seed \((2,1,1,-2)\), chart \((3/4,0,0,0)\), native root
tag 0 and the same retention \(c=1-\eta\) for the entire chronological word.
Exchange rows 1 and 2 throughout the physical word at odd depth. The terminal
tags are 10 at odd depth and 4 at even depth.

| Depth | Rooted words | Below \(J^+\) | Above \(J^+\) |
| --- | ---: | ---: | ---: |
| 261 | 162 | 66 | 96 |
| 262 | 486 | 262 | 224 |
| 263 | 1,458 | 946 | 512 |
| 264 | 4,374 | 1,878 | 2,496 |

For each of these 6,480 words the outward terminal ratio interval is strictly
disjoint from \(J^+\) over the full closed strength bracket. The upper bound
for the squared Bell score is also strictly below \(196/25\) for every word.
This excludes nonempty weak hits, including equality, through depth 264 at
the stated crossing. A remaining hit must have depth at least 265 and still
satisfy the inherited ending and terminal-ratio conditions. Finite attainment
in that residual class remains open. The empty word attains the threshold.

R574 independently checked the R573 exclusions at depths 261–262. R575
independently reviewed the R574 exclusions at depths 263–264. The portable
replay recomputes every ratio with the inherited outward chart recurrence and
checks the native tag at both the suffix cut and the terminal state. It checks
each score bound directly. The digest for each group covers the rows in order
of normalized prefix, with the normalized and physical prefixes, prefix tag,
terminal tag, side of \(J^+\) and outward ratio endpoints in units of
\(10^{-50}\). At depths 263–264 it also checks the digest of the outward
squared-score bounds against the original chart receipt. The input file records
the original receipts and their SHA-256 digests.
[Original receipt pins and group checks](through-264-inputs.json)

## Rooted boundary through depth 272

Continue from the published through-264 candidate #3835. Use its definite-sheet
Pell seed `(2,1,1,-2)`, rooted chart `(3/4,0,0,0)`, native root tag 0 and the
sheet-blind Bell reader `ZZ + ZX + XZ - XX`. Use the three native rows
chronologically with pinching before trace-normalized squaring and a single
retention \(c=1-\eta\) for the word. The two even-normalized length-257 endings
remain \(\texttt{131}U^3D^2E_7\) and \(\texttt{231}U^3D^2E_7\). Exchange rows 1
and 2 for the odd physical endings. The native terminal tags are 10 at odd
depth and 4 at even depth.

| Depth | Rooted words | Below both windows | Above both windows |
| --- | ---: | ---: | ---: |
| 265 | 13,122 | 6,978 | 6,144 |
| 266 | 39,366 | 21,449 | 17,917 |
| 267 | 118,098 | 52,050 | 66,048 |
| 268 | 354,294 | 186,870 | 167,424 |
| 269 | 1,062,882 | 391,650 | 671,232 |
| 270 | 3,188,646 | 1,428,390 | 1,760,256 |
| 271 | 9,565,938 | 5,017,330 | 4,548,608 |
| 272 | 28,697,814 | 10,951,894 | 17,745,920 |

For each of the 43,040,160 words, the terminal ratio stays strictly outside
both the inherited closed \(J^+\) and the narrower R571 window throughout the
closed strength band. The squared Bell score stays strictly below \(196/25\),
including the extra branch in tags 4 and 10. The replay forms outward chart
hulls by prefix length and row-3 count, and propagates the exact counts by
native tag. When a hull is inconclusive at depths 266 and 269, the compiled
outward checker partitions the class into disjoint blocks by fixing the last
row of the free prefix. Its binary grid is \(2^{58}\). The depth-272 score check also uses
closed terminal-ratio bins and backward and forward shape enclosures over the
last 16 rows. Each certified class reports a lower gap bound to each window and
an upper squared-score bound on the stated report grid.

At the inherited full accepted fixed-strength depth-tail crossing \(\eta=\tau\),
assume \(\tau\) lies in that band, the accepted tail supremum there is
\(196/25\), and the inherited matched cover and tail localization force any
remaining finite weak hit into these two ending classes and \(J^+\). The
conditional minimum nonempty depth is then 273. Finite attainment from depth
273 and the global crossing questions remain open. The empty word attains the
absolute threshold \(14/5\).

The replay checks the archived through-264 output, the R571 window source and
all four pairs of original and independent receipts by SHA-256. It compares
scope, depth, ending, native tags and route counts by side of the windows. At
depths 271–272 it compares these counts in each row-3 class. Its outward bounds
come from the portable computation. [Receipt pins](through-272-inputs.json)

## Rooted boundary through depth 276

Continue from the frozen through-272 output with the same seed, root tag,
chart, reader, three chronological rows and shared retention. Both literal
endings have length 257. At odd depth, exchange rows 1 and 2 in each ending
and use terminal tag 10. At even depth, use the normalized endings and tag 4.

| Depth | Prefix length | Classes | Below both windows | Above both windows |
| --- | ---: | ---: | ---: | ---: |
| 273 | 16 | 34 | 39,005,826 | 47,087,616 |
| 274 | 17 | 36 | 134,908,806 | 123,371,520 |
| 275 | 18 | 38 | 303,342,226 | 471,498,752 |
| 276 | 19 | 40 | 1,062,102,966 | 1,262,419,968 |

For each of these 3,443,737,680 words the terminal ratio is strictly outside
both closed windows and every native realization has squared Bell score
strictly below \(196/25\) across the closed strength band. The replay forms
one hull per prefix length and row-3 count \(k\) by taking all three row
images of the preceding hulls. Induction encloses every fixed-strength
trajectory. There are exactly \(\binom{n}{k}2^{n-k}\) prefixes per class and
ending. The independent audits verify the accepting tags and signed reader
forms. The absolute reader maximum is bounded by the larger of
\(2x+a+b\) and \(x+z\).

Positivity and trace normalization give \((x+z)^2\le4\). The other squared
branch is \(4(1+R)^2(1-s^2)/((1+R^2)(1+t)^2)\). Its balance factor
has derivative \(8(1-R^2)/(1+R^2)^2\), so the ratio nearest 1 maximizes it.
The lower endpoints of \(s^2\) and \(t\) bound the remaining factor from
above. The two tight classes at depth 275 have \(k=6\). Each splits its
terminal ratio into 32 closed bins. Two backward-ratio and forward-shape
sweeps over the last 12 rows retain every trajectory ending in each bin.
The backward step divides by positive gains enclosed with the incoming
shape boxes. The forward step evaluates the outward chart using those
ratio boxes. The maximum score bound over the bins covers the class.

Suppose the full accepted fixed-strength depth-tail crossing lies in the
band and its tail supremum is \(196/25\). Under the inherited matched
cover and accepted-tail localization, every remaining nonempty finite weak
hit must use one of the parity-correct endings and land in \(J^+\).
The earliest remaining depth is 277 under those premises. Finite
attainment and the global crossing remain open. The empty word has
absolute score \(14/5\).

From the extracted download root, run the Python 3.10+ replay with
assertions enabled. It verifies the pinned checkpoint and both original
and independent receipt pairs and computes new outward bounds.
[Input pins](through-276-inputs.json)

```bash
env GIT_ALLOW_PROTOCOL= GIT_NO_LAZY_FETCH=1 python3 -IBS ch39-folded-pell-native-phase/residual-optimizer/replay.py --receipt through-276
```

## Rooted boundary through depth 278

The R582 through-276 checkpoint supplies the exact closed strength band,
both closed ratio windows and the two normalized 257-row endings. The
increment uses the same definite-sheet Pell seed `(2,1,1,-2)`, native root
tag 0, chart `(3/4,0,0,0)`, sheet-blind reader `ZZ + ZX + XZ - XX` and one
retention per word. Each chronological row pinches before trace-normalized
squaring. Depth 277 exchanges rows 1 and 2 in each ending and accepts at
tag 10. Depth 278 uses the normalized endings and accepts at tag 4.

| Depth | Ending heads | Classes | Below both windows | Above both windows | Gap to either window, lower bound | Squared score upper bound |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 277 | `232`, `132` | 42 | 3,630,839,586 | 3,342,729,216 | 0.048585809118585740 | 7.836993836336669865 |
| 278 | `131`, `231` | 44 | 8,352,343,398 | 12,568,363,008 | 0.022998998846374339 | 7.839557948760308631 |

The two endings are distinct. Their cylinders contain 27,894,275,208
chronological words in total. Every terminal ratio is strictly outside
both windows and every native realization has squared Bell score
strictly below \(196/25\) throughout the strength band. The table rounds
the replay bounds outward to 18 decimal places.

The replay takes the hull of the three row images at each prefix count of
row 3 and propagates each ending separately. At depth 278 the classes
with seven prefix rows labeled 3 use four closed terminal-ratio bins.
Two backward-ratio and forward-shape sweeps over the last 12 rows
enclose all trajectories in each bin, including at shared edges. The
pinned R581 certificate combines both endings for each prefix count.
The pinned R582 audit checks the separate endings with an independent
forward recurrence. The replay checks the literal endings, tags, route
counts and window sides. Both the audit and the replay give bounds at
least as tight as the R581 bounds in every class.
[Input pins](through-278-inputs.json)

Suppose the inherited full accepted fixed-strength depth-tail crossing
lies in the band and has value \(196/25\). Under the matched cover and
accepted-tail localization, a remaining nonempty finite weak hit must
use one of these endings and land in \(J^+\). With the earlier exclusions,
its earliest possible depth is 279. Finite attainment and the global
crossing remain open. The empty word has absolute score \(14/5\).

Run from the extracted download root with Python 3.10 or later and
assertions enabled.

```bash
env GIT_ALLOW_PROTOCOL= GIT_NO_LAZY_FETCH=1 python3 -IBS ch39-folded-pell-native-phase/residual-optimizer/replay.py --receipt through-278
```

## Rooted boundary through depth 280

The same fixed seed, reader, native root, chronological rows and shared
retention band give strict exclusions at depths 279 and 280. The two
257-row endings at each depth are disjoint. The replay counts every
prefix by row-3 count and native tag, then propagates its interval
through each physical ending using the existing finite-cut recurrence.
It evaluates the squared score and the two closed ratio windows with
outward bounds.

| Depth | Ending heads | Tag | Classes by ending and row-3 count | Below both windows | Above both windows | Gap to either window, lower bound | Squared score upper bound |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 279 | `232`, `132` | 10 | 46 | 28,867,293,234 | 33,894,825,984 | 0.136509627354400946 | 7.808945122733555252 |
| 280 | `131`, `231` | 4 | 48 | 97,778,651,286 | 90,507,706,368 | 0.035628698003993609 | 7.839595582711684613 |

The 251,048,476,872 covered words all have squared Bell score strictly
below \(196/25\) throughout the closed band. The R582 receipt groups
the two endings by row-3 count into 47 joint classes. The R583 audit
also tracks the last prefix row, yielding 132 and 138 subclasses at
depths 279 and 280 for the full band and each endpoint. The portable
calculation and the audit bounds meet the R582 bounds in every joint
class. [Exact input pins](through-280-inputs.json)

If the global crossing lies in the band and its full accepted
fixed-strength depth-tail supremum is \(196/25\), the inherited
matched cover and localization require a nonempty finite weak hit
to reach one of the phase-correct endings and land in \(J^+\).
The exclusions through depth 280 put any such hit at depth 281 or
later. The crossing and finite attainment remain open.

From the extracted download root, run with Python 3.10 or later and
assertions enabled.

```bash
python3 -IBS ch39-folded-pell-native-phase/residual-optimizer/replay.py --receipt through-280
```

## Rooted boundary through depth 282

The fixed seed is \(ww^{\mathsf T}/10\) for \(w=(2,1,1,-2)\), with native root
tag 0 and root chart \((3/4,0,0,0)\). Each row from `123` pinches, squares
and normalizes by the trace. Each chronological word uses one retention
\(c=1-\eta\) and the sheet-blind reader `ZZ + ZX + XZ - XX`. In the inherited
closed strength band, both phase-correct 257-row endings yield the
following strict exclusions. The score bounds are rounded up and the
lower bounds on the gaps to either closed ratio window are rounded down
at 18 decimal places.

| Depth | Physical ending heads | Terminal tag | Prefix row-3 classes | Covered words | Squared score upper bound | Gap to either window |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 281 | 232, 132 | 10 | 25 | 564,859,072,962 | 7.838809497097585845 | 0.031121281618628861 |
| 282 | 131, 231 | 4 | 26 | 1,694,577,218,886 | 7.807471737727841889 | 0.124743043665810014 |

The existing finite-cut recurrence propagates each count class and each
ending. At depth 281 with eight prefix rows equal to 3, it divides the
terminal ratio into four closed bins. In each bin, two backward ratio
and forward shape sweeps over the last twelve rows enclose the squared
score. All 2,259,436,291,848 covered words have squared score strictly
below \(196/25\). Counts through eight lie strictly above both windows.
Counts from nine onward lie strictly below both windows.

The portable replay checks the literal endings, both phase tags, prefix
tag counts and bounds against the pinned R583 certificate, and checks the
R584 audit counts and bounds in all 294 subclasses indexed by ending,
row-3 count and final prefix row. The original scripts are archived
byte for byte. The portable command uses their pinned receipts and the
through-280 checkpoint. [Exact input pins](through-282-inputs.json)

If the global crossing lies in the band and its full accepted
fixed-strength depth-tail supremum is \(196/25\), the inherited matched
cover and localization put any nonempty finite weak hit at depth 283 or
later. The global crossing and finite attainment remain open. The empty
word has absolute score \(14/5\) throughout the band.

From the extracted download root, run with Python 3.10 or later and
assertions enabled.

```bash
python3 -IBS ch39-folded-pell-native-phase/residual-optimizer/replay.py --receipt through-282
```

## Rooted boundary through depth 284

For the fixed definite-sheet seed `wwᵀ/10` with `w=(2,1,1,-2)`, reader
`ZZ + ZX + XZ - XX`, 64 native gates and chronological row alphabet
`123`, the two phase-correct 257-row endings give the following finite
exclusions throughout the inherited closed strength band. Each row
pinches, squares and normalizes by its positive trace. One retention
`c=1−eta` is shared through the whole word. The root has tag 0 and chart
`(3/4,0,0,0)`.

| Depth | Physical ending heads | Correct / opposite tag | Row-3 count classes | Above both windows | Below both windows | Squared score upper bound | Gap to either window, lower bound |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 283 | 232, 132 | 10 / 9 | 27 | 2,449,378,639,872 | 2,634,353,016,786 | 7.839134545531994496 | 0.022484721509744401 |
| 284 | 131, 231 | 4 / 14 | 28 | 8,986,299,990,016 | 6,264,894,979,958 | 7.839956002662602998 | 0.039297716760496367 |

The bounds round outward at 18 decimal places. The portable recurrence
recomputes both strict ratio exclusions and the squared score comparison
with `196/25` for all 20,334,926,626,632 words. At depth 283 both
endings with nine row-3 prefix steps need score refinement. Split the
terminal ratio into sixteen closed bins and perform two backward ratio
and forward shape sweeps over the last twelve rows. The replay checks the
word and native tag counts against the joint certificate and checks the
strict results and coverage of the independent 156 and 162 subclasses.
[Exact input pins](through-284-inputs.json)

If the global crossing lies in the closed band, its full accepted
fixed-strength depth-tail supremum is `196/25`, and the inherited
matched cover and accepted-tail localization apply, the accumulated
exclusions put any nonempty finite weak hit at depth 285 or deeper.
The global crossing, finite attainment and strict finite excess at the
crossing remain open. The empty word attains absolute score `14/5`
throughout the band.

From the root of the extracted replay ZIP, run with Python 3.10 or later
and assertions enabled.

```bash
python3 -IBS ch39-folded-pell-native-phase/residual-optimizer/replay.py --receipt through-284
```

## Replay

Use Python 3.10 or later with assertions enabled and Git with the blobs at the pinned commit `ee58c7288d659e0cab908bf3742f634d098b9837` available locally. Run in Bash from the experiments repository root.

```bash
set -o pipefail
package=experiments/ch39-omega-research/replay/ch39-folded-pell-native-phase/residual-optimizer
audit=archive/sshx-r569-eight-suffixes-and-formal.V57uJ6Li/through153-and-eight-residual-audit
python3 -IBS "$package/replay.py" --receipt through-153 | cmp - "$package/$audit/independent-receipt.json"
```

This recomputes the inherited frontier, prepend and depth-91 receipts and both through-153 receipts byte for byte. It checks the archived native results and joins the two proofs at the depth-113 boundary. The new proposal and independent replay stdout SHA-256 digests respectively are `d3e10795d840dd85c9547b39294d46b2c7b5613144586927b0c833da890c1c1a` and `b8bf795791a282a7269fc1488735d3f66313b93d166a86ae16eb72e05bdae9f0`. For an extracted package, use its residual-optimizer path and pass `--experiments-root` with the path to the local checkout or bare Git repository containing the pinned objects. [Input pins](inputs.json) · [Replay](replay.py)

```bash
set -o pipefail
package=experiments/ch39-omega-research/replay/ch39-folded-pell-native-phase/residual-optimizer
audit=archive/sshx-r572-gluing-and-publication.hMDcx8cA/d261-cut-independent
python3 -IBS "$package/replay.py" --receipt depth-261 | cmp - "$package/$audit/independent-boundary.json"
```

The `depth-261` route repeats the through-153 checks and recomputes every R569 cover layer against the SHA-256 of its key-sorted JSON. It checks the original R572 native approval, recomputes all 78 intervals and emits the R572 boundary receipt byte for byte. The boundary input contains the rooted checks from the R571 gluing receipt. The receipt hashes and their original paths are recorded in the archived review pins. [Boundary input](depth-261-inputs.json) · [Original review pins](archive/sshx-r572-gluing-and-publication.hMDcx8cA/d261-cut-independent/input-pins.json)

The `through-264` route verifies the original `depth-261` receipt before checking all four new depths and emitting the finite summary. The replay package can also be run from an extracted archive by passing `--experiments-root /path/to/experiments` to locate the pinned Git blobs.

```bash
python3 -IBS "$package/replay.py" --receipt through-264
```


Run the incremental route from a checkout or an extracted replay tree with
Python 3.10 or newer, assertions enabled, and a C++17 compiler named `c++` with
signed 128-bit integer support. The script compiles the refinement in a
temporary directory. From the replay root, use the command below. The incremental route uses the through-264 receipt as its
checkpoint. The earlier commands can replay that checkpoint with the pinned
Git objects and localization input.

```bash
python3 -IBS ch39-folded-pell-native-phase/residual-optimizer/replay.py --receipt through-272
```
