# Three tagged Pell suffix pairs at the tail crossing

Let \(\eta_T\) be the full accepted fixed-strength depth-tail crossing and
\(\sigma\) the supremum of strengths admitting a finite rooted word with strict
squared-score excess. Under the hypotheses below,
\[
0\le \sigma-\eta_T<6.208\times10^{-57}.
\]
The signed round of comparisons leaves three length-49 mirror pairs. The
native ratio screen excludes depths 50–53 in those pairs.

## Hypotheses

- Use the definite-sheet seed \(ww^{\mathsf T}/10\) for \(w=(2,1,1,-2)\), all 64
  native J.5 addresses, one external retention \(c=1-\eta\) throughout each
  chronological word, pinching followed by trace-normalized squaring, and the
  fixed sheet-blind \(ZZ+ZX+XZ-XX\) readout. The native inlet is
  \((R,s,t,h)=(3/4,0,0,0)\). The DFA starts at 0 and accepts 0, 2, 4 and 10.
  The eligible arm is realized, other absolute scores are at most 2, and
  the empty word ties \(T=196/25\). At terminal ratio \(R\),
  \(H=4(1+R)^2(1-s^2)/((1+R^2)(1+t)^2)\). Write \(x=\log R\),
  \(f=\log H\), and \(e=\eta/(2-\eta)\).
  [Native language and recurrence](../ch39-folded-pell-native-language.md)
- Use the invariant box \(|s|\le1/4,\ 0\le t\le137/10000,\ |h|\le137/10000\)
  and differentiated matched charts with unique matching at every positive
  terminal \(R\) for each transverse inlet. Use matched derivative convergence,
  global caps \(|d(s,t,h)/dx|\le(0.146,0.006,0.001)\), optimizer window
  \((801/800,100193/100000)\), and log curvature
  \(-3/4\le f_{xx}\le-3/10\) on \(R\in[3/4,4/3]\).
  Row exchange \(1\leftrightarrow2\) preserves \(R,s^2,t,H\) and reverses \(h\).
  [Fixed retention](../ch39-folded-pell-fixed-retention.md) ·
  [Curvature](../ch39-folded-pell-profile-curvature.md)
- Use all-tag fixed-strength realization and finite approximation, strict
  tail excess cofinal below \(\eta_T\), and full accepted tail maximum \(T\)
  at \(\eta_T\). Use the exact bracket \([a,b]\) below within the analytic band
  \([46767/250000,3743/20000]\) in \(\eta\).
  [All-tag closure](../ch39-folded-pell-all-tags-closure.md) ·
  [Tail crossing](../ch39-folded-pell-global-tail/README.md)
- Use the all-depth finite ceiling on \([B',1]\) with
  \(B'=0.187101096662163536144233935499481236628346385448\), the rooted
  depth 1–43 exclusions, and the signed reduction of the 33 length-38 pairs
  to the length-40 pair \(v\) at tag 10 and its mirror at tag 4. Use the
  depth 44–49 exclusion of its 29,484 native words and the complete scored
  seven-block cuts at their own tags. Use continuity and the total native
  derivative \(d\log H_w/de<-17/200\) on the rooted superlevel component
  in the band for eligible words of depth at least 20 containing a center.
  The two orientations of \(v\) contain centers. The derivative includes
  the moving terminal ratio. At \(\eta_T\), every strict excess satisfies
  \(|\log(R_w/R_{\rm trial})|<10^{-21}\). The replay computes the outward
  interval \(J\) by padding the inherited adjacent trial numerators over
  \(10^{80}\) by the factor \(1+2\times10^{-21}\).
  [Earlier signed reduction and localization](README.md) ·
  [Seven-block exclusions](../ch39-folded-pell-global-tail/README.md#three-to-six-consecutive-blocks-at-the-crossing)

~~~text
a = 0.1871010966621635361442339354994812366283408444686970436993084599703193
b = 0.187101096662163536144233935499481236628340844486726034276229843177192744057248
v = 2311322311322311322311322312312312132132
~~~

## Signed comparisons

Each period repeats indefinitely to the left of its ending. With \(q=\)
`223113132`\(v\), the checker verifies both tagged realizations of each profile.

| Profile | Period | Ending | Canonical loop tag | Canonical and mirror terminal tags |
| --- | --- | --- | --- | --- |
| \(A\) | `113223` | `323`(`113223`)⁶`12312312132132` | 14 | 10, 4 |
| \(B\) | `31` | \(q\) | 0 | 10, 4 |
| \(C\) | `31` | `13`\(q\) | 0 | 10, 4 |

For two profiles sharing a suffix, enclose their cut coordinates
\(u_X,u_Y\) in \(u=(s^2,t,h)\) using the invariant box at the older inlet.
At fixed terminal \(R\), the signed adjoint gives the suffix gradient
\(g_R\). Integrate it on the cut-state segment
\[
\log(H_Y/H_X)=\int_0^1
g_R((1-\lambda)u_X+\lambda u_Y)\cdot(u_Y-u_X)\,d\lambda .
\]
Enclosures that allow every older inlet also hold for the realized periodic
tails. The checker uses eight integration cells for the two comparator
gains on \([a,b]\times J\). The shared suffix lengths are 43 and 49.
At the exact anchor \(R_0=1.00155661247005355152590421080527037820301919654065\),
each slope lies strictly between \(-\tfrac3{10}(3.4\times10^{-42})\) and
zero. Curvature puts each optimizer within \(3.4\times10^{-42}\) of
\(\log R_0\). Its peak log score exceeds the anchor score by less than
\((3/8)(3.4\times10^{-42})^2\). Subtracting that loss from the signed
lower gains gives separately optimized strict gains of \(1.47\times10^{-53}\)
for \(B\) over \(A\) and \(6.2\times10^{-59}\) for \(C\) over \(B\).
At its actual native ratio, the root-0 length-51 ending of \(C\) has
\(7.8200<H_w<7.8201<T\) throughout \([a,b]\).

The predecessor tree covers all \(3^9\) nine-row prepends per orientation.
Comparing with \(A\) excludes 39 leaves and leaves 172 length-49 suffixes.
Subtracting the two same-ratio lower gains excludes 10 of the 172. Direct
signed comparisons with \(C\) exclude another 159. The remaining pairs are
the prepends `213113132`, `123113132`, and `223113132` to \(v\) at tag 10,
with row-exchanged suffixes at tag 4.

For such a word, let \(R_w\) be its native terminal ratio and \(G_w\) the
signed upper from its branch. With \(x_{*,C}\) the optimizer of \(C\),
\[
\log(H_w/T)\le G_w-[\log T-f_C(x_{*,C})]
                -\tfrac3{20}(\log R_w-x_{*,C})^2 .
\]
The peak deficit is nonnegative by admissibility. The largest branch
upper \(G\) is strictly below \(3.211\times10^{-58}\). A strict hit requires
\(\log(T/H_C(R_w))<G_w\) and \(|\log R_w-x_{*,C}|<4.627\times10^{-29}\).
The replay tests 9, 27, 81 and 243 root-0 words at depths 50 through 53.
Each misses the necessary ratio interval by more than \(0.00389\) in \(R\).

A strict hit above \(\eta_T\) transports back to a strict hit at \(\eta_T\)
by continuity and the native derivative on its superlevel component.
Integrating with \(de/d\eta\ge 2/(2-a)^2\) gives
\(\sigma-\eta_T\le G(2-a)^2/(2\cdot17/200)<6.208\times10^{-57}\).
Cofinal tail excess and finite approximation give \(\eta_T\le\sigma\).

## Open point

Within this certificate, check that every qualifying accepted root-0 word
of depth at least 54 in the three tagged pairs satisfies
\(H_w(\eta_T)\le196/25\) at its actual native ratio. Apply the necessary
ratio and comparator-deficit conditions and the complete seven-block cuts
at their own tags. A tie is allowed. By endpoint transport and continuity,
this test is equivalent to \(\sigma=\eta_T\) under the stated hypotheses.

## Exact replay

From the experiments repository root, run with Python 3.10+ and assertions
enabled. The replay shares the signed adjoint, chart, Pauli recurrence,
outward arithmetic and DFA helpers. The JSON records the comparison tree,
all signed rebases, both orientations, and the native ratio screens.

~~~sh
python3 -EB experiments/ch39-omega-research/replay/ch39-folded-pell-signed-endpoint/three_pair_gap.py
~~~

The earlier cutoff is available by running `check.py` separately in the same
directory. It replays the original full-bracket census and verifies the
original report hash.

The source is R527 seat 2 (attempt `6b1f48f9cd09a0107d879541`/1), reviewed
independently on a dyadic grid by R528 seat 1 (attempt
`6b1f4c2524c6f988e6fe3dfd`/1). The original raw R527 signed and native-ratio
ledgers have SHA-256 values
`803ca10fe9de84e4c2319d75b3fe31b6f0431e43621592723dc042cb2a742b37` and
`265acd84f70c47e669d0cc7cb0be6224de8f6a9f544947129bdadc760467d5a4`.
The R528 audit ledger has SHA-256
`7f8c597051c998201397adc7307779c61c7b9ba32b7823dc7b18ec48e2097a99`.
