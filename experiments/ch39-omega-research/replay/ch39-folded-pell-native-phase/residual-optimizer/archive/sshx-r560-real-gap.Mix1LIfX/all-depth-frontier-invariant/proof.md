# A necessary condition at every depth in the Pell suffix cover

Let \(\tau\) be the full accepted depth-tail crossing, and write \(T=196/25\). Use the fixed Pell seed, one strength throughout a word, and native root tag 0. Under the inherited inclusive suffix and ratio localization, **a rooted weak hit \(H_w(\tau)\ge T\) of depth \(d\ge74\) must pass both a signed score comparison and a ratio-product test**. The signed comparison excludes 56 of the 58 oriented suffix pairs at any depth in the cover. Two literal physical suffixes survive at even depth.

```text
13223231132231132231132231132232311322311322311322311322311321321321231231
23223231132231132231132231132232311322311322311322311322311321321321231231
```

At odd depth exchange 1 and 2 in the displayed strings. The accepting terminal tags are 4 at even depth and 10 at odd depth. The second suffix is also excluded when its two preceding rows are `33`.

## Inputs and exact quotient

The starting depth-124 receipt attests 3,258,586 below, 38 above and zero overlapping joins in the final disjoint census. The depth-126 receipt attests 78,300 class intervals and minimum terminal distance \(29096353062299160854745423032649403900/2^{128}\). The replay pins the original depth-124 census stdin and stdout, both landed receipts, the endpoint window, the suffix cover, the quotient source and the signed arithmetic by their exact byte hashes. It reads the source files in place. [Exact receipts, hashes and all interval bounds](frontier-receipt.json)

Use the archived closed strength bracket and the inclusive weak-hit reduction to the 58 canonical length-74 suffixes or their exchanges and to the common ratio window \(J^+\), with endpoints

\[
\frac{340812054696626934419691248504601621552}{2^{128}},\qquad
\frac{340812054696626934419691248567679116636}{2^{128}}.
\]

This is the outward window common to both depths. The 48 DFA edges exchange the classes \(\{0,4,5,6,7,8,14,15\}\) and \(\{1,2,3,9,10,11,12,13\}\). Every canonical suffix takes the even class to 14 and the odd class to 10. Its exchange takes the even class to 4 and the odd class to 9. These assertions are checked for all tags and all 58 pairs. Global row exchange preserves \(R,s^2,t,H\) and reverses \(h\), so the calculation for the even physical suffixes covers the odd physical suffixes as well.

## Signed comparison from a backward ratio cut

Let \(L\) be the admitted left-infinite tag-4 comparator from the depth-124 tie receipt. It has period `31` followed by the recorded ending. Its loop fixes tag 0 and its ending sends tag 0 to 4. The exchanged loop fixes tag 2, reached from root by row 2, and the exchanged ending sends tag 2 to 10. Exact-tag tail admission gives \(H_L(\tau,R)\le T\) at every positive \(R\) in the even orientation, with the same bound for the exchange. The finite pure guide \(V\) has 150 periods before the ending, with \(|H_V-H_L|\le E=5(5/8)^{232}(17/40)^{192}<5\cdot10^{-116}\) at matched ratio, by the inherited weighted transfer. Its archived inlet bracket verifies opposite sides of \(J^+\) throughout the closed strength bracket. The guide is evaluated at the same strength and terminal ratio as the candidate.

To bound an arbitrary longer word with terminal ratio in \(J^+\), start at that interval and divide backward by an outward row-gain interval. A center gain is \(c=1-\eta\). A side gain is \((1+\sigma e h)/(1-e)\), where \(e=\eta/(2-\eta)\), \(\sigma=+1\) for row 1, and \(\sigma=-1\) for row 2. Use the invariant \(|h|\le137/10000\) for the first pass. The resulting inlet interval and the entire invariant transverse box contain the inlet of every possible prefix, including the empty one. Ten forward and backward passes preserve every trajectory satisfying those premises. A restriction on preceding rows is handled by including those rows in the suffix before the first backward pass.

Write \(u=(s^2,t,h)\). For each shared terminal row, the two-point secant matrix sends the guide-to-candidate difference \((\Delta R,\Delta u)\) to the next difference, in block form \(\bigl(\begin{smallmatrix}m&a\\b&C\end{smallmatrix}\bigr)\). At the terminal cut \(\Delta R=0\). If the next cut has \(\Delta R'=p'\Delta u'\) and a score-factor difference \(q'\Delta u'\), the exact pullbacks are

\[
p=(p'C-a)/(m-p'b),\qquad q=q'C+(q'b)p.
\]

Outward arithmetic certifies every divisor at least \(812898482373/10^{12}\). The returned signed product is \(q\Delta u\) times the positive common ratio factor \(4(1+R)^2/(1+R^2)\), with \(E\) added outward. Each bound applies on the whole inherited strength bracket for any trajectory at a matched terminal ratio in \(J^+\). In units of \(10^{-100}\), the largest upper among the 56 excluded physical suffixes is \(-11715433558888857\). The upper for `33` immediately before the displayed `2322` suffix is \(-118634521016891\). The remaining upper numerators \(U_s\,10^{100}\) are \(1658067749344433\) for `1322` and \(1350352159680071\) for `2322`.

## Necessary ratio product on the remaining words

Let \(x_L=\log R_{*,L}(\tau)\) be the unique maximizing log ratio of the admitted comparator. The inherited curvature bound gives, for \(x_w=\log R_w\) in \(\log J^+\),

\[
\frac3{20}(x_w-x_L)^2\le\log(T/H_L(\tau,R_w))
\le\log(H_w(\tau)/H_L(\tau,R_w))
\]

at a weak hit. In particular, the required score advantage is at least \(T(1-\exp[-3(x_w-x_L)^2/20])\). Since the signed product bounds it by \(U_s\), the inequality \(\exp(y)\ge1+y\) gives

\[
(x_w-x_L)^2\le \frac{20U_s}{3(T-U_s)}.
\]

This implies strict log radii \(3.8\cdot10^{-43}\) and \(3.4\cdot10^{-43}\) for `1322` and `2322`, respectively. The exact replay also brackets the finite guide maximizer by propagating the derivative in \(\log R\) from the constant transverse inlet. At the endpoints the log-score derivative has opposite strict signs throughout the strength bracket. The guide maximum has score \(h>7\). The replay certifies that finite-guide curvature forces a drop greater than \(2E\) on either boundary of \(J^+\), so the tail profile also has its maximum inside \(J^+\). Transfer then bounds the log-score difference from that maximum to the guide optimizer by \(\log((h+E)/(h-E))<E\). Tail curvature puts the two maximizing log ratios within \(10^{-57}\). The receipt gives both outward rational ratio windows with denominator \(10^{100}\), using \(\exp(\delta)\le1/(1-\delta)\).

To apply either refined closed window \([J'_{s,-},J'_{s,+}]\), let \(K\) be the actual center count, \(g=1/(1-e)\), \(q_0=g/c\), and \(F_w=\prod_{\text{side rows }i}(1+\sigma_i e h_{i-1})\), with the native chronological \(h\). A center multiplies \(R\) by \(c\) and propagates \(h\) to \(th\). Since the seed has \(R=3/4\), the necessary condition is the exact product inequality

\[
J'_{s,-} q_0^K\le(3/4)g^d F_w\le J'_{s,+} q_0^K.
\]

Here the successive side factors have the signs of their actual side relations across center gaps, as in the landed phase formula. The ratio endpoints are rational and the product comparisons at rational strengths are closed, including equality.

The inherited steering lemma gives rooted words in \(J^+\) with any one of the excluded suffixes at every sufficiently large compatible depth, at each fixed strength in the bracket. Thus the signed bound excludes an infinite family even among words that reach the original ratio window. This proof fragment leaves the two surviving signed budgets positive and does not settle whether a native word can satisfy either refined ratio window together with the required score advantage. It uses the inherited inclusive localization, exact-tag tail admission, weighted transfer and curvature. [Replay](frontier.py) · [Exact interval receipt](frontier-receipt.json)
