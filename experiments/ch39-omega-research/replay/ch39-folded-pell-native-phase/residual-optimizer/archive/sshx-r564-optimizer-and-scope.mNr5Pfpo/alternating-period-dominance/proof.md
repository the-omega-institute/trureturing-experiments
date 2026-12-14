# Prepend comparison at the fixed Pell crossing

At the full accepted depth-tail crossing, every nonempty prepend of the R562 context `2132231132231` is excluded. For `1132231132231`, every remaining weak hit has depth at least 91 and has the chronological suffix `231132231132231` immediately before the inherited 74-row suffix. These strings use the even orientation. At odd depths exchange rows 1 and 2 in the prepends, contexts and suffix. The comparison concerns scores at least \(196/25\) after squaring. Finite attainment in the remaining class is open.

Write \(S\) for the 74-row suffix starting `1322`, \(A=\texttt{1132231132231}\), \(B=\texttt{2132231132231}\), and \(U=\texttt{132231}\). The scope is the fixed Pell seed \((2,1,1,-2)\), inlet chart \((R,s^2,t,h)=(3/4,0,0,0)\), one shared retention per history, root tag 0, and the fixed sheet-blind Bell readout. The even and odd orientations finish at native tags 4 and 10. The archived R562 analysis locates all possible further weak hits in the two contexts and its closed terminal-ratio window \(J^+\). The interval estimates here hold on the entire archived closed strength bracket and all of \(J^+\). [R562 analysis](../../sshx-r562-structural-and-delivery.AOheYuGZ/residual-tail-optimizer-derivative/proof.md)

## Signed comparisons at a matched terminal ratio

Let \(P=(31)^\infty U^2S\) denote the R562 profile, with the infinite period on the left. The matched difference is the squared score of a candidate minus \(H_P\) at the same strength and terminal ratio. For each of the 18 fixed suffix cylinders, enclose the candidate trajectory from the invariant transverse box \([0,1/16]\times[0,137/10000]\times[-137/10000,137/10000]\) in \((s^2,t,h)\). Backward gain bounds enclose the candidate's input ratio. Tighter backward and forward passes enforce terminal matching. The sign bounds therefore allow the inlet induced by any earlier prefix. They also hold on admissible profile limits by continuity.

Along shared rows with the 300-period pure guide, use the pinned exact secant pullback. If the row secant has ratio block \(m,a\) and transverse block \(b,C\), pull back the ratio relation \(\Delta R'=p'\Delta u'\) and score functional \(l'\) by
\[
 p=(p'C-a)/(m-p'b),\qquad l=l'C+(l'b)p.
\]
Set \(p'=0\) at the matched terminal ratio. The replay verifies positive divisors and charges the weighted guide-to-profile error \(5(5/8)^m(17/40)^n<10^{-190}\) to both sides of every interval, where \(m,n\) count side and center rows in the whole finite guide. [Pinned interval and pullback source](</tmp/ch39-8453-evidence/8453-depth124-closure-root.qOFUI7LW/relocated delivery/experiments/ch39-omega-research/replay/ch39-folded-pell-native-phase/tie-124/matched.py>)

| Context | Chronological prepend ending | Matched difference from \(P\) on \(J^+\) |
| --- | --- | --- |
| \(B\) | `1`, `2`, or `3` | \(<-3\cdot10^{-102}\) |
| \(A\) | `1`, `2`, or `33` | \(<0\) |
| \(A\) | \(i\,\texttt{13}\), any row \(i\) | \(<2\cdot10^{-103}\) |
| \(A\) | \(ij\,\texttt{23}\), any rows \(i,j\) | \(>2.5\cdot10^{-103}\) |
| \(A\) | `3223` | \(>4\cdot10^{-103}\) |

In particular, \(Q=(31)^\infty U^3S\) improves \(P\) uniformly by more than \(4\cdot10^{-103}\) on \(J^+\). The ending \(U^3S=\texttt{13223}\,AS\) enters the last cylinder in the table. Native row loop `31` returns tag 0 to itself, and \(U^3S\) reaches tag 4 from 0. Row 2 followed by the exchanged loop `32` admits the exchanged \(Q\) at tag 10. The replay also compares two 300-period pure guides using the R562 score-and-jet pullback and charges both guide errors.

At the crossing \(H_Q\le196/25\) by tail admission. Hence \(H_P<196/25-4\cdot10^{-103}\) on \(J^+\). In particular all three \(i\,\texttt{13}\) cylinders are strictly below the threshold uniformly on the window, using \(Q\)'s margin over \(P\).

## Prepend automaton and visit induction

The start state for \(AS\) or \(BS\) keeps the native cut tags from which that stem ends at the required terminal tag. At each visit, prepend one older row \(r\). Replace the cut set \(K\) by \(\{q:\delta(q,r)\in K\}\), using the exchanged row in the odd orientation. In the other state coordinate, record the inspected prepend until it ends in one of the table's cylinders. From then on keep that cylinder coordinate fixed and continue evolving the native cut set. A rooted stop is legal exactly when the cut set contains 0.

Induct on the number of visits. The cut set initially describes the stem by construction. At the next visit its reverse preimage describes exactly the states that feed the current stem through the new row. Before entry into a cylinder, the context coordinate records exactly the prepend consumed so far. Upon entry it identifies a fixed suffix with a signed bound for every inlet in the invariant box that reaches \(J^+\). For all subsequent visits, the extra rows supply an earlier prefix. The invariant puts its state at the same cylinder cut in the box. The same matched bound applies at every visit, including arbitrarily many returns to a product state, with the full guide error charged once in each comparison. Every state has all three successors. The receipt records the complete reachable graphs for both orientations with 88 states and 264 edges in total.

The \(B\) machine enters an exclusion cylinder on its first transition. For \(A\), paths entering `1`, `2`, or `33` are excluded by \(P\). Paths reaching \(i\,\texttt{13}\) are excluded by the \(Q\) margin. The only rooted stops before entering a cylinder are the initial R562 stops and the short prepends `3`, `13`, `23`, `123`, `223`, `323`. All six new short rooted ratios are disjoint from \(J^+\). The remaining possible stops have at least four older rows, with the two newest equal to `23` before \(AS\). This gives the depth-91 necessary condition.

## Obstruction to dominance by the original optimizer

The maximum \(M_P\) of \(P\) is attained at a ratio in the interior of \(J^+\), using the archived R562 optimizer displacement bounds. The replay checks containment using the old optimizer interval enlarged by the two guide-transfer bounds and the guide displacement bound. Since \(P\) is continuous, a smaller open interval about its optimizer satisfies \(H_P>M_P-(4\cdot10^{-103})/2\). Every accepted history in the `3223` cylinder with ratio in that interval therefore scores strictly above \(M_P\) after squaring.

The native steering theorem makes this comparison physical. From the root, the shrinking loops `31`, `32(31)^m`, `32(31)^{m+1}` and growing loop `21` return to 0. For any fixed continuation from 0, the theorem gives ratios dense in \((0,\infty)\) at fixed strength with all four repetition counts arbitrarily large. Use \(U^3S\) as the even continuation or the direct exchange of \(\texttt{3223}\,AS\) as the odd continuation. The DFA checks the terminal tags, and visit induction preserves each continuation's cylinder bound through all earlier loop visits. Thus arbitrarily deep rooted histories in both orientations beat the original \(P\) optimizer. Their existence disproves all-prepend dominance by \(P\). The remaining threshold question concerns the \(\texttt{23}\,AS\) class. [Pinned steering theorem](</tmp/ch39-8453-evidence/8453-depth124-closure-root.qOFUI7LW/relocated delivery/experiments/ch39-omega-research/replay/ch39-folded-pell-all-tags-closure.md>)

## Replay

The certificate uses outward integer arithmetic with Python assertions enabled. From this target directory run the following command. The receipt carries the interval endpoints, graph transitions, native tag checks, input paths and SHA-256 hashes. [Replay](prepend_automaton.py) · [Exact receipt](prepend-receipt.json)

```bash
set -o pipefail
/home/heca/.local/bin/python3.13 -IBS prepend_automaton.py | cmp - prepend-receipt.json
```
