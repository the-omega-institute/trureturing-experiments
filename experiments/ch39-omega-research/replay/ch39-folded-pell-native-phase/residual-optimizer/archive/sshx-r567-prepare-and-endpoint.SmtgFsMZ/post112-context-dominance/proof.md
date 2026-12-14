# Matched dominance in the two depth-112 cylinders

Use the fixed Pell seed \((2,1,1,-2)\) with inlet \((R,s^2,t,h)=(3/4,0,0,0)\), root tag 0, a single retention \(c=1-\eta\) per history and the fixed sheet-blind Bell squared score \(H\). Both \(\eta\) and terminal ratio \(R\) range over the original closed strength bracket and \(J^+\). The two depth-112 stems \(A\) and \(B\) below include the inherited suffix \(S\). The R566 premise is that any finite weak hit still in scope has depth at least 113 and ends in \(A\) or \(B\), with rows 1 and 2 exchanged at odd depth. The native accepting tags are 4 and 10, respectively. [Pinned R566 proof](../../sshx-r566-final-context-and-proof.QdsaAD8b/remaining-depth91-endpoint/proof.md)

\[
\begin{aligned}
A&=\texttt{13223113223113132231132231132231132231}\,S,\\
B&=\texttt{23223113223113132231132231132231132231}\,S,\\
U&=\texttt{132231},\\
X&=\texttt{3113132231132231}\,A,\\
Y&=\texttt{322}\,X,\\
Z&=\texttt{2311}\,Y,\\
V&=\texttt{1}\,Y,\\
T&=\texttt{113}\,U^3 V .
\end{aligned}
\]

The admitted profiles \(P_0=U^\infty A\), \(P_1=U^\infty X\), \(P_2=U^\infty Y\), \(P_3=U^\infty Z\), \(P_4=U^\infty V\), and \(P_5=U^\infty T\) improve on the inherited \(W\) in succession. Repeats extend chronologically to the left. Each strict lower bound in the table holds for every history or admitted profile in the given cylinder at matched \((\eta,R)\). The increasing sequence of comparisons applies pointwise over the whole closed rectangle.

| Reference | Witness cylinder | Witness profile in the cylinder | Lower bound for \(H_{\mathrm{candidate}}-H_{\mathrm{reference}}\) |
| --- | --- | --- | --- |
| \(W\) | \(U^2 A\) | \(P_0\) | \(>6.9\times10^{-141}\) |
| \(P_0\) | \(X\) with its first row removed | \(P_1\) | \(>3.6\times10^{-144}\) |
| \(P_1\) | \(Y\) | \(P_2\) | \(>1.9\times10^{-148}\) |
| \(P_2\) | \(\texttt{311}\,Y\) | \(P_3\) | \(>3.0\times10^{-152}\) |
| \(P_3\) | \(UV\) | \(P_4\) | \(>2.6\times10^{-157}\) |
| \(P_4\) | \(T\) | \(P_5\) | \(>4.2\times10^{-174}\) |

The replay checks each period is primitive and of even length, follows the root connector to a cut tag fixed by the period, and follows the ending to the required accepting tag. It checks both orientations. Each finite suffix of a repeating itinerary can be taken from a word with a sufficiently long period block between the connector and the ending. Its reverse preimage of the target is therefore nonempty. The pinned exact-tag steering and profile theorem supplies admitted depth-tail realizations at every fixed strength and positive terminal ratio. These realizations also imply that sufficiently deep finite accepted words in each witness cylinder meet the same strict comparison at ratios in the interior of \(J^+\). [Pinned profile and steering theorem](<../../8453-depth124-closure-root.qOFUI7LW/relocated delivery/experiments/ch39-omega-research/replay/ch39-folded-pell-all-tags-closure.md>)

## Induction over the older rows

For all \(R>0\), use the transverse box \(0\le s^2\le 1/16\), \(0\le t\le M\), \(|h|\le M\), where \(M=137/10000\). In the row recurrence put \(p=R^2/(1+R^2)\), \(y=(1-s^2)p d^2\), and \(z=(1-s^2)((1-p)a^2+pd^2)\). On this box both \(a,d\) are bounded below by \(\min(c_{\min},(1-e_{\max})/(1+e_{\max}M))\) and above by \(1+e_{\max}M\), where \(e=\eta/(2-\eta)\). The exact endpoint inequalities in the kernel give \(3/5<z<5/3\) and \(\max(j^2,g^2)\le M\). Consequently
\[
s_{\mathrm{out}}^2=\left(\frac{1-z}{1+z}\right)^2\le1/16,\qquad
0\le t_{\mathrm{out}}=\frac{j^2+g^2 y}{1+z}\le M,\qquad
|h_{\mathrm{out}}|=|jg|\le M .
\]
Here \(0\le y\le z\). Each ratio gain is strictly positive and bounded. Row exchange preserves \((R,s^2,t)\) and flips \(h\), as follows by exchanging the side sign and negating \(h\) in the recurrence. The seeded state has \(h=0\), which makes one normalized comparison valid in both orientations.

For a suffix, divide \(J^+\) by the positive gain intervals in reverse order to enclose every compatible inlet ratio. Propagate forward with the box invariant. Backward ratio and forward state intersections preserve every actual trajectory. The matched zero-transverse guide exists at each \((\eta,R)\) by the pinned terminal matching theorem. Apply the exact two-point secant to each common row in the candidate and guide, with transverse coordinate \(u=(s^2,t,h)\). Write its blocks as \(m,a,b,D\) in the order ratio then transverse. A relation \(\Delta R'=p'\Delta u'\) pulls back to \(\Delta R=p\Delta u\), and a transverse score row \(\ell'\) pulls back to \(\ell\), where
\[
p=\frac{p'D-a}{m-p'b},\qquad \ell=\ell'D+(\ell'b)p.
\]
The terminal condition is \(p'=0\). At the common terminal ratio the positive balance factor \(4(1+R)^2/(1+R^2)\) is common to both scores. The replay checks every divisor exceeds \(8128/10000\) and applies outward interval operations throughout on the \(10^{215}\) integer grid. For a guide of length \(N\) the inherited \(7/10\) matched transverse contraction and the score Lipschitz bound charge an error at most \(5(7/10)^N\) at each \((\eta,R)\). This transfer is applied once, to the whole guide. Cylinder witnesses for infinite profiles follow by taking the admitted finite approximants in that cylinder and using continuity. [Matched contraction](<../../8453-depth124-closure-root.qOFUI7LW/relocated delivery/experiments/ch39-omega-research/replay/ch39-folded-pell-fixed-retention.md#recurrence-and-terminal-matching>)

At the accepted depth-tail crossing, admission implies \(H_{P_i}(\eta,R)\le196/25\). A cylinder with \(H_{\mathrm{candidate}}-H_{P_i}<0\) at every matched point is excluded permanently. Prepending more rows preserves its literal suffix and changes only the inlet at that fixed cut, which still belongs to the invariant box. Induct on the number of inspected older rows, starting with the two stems. Unless a suffix already belongs to a discarded cylinder, test the current rooted stop and visit each of its three one-row prepends. The stop requires the parity-specific native tag and a ratio in \(J^+\). Failure of the stop only excludes that depth, while the three prepends cover every longer continuation. The replay uses \(P_2\) through depth 133, \(P_3\) through depth 137, and \(P_4\) at subsequent depths. The pointwise chain in the table makes \(P_5\) a single strict comparator for every discarded cylinder.

The 239 comparisons discard 152 cylinders permanently, including all three one-row prepends of \(B\) at the first expansion. Every one of the 87 tested rooted stops has ratio disjoint from \(J^+\). The replay excludes all finite weak hits of depths 113 through 153 in the two inherited contexts. A finite weak hit at depth 154 or greater must end in \(rU^3V\) with \(r\in\{\texttt{131},\texttt{231},\texttt{113},\texttt{213},\texttt{313},\texttt{123},\texttt{223},\texttt{323}\}\) in the even normalization.

At depth 153, the cylinder \(T\) has matched score minus \(P_4\) enclosed by \([4.20,9.47]\times10^{-174}\). This strict positive sign defeats the proposed induction that discards all exits from the repeating suffix using \(P_4\). Its rooted ratio lies in \([0.983798096166,0.983798096167]\), strictly below \(J^+\). That test excludes this stop and leaves its older prepends subject to the cylinder comparison. \(P_5\) gives an admitted improvement, with all-depth dominance over the remaining cylinders and finite endpoint attainment still open.

No fixed positive deficit relative to \(P_4\) can hold for the entire \(A\) cylinder. Fix a strength in the bracket and any ratio in the interior of \(J^+\). Exact-tag steering and profile convergence give a sequence of finite accepted histories with successively longer suffixes of \(P_4\), terminal ratios tending to the chosen ratio, and scores converging to its score there. Continuity of the same profile at these varying ratios gives matched score differences tending to zero. This argument also holds for any admitted proposed comparator inside either stem. A proof covering the surviving repetitions must therefore use strict bounds that can decay with the number of shared rows or a separate exclusion of rooted stops.

## Replay

Run from this target with assertions enabled.

```bash
set -o pipefail
/home/heca/.local/bin/python3.13 -IBS verify_dominance.py | cmp - dominance-receipt.json
```

The receipt records the input hashes, literal routes, every visit, all signed interval endpoints as exact integers, and every rooted stop tested. [Verifier](verify_dominance.py) · [Exact receipt](dominance-receipt.json)
