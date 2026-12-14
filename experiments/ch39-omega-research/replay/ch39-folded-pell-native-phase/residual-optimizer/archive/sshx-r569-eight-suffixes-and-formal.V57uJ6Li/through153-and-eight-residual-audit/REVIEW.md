# Independent review of the post-depth-112 Pell proof

At the full accepted fixed-strength depth-tail crossing, the two inherited depth-112 contexts contain no finite weak hit at depths 113 through 153 inclusive. All three one-row prepends of the second context $B$ have strictly negative matched squared-score differences against the admitted $P_2$. Every longer word ending in $B$ contains one of these three suffixes. A finite weak hit at depth 154 or greater must end in one of eight depth-153 suffixes in the first context $A$.

The scope uses seed $(2,1,1,-2)$, chart inlet $(R,s^2,t,h)=(3/4,0,0,0)$, native root tag 0, one retention $c=1-\eta$ per history, and the sheet-blind Bell squared score $H$. A weak hit means $H\ge196/25$ at the strength where the full accepted depth-tail maximum equals $196/25$. The numerical comparisons hold over the closed strength bracket recorded in the receipt. The inference from strict dominance to threshold exclusion uses the crossing assumption. The review takes the R566 necessary-context reduction and the fixed-retention terminal matching and exact-tag profile theorems as premises. [R566 reduction](../../sshx-r566-final-context-and-proof.QdsaAD8b/remaining-depth91-endpoint/proof.md) · [Matching theorem](<../../8453-depth124-closure-root.qOFUI7LW/relocated delivery/experiments/ch39-omega-research/replay/ch39-folded-pell-fixed-retention.md#recurrence-and-terminal-matching>) · [Exact-tag profiles](<../../8453-depth124-closure-root.qOFUI7LW/relocated delivery/experiments/ch39-omega-research/replay/ch39-folded-pell-all-tags-closure.md>)

## Physical ratio and closed endpoints

In Pauli coordinates $(x,a,b,z)$, put $u=2x/(1+z)$, $v=(a+b)/(1+z)$, $t=(1-z)/(1+z)$, and $h=(a-b)/(a+b)$. The physical ratio is $R=v/u=(a+b)/(2x)$. The Pauli seed $(4/5,3/5,3/5,1)$ gives $R=3/4$. Pinching scales $u,v$ by the row factors $A,D$ in the matched chart before squaring. The plus block square multiplies the two scaled coordinates by the same $2/(1+Z)$, giving $R'=RD/A$. The minus block gives $t'=(J^2+G^2Y)/(1+Z)$ and $h'=\sigma JG$ on a side row, or $h'=JG$ on row 3. With $s^2=1-u^2-v^2$, the resulting squared Bell expression is $4(1+R)^2(1-s^2)/((1+R^2)(1+t)^2)$. The replay checks both representations with exact fractions on all 81 four-row words at each strength endpoint. Exchanging rows 1 and 2 takes $h\mapsto-h$ and preserves $R,s^2,t$. [Native Pauli update](<../../8453-depth124-closure-root.qOFUI7LW/relocated delivery/experiments/ch39-omega-research/replay/ch39-folded-pell-native-language.md#exact-bell-scores>)

The verifier rounds the earlier $10^{105}$-grid localization outward using floor and ceiling at scale $2^{128}$. It recovers the closed interval

$$
J^+=\left[
\frac{340812054696626934419691248504601621552}{2^{128}},
\frac{340812054696626934419691248567679116636}{2^{128}}
\right].
$$

It includes the two exact dyadic boundary points and tests that a singleton one dyadic tick outside either boundary is disjoint. Each root test requires a strictly positive distance from $J^+$. The closest rooted stop has depth 130, with distance greater than $0.00225$. The matched comparisons use the whole closed window and discard a cylinder only when the upper bound for the squared-score difference is strictly negative. [R529 localization data](<../../sshx-r546-physical-closure-and-sharper-bound.yxuCor1a/strict-119-port-audit/relocated case/pinned/tight-gap.json>) · [R547 endpoint data](../../sshx-r547-rooted-bound-and-layer-cuts.V3UFkQuh/depth119-to-122-endpoint/endpoint-data.json)

## Coverage and residual

The independent computation uses its own outward interval operations on a $10^{220}$ grid and explicit two-point secants. It constructs the invariant transverse box for all positive ratios, bounds the inlet from the terminal window using positive row gains, and intersects forward and backward bounds. For a common row write the secant matrix as $\left(\begin{smallmatrix}m&a\\b&D\end{smallmatrix}\right)$ in ratio and transverse blocks. At equal terminal ratio the initial backward slope is zero. Eliminating the inlet ratio from each shared row gives $p=(p'D-a)/(m-p'b)$, and the score covector becomes $\ell=\ell'D+(\ell'b)p$. The replay verifies every denominator exceeds $8128/10000$. Exact native routes establish profile admission for both orientations. A finite guide of length $N$ contributes at most $5(7/10)^N$ in matched score error by contraction and the squared-score Lipschitz bound.

The search visits all three children of every retained suffix below depth 153. A strict negative cylinder comparison applies at every older prepend because the rooted inlet at the fixed cut stays within the invariant box. If a suffix passes the cylinder screen, the search checks the word that stops at that depth from the actual seed. Failure of that test leaves the older prepends eligible for inspection. The replay obtains 239 comparisons, 152 permanent exclusions, and 87 rooted stops disjoint from the closed ratio window, including the two depth-112 entry checks. For the three one-row prepends 1, 2, and 3 of $B$, the matched upper bounds against $P_2$ are below $-2.93\times10^{-129}$, $-4.53\times10^{-129}$, and $-4.97\times10^{-129}$, respectively. The replay also reproduces the six strict improvements $W<P_0<P_1<P_2<P_3<P_4<P_5$ at matched parameters.

Use the normalization in the submitted proof, with $U=\texttt{132231}$, $X=\texttt{3113132231132231}\,A$, and $V=\texttt{1322}\,X$. The eight surviving suffixes are $rU^3V$ with $r$ in

$$
\{\texttt{131},\texttt{231},\texttt{113},\texttt{213},\texttt{313},\texttt{123},\texttt{223},\texttt{323}\}.
$$

At odd depth exchange every 1 and 2. All eight suffixes reach the required native tag from every parity-compatible cut tag, with target 4 at even depth and 10 at odd depth. The rooted depth-153 stop in $\texttt{113}\,U^3V$ has $R\in[0.983798096166,0.983798096167]$. The same cylinder beats $P_4$ by more than $4.2\times10^{-174}$ over the matched rectangle. This rules out extending the proposed repeat-step argument with $P_4$ alone. Finite attainment in the eight cylinders at depths 154 and greater remains open. [Original proof](../../sshx-r567-prepare-and-endpoint.SmtgFsMZ/post112-context-dominance/proof.md)

## Reproduction

Run from this directory with standard Python 3 and assertions enabled.

```bash
set -o pipefail
python3 -IBS verify_independent.py | cmp - independent-receipt.json
```

The replay derives the search before comparing its classifications and bounds with the submitted receipt. The original verifier also reproduced its exact receipt byte for byte. The independent receipt records SHA-256 pins for the original native result, status, carrier exit, completion sentinel and submitted evidence. [Independent verifier](verify_independent.py) · [Independent receipt](independent-receipt.json) · [Original native result](../../sshx-r567-prepare-and-endpoint.SmtgFsMZ/native-run-root/6b1fe6ab287bbcf8ad0fb3a7/attempt-1/result.json)
