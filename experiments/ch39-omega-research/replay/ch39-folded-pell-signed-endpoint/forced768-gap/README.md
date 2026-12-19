# Finite-word Pell threshold gap through a 768-row suffix

In the fixed Pell model, let \(\eta_T\) denote the accepted depth-tail threshold and let \(\eta_{\sup}\) be the supremum of strengths with strict finite excess over squared score \(196/25\). Assume the inherited crossing, exact-tag admission of matched profiles, the closed strength and ratio windows, the forced 768-row ending up to row reflection, and the exclusion of weak hits through depth 803. Then
\[
0\le \eta_{\sup}-\eta_T<1.10\times 10^{-888}.
\]
Any finite strict squared-score excess at \(\eta_T\) is below \(2.14\times 10^{-888}\). A nonempty weak hit requires \(s^2<1/125\) at entry into the ending. [Threshold, matching and derivative hypotheses at a fixed revision](https://github.com/the-omega-institute/trureturing-experiments/blob/f67821659676950b92a7d46886d34a9ad4d08402/experiments/ch39-omega-research/replay/ch39-folded-pell-signed-endpoint/tight-gap.md) · [Closed suffix scope](inputs/r643-scope.json) · [Depth-804 ledger summary](inputs/r643-ledger.json)

The model uses the definite-sheet seed \((2,1,1,-2)\), the chronological 64-address native alphabet, initial tag 0, one retention \(1-\eta\) per word and the reader \(ZZ+ZX+XZ-XX\). At an accepted tag the squared score in the chart is \(H=4(1+R)^2(1-s^2)/((1+R^2)(1+t)^2)\). Role exchange of the two side rows changes \(h\) to \(-h\) and preserves \(H\). The replay tests the exchange on all 48 tag transitions. [Native tag table consumed by the replay](inputs/native-language.py)

## Fixed-terminal-ratio comparison

Write \(x=\log R\), \(u=(s^2,t,h)\) and \(e=\eta/(2-\eta)\). A row maps \((x,u)\) to \((x+d(u),F(x,u))\) at shared strength. At fixed terminal \(x\), the implicit derivative \(K_i=dx_i/du_i\) and the log-score covector \(g_i\) satisfy
\[
K_i=\frac{K_{i+1}F_u-d_u}{1-K_{i+1}F_x},
\qquad
g_i=g_{i+1}(F_u+F_xK_i).
\]
At the terminal point \(K_n=0\) and \(g_n=(-1/(1-s_n^2),-2/(1+t_n),0)\). Outward integer intervals enclose the matched paths by backward ratio bounds and forward chart intersections. The inherited uniqueness of the matched inverse and a denominator bound above \(0.99997\) justify the derivative along the whole inlet segment. For the forced ending the maximum variation of the matched log score is bounded by \(E_{768}<1.778\times10^{-870}\), using the inlet covector and the transverse diameter \(1/16\). [Fixed-grid recurrence](inputs/r643-fixed-grid.py) · [Interval transfer](transfer.py)

For a rooted candidate of length \(n\), complete it on the left by repeating the admitted root loop \(31\). Compare this tail profile and the actual word at the actual terminal ratio. The matched coordinate distance at cut \(i\) is bounded by \((3/10)^i/16\). Taking \(i=n-768\) and using the depth-tail cap at \(\eta_T\) gives log excess at most \(E_{768}(3/10)^{n-768}\). The inequality for squared-score excess follows using \(H\le8\). The inherited native-strength derivative transports a strict finite excess above the crossing back to a strict one at the crossing. On that component its log score decreases at rate greater than \(399999/10^6\) in \(e\). Integrating and using \(de/d\eta\ge 2/(2-a)^2\), where \(a\) is the closed bracket's left endpoint, gives the stated strength gap. [Symbolic derivative checks and rational transport bounds](check.py)

With the phase-90 rotation of the repeating period before the forced ending, a signed matched comparison excludes every inlet with \(s^2\ge1/125\). The test also finds opposite relative signs at \(s^2=0\) and \(s^2=1/16\) on the auxiliary slice \(t=h=0\). The physical rooted inlet and its actual phase still decide the remaining sign. The fixed-strength equality and a nonempty finite tie at \(\eta_T\) remain open. [Signed comparison](signed_check.py)

If \(\eta_{\sup}>\eta_T\), take strict-hit strengths tending to \(\eta_{\sup}\) and separated from \(\eta_T\). The bound decreasing in \(n\) puts their lengths in a finite set. Some nonempty word recurs. By continuity that word ties at \(\eta_{\sup}\), since further strict excess would persist above the supremum. Its threshold polynomial is nonzero because the same word has strict excess at an earlier strength. Thus a positive gap would make \(\eta_{\sup}\) algebraic, with the primitive-relation obstructions already proved for finite ties. [Integer threshold polynomial and residue constraints](https://github.com/the-omega-institute/trureturing-books/blob/d9c22c444e5eed4fe7e413d3f5d0250645af029e/books/quantum-geometry/en/appendix-j-s05-klein64-two-sheet-beat.md#L164)

## Replay

Use Python 3 with SymPy 1.14.0. From this directory run the three original calculations and compare their outputs.

~~~sh
python3 -BS transfer.py > transfer.json
test "$(sha256sum transfer.json | cut -d ' ' -f 1)" = "$(cat originals/transfer-final/stdout.sha256)"
python3 -BS check.py transfer.json > checked.json
cmp checked.json originals/final-symbolic-verified/stdout
python3 -BS signed_check.py transfer.json > signed.json
cmp signed.json originals/signed-verified/stdout
~~~

The symbolic check compares 4,290 exact derivative values. The interval transfer controls the full state ranges. The retained original standard input, standard error and exit files record those three runs. The transfer output digest fixes the comparison without keeping a second copy of the intermediate output.
