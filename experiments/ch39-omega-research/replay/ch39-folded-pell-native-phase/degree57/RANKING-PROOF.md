# Chapter 39 degree-57 suffix separation

Use the finite Pell model at revision \(\mathtt{33b070763fe518b562f133e8d4abe9b2ea54f734}\), with the definite-sheet seed \(ww^{\mathsf T}/10\), \(w=(2,1,1,-2)^{\mathsf T}\), retention \(1-\eta\), and reader \(B=ZZ+ZX+XZ-XX\). Let \(G_a\) be the stationary value of the loss on a pure inlet matched through the chronological row suffix \(a\). Write \(s=(10)^{26}21\) and \(a_* = 10s=(10)^{27}21\). The strict pure minimizers among length-56 suffixes ending in a side are \(a_*\) and its side reflection on
\[
0<\eta\le\eta_*=\frac{1}{2^{30}54^2\,124^{54}}.
\]
The degree-57 polynomial \(P_{57}\) is the Taylor polynomial of \(G_{a_*}\). Its new coefficient is
\[
[\eta^{57}]P_{57}
=\frac{293321892840666590942588660561428363556539750497189673762795201958333}{2^{167}}
=[\eta^{57}]G_{0s}+2^{-114}.
\]
For every finite native address word, including the empty word, either loss \(D=1-S/(2\sqrt2)\) or \(D=1-|S|/(2\sqrt2)\) satisfies
\[
D\ge P_{57}(\eta)-(9\cdot3^{56}+6\cdot2^{928})\eta^{58}
\qquad (0\le\eta\le\eta_*).
\]
The archived bank-23 phase selection with its 59-address attachment realizes \(P_{57}+O(\eta^{58})\) as \(\eta\to0^+\). [Exact certificate](expected-ranking.json) [Degree-56 lower bound](../degree56/inputs/uniform-proof.md) [Bank-23 construction](../degree56/inputs/positive-proof.md)

## Exact jets and ranking

The degree-56 survivors ending in \(1\) are \(0s,1s\), with \(1s\) losing by \(g_s=167772157/2^{110}\) at degree 57. Prepending a side to either parent adds \(u=2^{-114}\) to its degree-57 coefficient and prepending a center adds \(4u\). The six resulting depth-56 branches have the following gaps from \(a_*\). Counts include their reflections, which swap \(0,1\) and negate the \(T\) axis in the recurrence.

| Suffixes ending in \(1\) | Degree-57 gap | Reflected count |
| --- | ---: | ---: |
| \(10s,00s\) | \(0\) | 4 |
| \(20s\) | \(3/2^{114}\) | 2 |
| \(01s,11s\) | \(167772157/2^{110}\) | 4 |
| \(21s\) | \(167772157/2^{110}+3/2^{114}\) | 2 |

The degree-58 tie breaks are
\[
[\eta^{58}](G_{00s}-G_{10s})=\frac{268435453}{2^{112}},\qquad
[\eta^{58}](G_{11s}-G_{01s})=\frac{939524081}{2^{112}}.
\]
Both recurrences reproduce the archived degree-55 frontier jets through degree 57. They independently compute every coefficient through degree 58 for the six children and their reflections. Both find the same critical terminal \(y=\log(V/U)\) through degree 29 for all twelve children, with
\[
[\eta^{29}]y_*=\frac{736839821802076641151737173897}{2^{81}}.
\]
The projective computation sets \(U=1\) after each square. The other recurrence divides by the trace of the square and uses a half-angle parameter for the inlet. The inlet Hessians at \(\eta=0\) are \(1/4\) and \(4\), respectively. The stationary inlets are checked through degree 29, which makes the loss error \(O(\eta^{60})\) by Taylor expansion at the stationary point. [Projective recurrence](../degree54/inputs/bounds/inputs/r643-c46-independent/exact_c46.py) [Unit-trace recurrence](unit_trace.py) [Ranking replay](replay_c57.py)

## Rational interval for the separation

The archived analytic row bounds use \(R=2^{-16}\), \(|z|\le1/16\), and \(\|\eta x\|_\infty\le1/2\), with \(z=(V-U)/(V+U)\) and \(x=(b,q,T)/\eta^2\). At depth 56 the same matching and stationarity proof applies. The worst phase drift on the matching circle is \(112R\), and \(112R<1/32\), \(3/32+112R<1/8\). The scaled mass remains in the box since \(5R<1/2\). The matched loss is holomorphic and differs from \(1-(1+z^2)^{-1/2}\) by at most \(16|\eta|^2\). The critical point is real for real \(\eta\), minimizes the real matched loss on \(|z|\le1/32\), and has \(|G_a|<3\) for \(|\eta|\le R\). The same complex estimates apply to interpolations of two matched losses. [Analytic matching and row majorants](../degree56/inputs/uniform-proof.md#analytic-matching-ordering-and-tail)

For a single prepend to a tail of length \(j\), the matching estimates in the archived proof give
\[
|G_{da}(\eta)-G_a(\eta)|\le16\cdot31^j|\eta|^{j+2}.
\]
Suppose two words of length \(r\) have a common tail of length \(j\), and \(H=G_{\rm upper}-G_{\rm lower}\) has first gap \(g>0\) in degree \(d\). Telescoping both words over that tail bounds \(|H|\) by \(A|\eta|^{j+2}\), with \(A=32\cdot31^j\) for \(j=r-1\) and \(A=64\cdot31^j\) otherwise, since \(31R<1/2\). Apply Cauchy's estimate to \(H/\eta^d\) at radius \(R\) and sum the geometric series for \(\eta\le R/2\). This gives
\[
\left|H/\eta^d-g\right|\le2A R^{j+1-d}\eta.
\]
For an earlier first loss at depth \(r\le55\), \(d=r+1\). Arbitrary further prepends to each of the two words, to length 56, add at most \(64\cdot31^r\eta\) to the right side after division by \(\eta^d\). The certificate checks the ratio of the full right side at \(\eta_*\) to \(g\) for every earlier first loss and every depth-56 pair. The largest ratio is \(31/34992\), below \(1/2\). Using the actual common tail in the radius exponent, including \(j=55\) for the center versus side on the same parent, allows the same cutoff as at degree 56.

For any length-56 suffix ending in \(1\), strip successive leading rows to examine its shortest tail that lost in the earlier pruning. At that depth the reference is the tail of \(a_*\). The extension estimate gives strict loss against \(a_*\). With no such earlier loss the word is one of the six depth-56 children in the table, whose order follows from the pairwise bounds. Reflection gives the ranking for suffixes ending in \(0\). Thus the strict minimum is \(G_{a_*}\) and the smallest positive degree-57 gap has uniform lower bound \((3/2^{115})\eta^{57}\) against \(G_{a_*}\) within the degree-56 survivor frontier. The degree-58 gap to \(00s\) has uniform lower bound \((268435453/2^{113})\eta^{58}\). Finally, Cauchy's coefficient bound from \(|G_{a_*}|<3\) gives \(|G_{a_*}-P_{57}|\le6 R^{-58}\eta^{58}\). [Pairwise and pruning certificate](expected-ranking.json)

## Physical transfer and the new correction

Native compatibility and the row invariants from the degree-56 proof give \(b+q\le2\eta^2\), \(|T|\le3\eta^2\), and positive axes \(U,V\). The incompatible, short-word, and distant-phase losses exceed or equal \(1/5,1/1000,2^{-30}\), respectively. For the short-word bound at depth 56 use \(V/U\le (3/4)/(1-55\cdot2^{-19})<6/7\). The sum of the absolute \(P_{57}\) terms at \(2^{-29}\) is below all three floors. The finite graph and interval checks for the pinned model are preserved. [Native and real row proof](../degree56/inputs/uniform-proof.md#physical-gates-and-transfer) [Rational checks](expected-ranking.json)

In the remaining case, match the pure inlet on the last 56 rows to the actual terminal \(z\). Both paths satisfy \(|z|\le\epsilon/2+56\eta<\epsilon\), \(\|\eta x\|_\infty<\epsilon\), with \(\epsilon=2^{-12}\) and \(\eta\le2^{-19}\). On this box the derivatives of the scaled row map \(x'=\Phi(\eta,\eta x,z)\), \(z'=z+\eta\Psi(\eta,\eta x,z)\) have caps \((2,1,1,2)\) in the order \(D_J\Phi,D_z\Phi,D_J\Psi,D_z\Psi\), \(J=\eta x\). For the maxima \(M_i,Z_i\) of \(\|\delta x\|_\infty,|\delta z|\) from cut \(i\) onward, backward summation of the phase differences gives \(Z_i\le56\eta^2 M_i+112\eta Z_i\). Thus \(Z_i\le112\eta^2 M_i\) and \(M_{i+1}\le3\eta M_i\). Initially \(M_0\le3\), and the terminal equal-phase loss has mass weight at most \(3\eta^2\). The discrepancy is bounded by \(9\cdot3^{56}\eta^{58}\). The real phase is in the convexity interval, so the matched pure loss is at least \(G_{a_*}\). This proves the all-word inequality for positive \(\eta\), and at \(\eta=0\) it follows from the reader's spectral norm \(2\sqrt2\).

For the leading physical correction take \(z_{\rm end}=O(\eta^2)\). At cut \(i\) the matched scaled mass difference is \(O(\eta^i)\). Substituting backward in the phase equation with \(\delta z_{56}=0\) gives \(\delta z_i=O(\eta^{i+2})\). Consequently the leading mass difference propagates by \(\eta D_J\Phi(0,0,0)\) at each row, with a remainder of one higher degree. On a side of sign \(e\), this derivative sends \((b,q,T)\) to \((b/4,q/2+eT/4,eq/2+T/2)\). At the center it sends \((b,q,T)\) to \((b/2,0,0)\). For a length-\(L\) suffix whose only center is the penultimate row, that center kills the leading \(q,T\) contrast. The final loss weight of the \(b\) coordinate is 2 at zero defect. If the physical incoming \(b\) is \(\beta\eta^2+O(\eta^3)\), the correction at equal terminal phase is therefore
\[
D-F_a(\eta,z)=4^{-(L-1)}\beta\,\eta^{L+2}+O(\eta^{L+3}).
\]
Here \(F_a\) is the matched pure loss and the remainder is uniform on the physical box with bounded terminal phase coefficient. For a physical predecessor row, the inlet at that row has \(U,V=1+O(\eta)\) by the local phase drift. Evaluation of the scaled row map at \(\eta=0,J=0,z=0\) yields \((x_b,x_q,x_T)=(1/64,3/16,e/4)\) on a side and \((1/16,0,0)\) at the center. In particular, a side immediately before \(0s\) gives the degree-57 correction \(2^{-114}\). At depth 56 the new matched correction is \(2^{-116}\eta^{58}\) after a side, or \(2^{-114}\eta^{58}\) after a center. Exact mixed-inlet and pure-prepend probes reproduce these coefficients. The independent symbolic differentiation of the scaled row map confirms the three mass Jacobians. [Mass probes](expected-ranking.json)

For the phase contribution, \(y=\log(V/U)\) gives \(z=\tanh(y/2)\). The zero-defect physical chart gives
\[
 F_a(0,y)=1-\frac{1}{\sqrt{1+\tanh^2(y/2)}}
          =1-\frac{\cosh(y/2)}{\sqrt{\cosh y}}.
\]
Its expansion in \(u=y/2\) begins with \(u^2/2-17u^4/24\), so its curvature at \(y=0\) is \(1/4\). At the analytic stationary branch, Taylor expansion in the terminal phase gives curvature \(1/4+O(\eta)\) and a bounded third derivative. Hence an offset \(y-y_*=\lambda\eta^{29}+O(\eta^{30})\) adds \(\lambda^2\eta^{58}/8+O(\eta^{59})\) to the matched pure loss. The exact probes include offsets of \(+1,-1\) and omission of the degree-29 term. Phase matching through degree 28 therefore suffices for the degree-57 result. [Phase probes](expected-ranking.json) [Root phase audit](degree57-phase-audit.md)

## Native attachments and attainment

The 59-address attachment \((0,10)[0]^3[8]^{52}(1,37)\) lands on \(00s\) with a preceding side \(0\). The 61-address extension \((0,10)[0]^3[8]^{54}(1,37)\) lands on \(10s\), also with a preceding side \(0\). Their doubled terminal products are identical and the pullback is \(+B\). The certificate checks both full chronologies against the pinned gates. The strict 61-address lift has the degree-58 mass correction \(2^{-116}\) when compared at equal terminal phase. Its degree-58 phase contribution depends on the prefix used to match phase. [Exact native chronologies](expected-ranking.json)

The archived positive construction supplies an identity prefix followed by the 59-address attachment with terminal phase \(y=Y_{28}+O(\eta^{29})\) for sufficiently small positive \(\eta\). The critical phase of \(00s\) has this same polynomial \(Y_{28}\). Analyticity and stationarity give \(F_{00s}(\eta,z)-G_{00s}(\eta)=O(\eta^{58})\). The real depth-56 transfer bound then gives
\[
D=G_{00s}(\eta)+O(\eta^{58})=P_{57}(\eta)+O(\eta^{58}).
\]
The positive signed readout on these words gives the same attainment for the absolute loss. The uniform lower bound and these physical words determine the expansion of the native infimum through degree 57. [Archived phase selection and duration bound](../degree56/inputs/positive-proof.md)

## Replay

Run `bash verify.sh` from the package root. [Package instructions](../README.md)
