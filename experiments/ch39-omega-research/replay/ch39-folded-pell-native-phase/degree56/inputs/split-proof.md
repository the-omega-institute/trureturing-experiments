# Chapter 39 degree-56 ranking

For the pinned finite Pell model, let \(s=(10)^{26}21\) and \(t=00(10)^{25}21\). The matched pure-reference loss of \(t\) first exceeds that of \(s\) at degree 56, by \(134217725/2^{108}\). At depth 55 the minimum degree-56 coefficient, shared by \(0s,1s\) and their reflections, is
\[
 C_{56}=\frac{1009562959110155735772433223231972141748200098035491811826114410835}{2^{164}}.
\]
For either physical loss, \(D\ge P_{56}(\eta)-(9\cdot3^{55}+6\cdot2^{912})\eta^{57}\) on \(0\le\eta\le(2^{30}54^2\,124^{54})^{-1}\). Physical attainment of \(P_{56}+o(\eta^{56})\) on the winning attachment requires terminal phase accuracy \(o(\eta^{28})\) about the corrected phase. [Exact output](exact-c56.json)

## Exact comparison

Use revision 33b070763fe518b562f133e8d4abe9b2ea54f734, the definite-sheet seed \(ww^{\mathsf T}/10\) with \(w=(2,1,1,-2)^{\mathsf T}\), the 64 native zero-based addresses, common retention \(1-\eta\), and reader \(B=ZZ+ZX+XZ-XX\). Rows are chronological. Reflection exchanges \(0,1\) and reverses \(T\), preserving loss and phase. Let \(F_w(\eta,z)\) be the loss of a pure inlet run through suffix \(w\) and matched to terminal \(z=(V-U)/(V+U)\), and \(G_w(\eta)\) its critical value near \(z=0\). Write \(y=\log(V/U)\) for the terminal phase. The two degree-55 records give the same \(P_{55}\) and the tied suffixes \(s,t\) and their reflections. [Positive witness](../../sshx-r652-frontier-reconcile.XHR4eBxz/c55-proof-recovery/PROOF.md) · [Collision proof](../../sshx-r652-frontier-reconcile.XHR4eBxz/c55-collision-structure/PROOF.md)

The common parent \(p=0(10)^{25}21\) has 51 alternating sides before \(21\). Thus \(t=0p\) prepends the same side and \(s=1p\) prepends the opposite side. In \(x=(b,q,T)/\eta^2\), with \(b\) the smaller plus eigenvalue and \(q\) the minus trace, the leading contrast is in \(T\). The leading center derivative kills the \(q,T\) contrast, so the degree-55 costs agree. For the next degree the collision proof's matched recurrence starts from \((\beta,Q,L)=(0,0,1/2)\). Here \(\beta\) is the one-higher-order \(b\) contrast, and \(Q,L\) are the leading \(q,T\) contrasts. A side of sign \(e\) gives
\[
 (\beta,Q,L)\longmapsto(\beta/4+Q/16-eL/32,\ Q/2+eL/4,\ eQ/2+L/2).
\]
Backward matching gives phase contrast \(O(\eta^{i+3})\) at cut \(i\), where scaled mass contrast is \(O(\eta^i)\). This leaves the two tracked orders of the mass recurrence unchanged. The center and final side give the output \(\beta/4+Q/32-\tau/64\), where \(\tau\) is \(L\) times the sign of the next side in the formal alternation. The map on \((Q,\tau)\) has rows \((1/2,1/4)\) and \((-1/2,-1/2)\), and its square is \(I/8\). After 50 sides, \(\beta=3(2^{25}-1)/2^{104}\). The last side gives \(\beta=3(2^{25}-1)/2^{106}-2^{-81}\), \(Q=2^{-78}\), and \(\tau=-2^{-77}\). The output is \(134217725/2^{108}\) at degree \(51+5=56\). The matched contrast gives the same leading coefficient for the critical values by interpolating the losses and evaluating at their critical phases of order \(O(\eta^2)\). [Matched recurrence and critical-value argument](../../sshx-r652-frontier-reconcile.XHR4eBxz/c55-collision-structure/PROOF.md#induction-at-a-matched-terminal)

Let \(v=2^{-112}\) and \(a=134217725/2^{108}\). A prepend to a length-54 suffix preserves the jet through degree 55. Its leading cost is \(v\) for a side and \(4v\) for the center. Applying these increments to \(s,t\) after the inherited pruning gives the depth-55 ranking.

| Suffixes ending in \(1\) | Degree-56 gap from \(0s\) | Multiplicity with reflection |
| --- | ---: | ---: |
| \(0s,1s\) | \(0\) | 4 |
| \(2s\) | \(3v\) | 2 |
| \(1t,0t\) | \(a\) | 4 |
| \(2t\) | \(a+3v\) | 2 |

At degree 57, \([\eta^{57}](G_{1s}-G_{0s})=167772157/2^{110}\) and \([\eta^{57}](G_{0t}-G_{1t})=704643057/2^{110}\). The strict reference is \(0s\) and its reflection.

The internal cross-check uses the independent unit-trace block-square recurrence from the positive witness. It pinches and squares the two blocks at each row and divides by the new trace. Exact dyadic Newton iteration in the pure inlet coordinate \(u\) gives \(\partial_u D=0\bmod\eta^{29}\) with \(\partial_u^2D(0,0)=4\). The analytic stationary inlet differs by \(O(\eta^{29})\), so stationarity makes the loss error \(O(\eta^{58})\). This verifies the gap at depth 54, all six depth-55 jets and their reflections through degree 57, the inherited \(P_{55}\), and the common critical phase through degree 28. The terminal logarithm uses exact rational coefficients. [Verifier](verify_c56.py)

## Physical mass and phase corrections

At common terminal \(z\), the loss contrast between a mixed and a pure path is \(\eta^2(2\delta x_b+\delta x_q)/\sqrt{1+z^2}\). The leading propagation of \(\delta x\) is \(\eta A\) with \(A\) evaluated at zero defect and phase. Each side multiplies its \(b\) component by \(1/4\), and the center multiplies it by \(1/2\) and kills the \(q,T\) contrast. For a length-\(L\) suffix of this form, the leading physical correction relative to its matched pure reference is
\[
 \eta^{L+2}\,4^{-(L-1)}\, x_{b,\mathrm{in}} + O(\eta^{L+3}).
\]
The remainder is uniform for bounded incoming scaled mass and terminal \(y=O(\eta^2)\). The intermediate phases are \(O(\eta)\) by backward drift, and the scaled mass difference is \(O(\eta^i)\) after \(i\) rows. Backward phase matching gives \(\delta z_i=O(\eta^{i+2})\), which leaves the leading coefficient unchanged. Exact mixed-inlet probes at depths 54 and 55 verify gains \(2^{-106}\) and \(2^{-108}\) for unit scaled \(b\), and zero gains at those degrees for the tested \(q,T\) variations. A single preceding side leaves \(x_{b,\mathrm{in}}=1/64+O(\eta)\), giving \(2^{-112}\eta^{56}\) at depth 54 and \(2^{-114}\eta^{57}\) at depth 55. A preceding center leaves \(x_{b,\mathrm{in}}=1/16+O(\eta)\).

The archived 57-address attachment has actual depth-55 suffix \(0t\). Inserting two more address \(8\)'s gives \((0,10)[0]^3[8]^{52}[1,37]\), a 59-address attachment with actual depth-55 suffix \(0s\) and one preceding side \(0\). The replay verifies the same terminal frame and \(+B\) pullback. The archived attachment carries the extra gap \(a\) at degree 56 even at optimally matched phase. [Native rows and mass probes](exact-c56.json)

For all six depth-55 candidates the critical phase is \(Y_{28}+O(\eta^{29})\), where
\[
 Y_{28}=Y_{27}+a_{28}\eta^{28},\qquad
 a_{28}=\frac{164976090449987497312577313701}{7\cdot2^{77}}.
\]
At zero defect \(F(0,y)=1-(1+\tanh^2(y/2))^{-1/2}\) gives curvature \(1/4\). If \(\lambda(\eta)=(y_{\rm end}-Y_{27})/\eta^{28}\) stays bounded, Taylor expansion and the depth-55 transfer give, for the compatible attachments,
\[
 D_+=D_{\rm abs}=P_{55}+
 \big(C_{56}(w)+(\lambda(\eta)-a_{28})^2/8\big)\eta^{56}+O(\eta^{57}),
\]
with \(C_{56}(w)=C_{56}\) for \(0s\) and \(C_{56}(w)=C_{56}+a\) for \(0t\). Omitting the degree-28 phase term at \(y=Y_{27}\) adds \(a_{28}^2/8\) to the degree-56 coefficient. The exact offset controls give \(1/8\) for each unit offset about the stationary phase. The existing degree-55 selector guarantees an \(O(\eta^{28})\) deficit about \(Y_{27}\) of at least \(\eta^{28}\). Since \(a_{28}>0\), that targeting forces a positive degree-56 phase penalty. Degree-56 attainment remains open at the required \(y_{\rm end}=Y_{28}+o(\eta^{28})\) accuracy on a winning native suffix. The stronger accuracy \(O(\eta^{29})\) suffices for an \(O(\eta^{57})\) loss remainder. [Archived phase guarantee](../../sshx-r652-frontier-reconcile.XHR4eBxz/c55-proof-recovery/PROOF.md#terminal-phase-selection)

## Uniform lower bound

The archived row estimates extend to 55 rows on \(R=2^{-16}\) since \(3/32+110R<1/8\), \(110R<1/32\), and \(5R<1/2\). They give \(|G_w|<3\), convexity near zero and a prepend bound \(16\cdot31^j|\eta|^{j+2}\) for a parent of length \(j\). For a first loss at depth \(r\) in degree \(r+1\), sharing \(r-2\) trailing rows bounds the quotient error from the Taylor tail by \(128\cdot31^{r-2}R^{-2}\eta\). Extension to depth 55 adds at most \(64\cdot31^r\eta\) to that error when \(r<55\). The largest error divided by its gap at the stated cutoff is \(2048/67797<1/2\), at \(r=55\). The depth-55 degree-57 comparisons share 54 trailing rows, so the quotient error is at most \(64\cdot31^{54}R^{-2}\eta\), below half either gap on this interval. [Analytic estimates](../../sshx-r650-depth807-and-native.wKR4n6kA/c54-uniform/PROOF.md#analytic-estimates-at-depth-53)

The verifier rechecks the 576 states, 36,864 transitions, 1,136 signed incompatible cases, the short-word, incompatible-terminal and distant-phase floors, and the real row derivative caps \(2,1,1,2\) at depth 55. For all remaining words, match their last 55 rows to a pure inlet at the actual terminal \(z\). If \(M_i,Z_i\) are the suprema of scaled mass and phase differences after cut \(i\), then \(Z_i\le55\eta^2 M_i+110\eta Z_i\). Hence \(Z_i\le110\eta^2M_i\) and \(M_{i+1}\le3\eta M_i\), with \(M_0\le3\). The physical discrepancy is at most \(9\cdot3^{55}\eta^{57}\). Convexity and the ranking give \(F_w\ge G_w\ge G_{0s}\), and the Taylor tail is bounded by \(6R^{-57}\eta^{57}\). At zero defect the bound follows from \(B^3=8B\) and \(P_{56}(0)=0\). [Physical transfer](../../sshx-r650-depth807-and-native.wKR4n6kA/c54-uniform/PROOF.md#transfer-to-every-physical-word) · [Exact margins](exact-c56.json)

## Reproduction

Run the verifier with Python 3.11 and bytecode writes disabled, then compare stdout with exact-c56.json.

~~~sh
/usr/bin/python3 -B verify_c56.py | cmp - exact-c56.json
~~~

The output records SHA-256 digests of the two prior result records and the exact inputs. The initial omitted-phase control tried to encode the rational \(a_{28}\) in a dyadic series. The corrected verifier uses dyadic unit offsets and computes the omitted-term penalty from the exact rational curvature formula.
