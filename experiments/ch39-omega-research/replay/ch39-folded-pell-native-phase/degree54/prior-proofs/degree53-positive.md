# Degree-53 positive finite native Pell witness

Use the definite-sheet seed \(ww^{\mathsf T}/10\), \(w=(2,1,1,-2)^{\mathsf T}\), the sheet-blind reader \(B=ZZ+ZX+XZ-XX\), the 64 zero-based addresses at revision \(\mathtt{33b070763fe518b562f133e8d4abe9b2ea54f734}\), and shared retention \(1-\eta\). For every sufficiently small real \(\eta>0\) there is a finite chronological addressed word of length \(n\), with \(n\eta<92/3\) and positive physical score \(S\), such that
\[
\begin{aligned}
 D_+=D_{\rm abs}
 &=P_{53}(\eta)+O(\eta^{54}),\\
 P_{53}(\eta)&=P_{52}(\eta)+C_{53}\eta^{53},\\
 C_{53}&=-\frac{28084286621780397499035815512965555072156035835819386004971721}{2^{155}} .
\end{aligned}
\]
Here \(D_+=1-S/(2\sqrt2)\) and \(D_{\rm abs}=1-|S|/(2\sqrt2)\). At the selected word, \(y=\log(V/U)\) satisfies \(\eta^{27}\le Y_{26}-y\le C_{\rm phase}\eta^{27}\). The cutoff is implicit. The phase and loss constants are uniform in the real defect, including simultaneous floor and parity carries. [Exact polynomial and phase vectors](coefficients.json) · [Pinned gate model](inputs/model/pinned.lean)

## R648 audit and exact coefficient

The two R648 positive and four R648 uniform receipts replay byte for byte with exit zero and empty stdin and stderr. The two prior manifests verify all 226 entries. The archived positive and uniform vectors agree at every degree through 52, with
\[
 C_{52}=\frac{9723409165890602875636530256178139966504854577275409720079183}{2^{153}},
 \qquad
 [\eta^{26}]Y_{26}=\frac{7454400711046907457258987}{2^{67}} .
\]
The R648 Cayley chart correctly uses \(z=\tanh(y/2)\) for the complex ranking and the real derivative caps. At zero defect the respective loss curvatures in \(z\) and \(y\) are \(1\) and \(1/4\). The matched depth-51 physical discrepancy has order \(53\). A degree-53 claim from that cut would require its leading mass contribution. At the actual terminal phase, the additional side row contributes exactly \(2^{-106}\eta^{53}+O(\eta^{54})\) relative to the depth-51 pure match. Indeed the difference of matched losses is analytically divisible by \(\eta^{53}\) by the R648 prepend estimate. The critical values give the leading coefficient at phase zero, and the selected phase is \(O(\eta^3)\). [R648 replay comparisons](audit52.json) · [R648 rank replay](audit52-ranks.json) · [R648 positive proof](inputs/r648-positive/PROOF.md) · [R648 uniform proof](inputs/r648-uniform/PROOF.md)

Write \(G_s\) for the analytic critical value of the pure plus inlet through row suffix \(s\), near terminal phase zero. For the exact recurrence use the pure inlet proportional to
\[
 (p,q,U,V,T)=(1+u^2,0,1-u^2-2u,1-u^2+2u,0).
\]
Here \(p,q\) are block traces, \(U,V\) are the scaled plus axes, and \(T\) is the scaled minus imbalance. On a side of sign \(e=(-1)^{\rm row}\) the pinch exchanges \(\eta(p-q)/2\) from \(p\) to \(q\), subtracts \(\eta(V-eT)/2\) from \(V\), adds \(e\eta(V-eT)/2\) to \(T\), and retains \(1-\eta\) of \(U\). A center retains \(p,q,U\) and multiplies \(V,T\) by \(1-\eta\). Square both blocks and divide by their total trace. In a fixed rotated plus basis the block is proportional to the matrix with diagonal \(p\pm(U+V)/2\) and off-diagonal \((V-U)/2\). This gives the unit-trace recurrence. An independent recurrence divides by the new \(U\) after each row and evaluates terminal trace only at the end.

Formal Newton with exact centered inlet differences in the first recurrence, and direct first and second inlet derivatives in the second, gives a stationary inlet through degree 27. Each slope vanishes through that degree. The zero-defect Hessians are \(4\) in the first chart and \(1/4\) in the projective ratio. Thus the analytic inlet differs by \(O(\eta^{28})\) and the critical loss computed at its truncation differs by \(O(\eta^{56})\). Reflection exchanges sides and negates \(T\), preserving loss and phase. [Exact recurrence and comparisons](exact53.py)

Set \(s_{51}=0(10)^{24}21\). Among the four degree-52 winners at depth 51, the free-first-side alternatives are higher than \(s_{51}\) and its reflection at degree 53 by \(g=41943037/2^{102}\). At depth 52, prepending either side to a member of the four adds \(2^{-106}\) to its degree-53 coefficient. Prepending a center adds \(2^{-104}\). All twelve children share \(P_{52}\) and the critical phase through \(Y_{26}\). Their degree-53 gaps and multiplicities are
\[
 (0,4),\quad (3/2^{106},2),\quad (g,4),\quad (g+3/2^{106},2).
\]
Both \(s=0s_{51}\) and \(s_{\rm strict}=1s_{51}\), with their reflections, lie in the least class. In particular the required coefficient is \([\eta^{53}]G_{s_{51}}+2^{-106}\). [Exact children and phase controls](coefficients.json)

## Addressed construction and phase bracket

Use the R648 attachment \(\mathcal A=A[0]^3[8]^{48}[1,37]\), with \(A=(0,10)\). It has 55 rows, row trace \(00000(10)^{24}21\), and hence the required last 52 rows \(s=00(10)^{24}21\). The prefixes below close to the identity and the doubled terminal product of \(\mathcal A\) pulls the reader back to \(+B\). The phase construction along the fixed seed preserves \(U>0\) and \(V>|T|\), so \(S/(2\sqrt2)=(U+V)/2>0\). [Address chronology, terminal frame and pullback](runs/phase53-final/stdout)

For the length and coarse counts set \(H=\log(4/3)\), \(c=1-\eta\), \(\ell=\log((1-\eta/2)/c)\), and \(\Delta=2\ell+\log c\). Form
\[
 Q=\lfloor H/\ell\rfloor,\quad \theta=H/\ell-Q,\quad
 X=(4+\theta)\ell/\Delta,\quad k=\lfloor X\rfloor,\quad
 m=k+((55-Q-k)\bmod2),\quad n=Q-4+3m.
\]
Use \(N=\lfloor5/(8\eta)\rfloor\) medium blocks and \(K=\lfloor1/(68\eta)\rfloor\) fine slots. Split \(m-7\) into its single odd part if odd, or \(1,m-8\) otherwise. For each part \(b\) use the identity-returning cluster \([11]A^{(b-1)/2}[16]\) with rows \(2^b0\). With \(p_{\rm cl}\) clusters set \(2h=n-m-14-54-p_{\rm cl}-8N-136K\). After the clusters use \(A(JA)^g(J'A)^{3-g}A^{h-j}F^j\) with \(F=(1,26)\), \(J=(8,0,1,58)\), \(J'=(11,16,11,16)\), \(0\le g\le3\), and \(0\le j\le h\). Then append the medium blocks, fine slots, and \(\mathcal A\). The identity-returning medium choices are \(AFAF,AAFF\). A size-\(a\) fine slot for \(a=2,\ldots,6\) uses \(A^{36-a}F^{32}A^a\) or \(A^aF^{32}A^{36-a}\). The counts are valid uniformly for small \(\eta\), using \(m\eta=8+2\theta+O(\eta)\), \(2h\eta=2H+9+4\theta+O(\eta)\), and the specified parity of \(m\). In particular \(|m-X|\le1\) at every real input, including exact ties. The archived count bounds give \(n\eta\le30+2H-\eta/2<92/3\) for \(\eta\le1/16\). [Count proof and native blocks](inputs/r648-positive/PROOF.md#chronological-native-word-and-inherited-brackets)

Retain the R648 target \(\mathcal T=Y_{26}-\eta^{27}\). Run the coarse and medium brackets at \(\mathcal T-\eta^4/64\) and the ordinary fine and higher banks at \(\mathcal T\). The coarse settings have ascending steps \(\eta^3/8+O(\eta^4)\) in reverse lag order. The medium steps are \(\eta^4/4+O(\eta^5)\), with span \(5\eta^3/32+O(\eta^4)\). After these stages the deficit to \(\mathcal T\) is between \(\eta^4/64\) and \((17/64+O(\eta))\eta^4\). The \(K-o(K)\) unreserved ordinary slots have span at least \((16/51-o(1))\eta^4\). The inherited brackets then leave \(O(\eta^{25})\) deficit after bank nineteen, with banks twenty and twenty-one initially at their lower settings. Using the same target and attachment puts all continuation and grid estimates inside their original hypotheses. [Earlier physical brackets](inputs/prior/R647-positive.md#phase-through-bank-nineteen) · [Common-row estimates](inputs/prior/R612-brackets.md#uniform-compact-chart-and-count-switches)

Banks twenty and twenty-one use guarded size-six slots and chronological swaps \(U_{j+1}=U_jV_j,\ V_{j+1}=V_jU_j\). At their 12-row cuts every applicable seam contains 25 common zero rows. Thus tracking scalar slot maps and continuing a tile switch to the terminal phase incur absolute errors of order at least 28, in addition to \(O(\eta^2)\) times its local phase difference. Their simple derivative roots have tanh brackets \((-1119,-1118)/10000\) and \((-2127,-2126)/10000\). They are separated from one another and from the earlier roots. At offset \(d\) to the right of the root grid cell, the upward switch is \(U_{20}\to V_{20}\) or \(V_{21}\to U_{21}\), respectively. Its leading gain is \(a_j d\eta^{j+6}\) with \(a_j=2^{j(j-1)/2}68^{j+1}f^{(j+1)}(x_j)>0\), \(f(x)=48\operatorname{sech}^2 x\). The relative error is \(O(1/d+\eta+d\eta)\). [Guard, root, signed moment and phase-jet replay](runs/audit52-phase/stdout)

For each such bank take half-open windows \([i_j+B,i_j+2B)\), \(i_j=\lfloor K(1+x_j)\rfloor\), with \(B=\lfloor\eta^{-2/3}\rfloor\) successively halved by integer floors down to a sufficiently large fixed cutoff \(D_j\ge32\cdot2^j\). Place an entry guard, \(\lfloor(B-2)/2^j\rfloor\) tiles and a successor guard in each window. Guard slots use the first size-six choice. The windows are disjoint and contain \(o(K)\) slots. For small \(\eta\), the gain per tile lies in \([a_jB\eta^{j+6}/2,3a_jB\eta^{j+6}]\), and the span is at least \(a_jB^2\eta^{j+6}/(4\cdot2^j)\). The first spans have respective orders \(\eta^{74/3}\) and \(\eta^{77/3}\), covering deficits \(O(\eta^{25})\) and \(O(\eta^{26})\). At the next radius \(B'=\lfloor B/2\rfloor\ge D_j\), \(B'^2>12\cdot2^j B\), so each new span exceeds the preceding maximum step.

For each ascending list keep an exact hit or the predecessor of the first weak crossing. If already at the target, keep the current word. The last radius in bank twenty-one is less than \(2D_{21}\). It follows that
\[
 \eta^{27}\le Y_{26}-y_{\rm end}\le (1+6a_{21}D_{21})\,\eta^{27}.
\]
This algorithm uses finite lists for each real input. The threshold and \(D_{21}\) come from the uniform estimates in the R648 proof. [R648 bank packing and phase bound](inputs/r648-positive/PROOF.md#banks-twenty-and-twenty-one)

There is also an interval-name selection that does not require effective exact equality tests or the numerical value of \(D_{21}\). Use \(H<3/10\), which follows by integrating \(1/(1+x)\le 1-x+x^2\) on \([0,1/3]\). Refine a positive rational enclosure \([\eta_-,\eta_+]\) until \((153/5)\eta_+/\eta_-<92/3\). Consider all words of length at most \(\lfloor153/(5\eta_-)\rfloor\) with an identity prefix followed by \(\mathcal A\). This finite list contains the constructed word and satisfies the strict duration bound. For each candidate compute an enclosure of \(Y_{26}-y_{\rm end}\) of width at most \(\eta_-^{27}/2\) and retain those with lower endpoint at least \(\eta_-^{27}/2\). The constructed word passes. Choose the retained candidate with smallest upper endpoint. Its deficit lies between \(\eta_-^{27}/2\) and \((C_{\rm phase}+1/2)\eta^{27}\), which suffices for the same loss estimate. The physical row maps, \(Y_{26}\) and the logarithm are evaluable to that precision for positive \(\eta\), using rational interval arithmetic and a finite number of rows. This enumeration gives a selection procedure for interval input. The explicit signed bound with lower endpoint \(\eta^{27}\) is for the bank construction above.

## Degree-53 physical transfer

At the depth-52 cut match a pure inlet to the actual terminal \(z\). The R648 complex estimates hold at depth \(52\) on the same defect disk \(R=2^{-16}\). The pure inlet lies within \(1/32\) of the matched terminal \(z\) for \(|z|\le1/16\) since \(3/32+104R<1/8\) and \(104R<1/32\). At the critical circle \(|z|=1/32\), the derivative perturbation is at most \(512R^2<1/64\), below the unperturbed derivative modulus. The match and critical point are simple and holomorphic. Both the pure reference and actual path have \(z=O(\eta)\) on the fixed suffix by the physical per-row phase drift. [Complex matching estimates](inputs/r648-uniform/PROOF.md#complex-matching-and-pointwise-ranking) · [Depth-52 box checks](runs/phase53-final/stdout)

On both real paths write \(x=(b,q,T)/\eta^2\). The real row caps give
\[
 \|\delta x_{i+1}\|_\infty\le2\eta\|\delta x_i\|_\infty+|\delta z_i|,
 \qquad
 |\delta z_{i+1}-\delta z_i|\le\eta^2\|\delta x_i\|_\infty+2\eta|\delta z_i|.
\]
For the suprema \(M_i,Z_i\) on the suffix after cut \(i\), equal terminal phase gives \(Z_i\le52\eta^2M_i+104\eta Z_i\), hence \(Z_i\le104\eta^2 M_i\) for \(\eta\le2^{-19}\). Every later mass discrepancy is bounded by \((2\eta+104\eta^2)M_i<3\eta M_i\). Consequently \(M_i=\|\delta x_i\|_\infty\) contracts by \(3\eta\) per row. The initial scaled gap is at most three. At equal terminal phase, the loss \(1-(1-2b-q)/\sqrt{1+z^2}\) has mass weight norm at most three. The total physical-to-pure loss discrepancy is at most \(9\cdot3^{52}\eta^{54}\).

The holomorphic critical phase \(y_*=2\operatorname{atanh}z_*\) has modulus below \(1/8\) on the defect disk. Thus \(|y_*-Y_{26}|\le \frac14 R^{-27}\eta^{27}\) for real \(0\le\eta\le R/2\). The real matched loss curvature in \(y\) has absolute value below one near the critical phase. Indeed the Cauchy derivative bounds give \(|F_z|<1/16,\ |F_{zz}|<2\) on the real critical interval and \(|z_y|,|z_{yy}|\le1/2\). Taylor expansion at criticality therefore bounds the phase discrepancy in loss by \(\tfrac12(C_{\rm phase}+\tfrac14 R^{-27})^2\eta^{54}\). Finally \(|G_s|<3\) on the disk, so its degree-53 Taylor tail is at most \(6R^{-54}\eta^{54}\). These estimates give the claimed uniform remainder for the bank construction. [Transfer constants](runs/phase53-final/stdout)

## Closure at the endpoint and at the next degree

At exactly \(\eta=0\) the moving-frame pure seed is unchanged by every row. The cumulative frame ranges over 576 products. Directly evaluating \(w^{\mathsf T}P^{\mathsf T}BPw/10\) for those \(P\) gives maximum signed and absolute score \(14/5\). The best loss is \(1-7/(5\sqrt2)>0\), even in the closure of the finite words at that fixed defect because the score set is finite. Along positive defects the witnesses tend to zero loss and use lengths of order \(1/\eta\). Thus zero loss belongs to the limit from positive defects. At any fixed sufficiently small positive defect, the audited all-word bound gives \(D_+,D_{\rm abs}\ge (7/64)\eta^2\), since \(P_{52}\) begins with \((7/32)\eta^2\). This bound also holds in the closure of the score set at that defect. The parameter range here uses \(0<\eta\), since physical retention is at most one. [Exact frame enumeration](runs/phase53-final/stdout)

The selected pure suffix is tied with \(s_{\rm strict}\) through degree 53, and has the higher degree-54 coefficient by \(67108861/2^{104}\). The actual depth-53 suffix \(0s\) adds \(2^{-108}\) to the selected depth-52 pure coefficient at degree 54. The depth-53 matched mass bound is \(9\cdot3^{53}\eta^{55}\), by the same box and absorption inequalities. For the actual words and the matching critical phase \(y_{*,0s}\) one therefore has
\[
 D-G_{s_{\rm strict}}
 = \left(\frac{67108861}{2^{104}}+2^{-108}\right)\eta^{54}
   +\frac{(y_{\rm end}-y_{*,0s})^2}{8}+O(\eta^{55}).
\]
The quadratic term uses the curvature \(1/4+O(\eta)\) in the \(y\) chart. This remainder is uniform even if the scaled order-27 displacement varies with the input. The exact controls check the offsets \(0,\pm\eta^{27}\) from \(Y_{26}\) and the critical correction
\[
 [\eta^{27}]Y_{27}=\frac{9883341900212854715607706715}{2^{76}}.
\]
These are next-order costs for this family. The global fixed-strength crossing remains open. [Exact degree-54 comparisons](coefficients.json)

## Replay

Run the two degree-53 certificates with fresh capture names.

~~~sh
python3 -B capture.py exact53-repeat exact53.py
python3 -B capture.py phase53-repeat phase53.py
~~~

The captures retain invocation, source and input hashes, stdin, stdout, stderr and exit. The R648 audit receipts reference the original preserved evidence and fresh copies of the outputs. All calculations here use standard-library Python and exact rational arithmetic. [Evidence hashes](evidence.sha256)
