# Chapter 39 positive native finite-word witness through degree 57

Fix the definite-sheet seed \(ww^{\mathsf T}/10\), \(w=(2,1,1,-2)^{\mathsf T}\), reader \(B=ZZ+ZX+XZ-XX\), and retention \(1-\eta\) in the 64-address model at revision \(\mathtt{33b070763fe518b562f133e8d4abe9b2ea54f734}\). For every sufficiently small real \(\eta>0\), there is a finite native word of length \(n\) with \(n\eta<153/5<92/3\) and \(S>0\). Its losses satisfy
\[
D_+=1-\frac{S}{2\sqrt2}
=D_{\rm abs}=1-\frac{|S|}{2\sqrt2}
=P_{57}(\eta)+O(\eta^{58}),
\qquad
[\eta^{57}]P_{57}
=\frac{293321892840666590942588660561428363556539750497189673762795201958333}{2^{167}}.
\]
The error is uniform in \(\eta\) and the cutoff for phase selection is implicit. The witness uses the 61-address attachment, whose last 56 rows are the strict pure minimizer \(a=(10)^{27}21\). The complete rational polynomial and the terminal phase coefficients are in the certificate. [Ranking](inputs/c57-ranking/PROOF.md) · [Exact witness certificate](certificate.json)

## Native word and exact duration

Let \(A=(0,10)\), \(F=(1,26)\), \(J=(8,0,1,58)\), and \(J'=(11,16,11,16)\). The attachment is
\[
\mathcal A=A[0]^3[8]^{54}[1,37],
\]
where brackets denote a repeated address. Its trace is \(00000(10)^{27}21\), with 60 side rows, one center, and entering lag \(-49\) from row \(0\). The predecessor of \(a\) is row \(0\). Exact chronological multiplication of the addressed gates on the left gives the doubled terminal matrix
\[
\begin{pmatrix}
1&1&-1&-1\\
1&1&1&1\\
-1&1&1&-1\\
-1&1&-1&1
\end{pmatrix},
\]
whose reader pullback is \(+B\) after dividing the matrix by two. The certificate lists every frame step. The four-address entry cut has row trace \(0000\) and a common product for all identity-return prefixes. Each primitive \(A,F,J,J'\) returns to identity with trace \(00,10,2200,2020\), respectively. An odd cluster \([11]A^{(b-1)/2}[16]\) returns to identity with trace \(2^b0\), since \(A\) loops with rows \(22\) at the frame reached after address 11. Every medium or fine block also returns to identity. Thus the chosen word has the attachment's terminal frame, and the physical invariant \(U>0,\ V>|T|\) gives \(S/(2\sqrt2)=(U+V)/2>0\). [Native checks](certificate.json) · [Physical invariant](inputs/c57-ranking/inputs/c56-uniform/PROOF.md#physical-gates-and-transfer)

Set \(H=\log(4/3)\), \(c=1-\eta\), \(\ell=\log((1-\eta/2)/c)\), \(\Delta=2\ell+\log c=\log(1+\eta^2/(4c))\), and
\[
\begin{aligned}
Q&=\lfloor H/\ell\rfloor,& \theta&=H/\ell-Q,& X&=(4+\theta)\ell/\Delta,& k&=\lfloor X\rfloor,\\
m&=k+((61-Q-k)\bmod2),& n&=Q-4+3m,&
N&=\lfloor5/(8\eta)\rfloor,& K&=\lfloor1/(68\eta)\rfloor.
\end{aligned}
\]
Split \(m-7\) into a single odd part when odd and into \(1,m-8\) otherwise. Place the corresponding odd clusters first. With \(p\) clusters put
\[
2h=n-m-74-p-8N-136K.
\]
Append \(A(JA)^g(J'A)^{3-g}A^{h-j}F^j\) for \(0\le g\le3,\ 0\le j\le h\), then \(N\) medium blocks \(AFAF\) or \(AAFF\), \(K\) fine slots, and \(\mathcal A\). Fine slots of size \(d\) use \(A^{36-d}F^{32}A^d\) or \(A^dF^{32}A^{36-d}\), with the inherited size assignments \(2\le d\le7\). All fine choices have length 136, with 104 zero rows, 32 one rows, and lag eight.

The lengths sum to \((m-7+p)+(20+2h)+8N+136K+61=n\). The center counts sum to \(m-7+6+1=m\). The formula makes \(n\) odd, and \(p\equiv m-7\pmod 2\) makes \(2h\) even. Uniformly in the cell \(\theta\in[0,1)\), \(m\eta=8+2\theta+O(\eta)\) and \(2h\eta=2H+9+4\theta+O(\eta)\). This gives positive cluster sizes and free rows at small \(\eta\). The exact parity and floor formulas give \(|m-X|\le1\). Using \(\eta/2\le\ell\le\eta/(2c)\) and \(\log(1+t)\ge t/(1+t)\) gives \(Q\eta\le2H-\theta\eta\) and \(\ell/\Delta\le2/\eta+\eta/(2c)\). For \(0<\eta\le1/16\) with valid counts,
\[
 n\eta\le30+2H-\eta+\frac{15\eta^2}{2c}
 \le30+2H-\eta/2<153/5.
\]
Here \(H<3/10\) follows from a rational log enclosure. The count replay includes four fully traced coarse settings at \(\eta=1/137\), probes across the simultaneous floor change of \(N,K,\lfloor\eta^{-2/3}\rfloor\) at \(136^{-6}\), and counts at \(2^{-60}\). [Count formulas](verify_c57_positive.py) · [Exact count probes](certificate.json)

## Terminal phase selection on the 61-address word

Let \(y=\log(V/U)\), and let \(Y_{28}\) be the degree-28 Taylor polynomial of the pure stationary terminal phase for \(a\). Its first three coefficients vanish. Use \(\mathcal T=Y_{28}-\eta^{29}\) with the archived phase stages through bank 23. The real compact chart and continuation estimates apply because the per-row drift is bounded by \(-\log c\) and \(n\eta<153/5\). For a common continuation of \(O(\eta^{-1})\) rows, an entering phase gap \(d_y\) changes by \(O(\eta\|\delta\mu\|+\eta^2|d_y|)\), where \(\mu=(b,q,T)\). At a fixed guard of \(q_0\) matching rows the physical mass at equal exit phase differs from the pure mass graph by \(O(\eta^{q_0+2})\). These comparisons are uniform over the allowed settings. [Compact and common continuation](inputs/c57-ranking/inputs/c56-positive/inputs/r652/sources/sshx-r649-coherent-order-and-depth805.Rmx069aY/pell-c53-positive/inputs/prior/R612-brackets.md#uniform-compact-chart-and-count-switches)

The nominal phase is \(\Delta(m-X)\). The actual coarse lag is \(2h-4j+8+g+8K-49\). The leading lag contribution to \(y\) is \(\eta^3/8\) times the lag, with uniform \(O(\eta^3)\) total error since the per-row error is \(O(\eta^4)\). In units of \(\eta^2/8\), the high endpoint has lower bound \(2H+7+2/17+O(\eta)\), and the low endpoint has upper bound \(-2H-7+2/17+O(\eta)\). The new attachment changes its own lag by \(-2\) relative to the 59-address word and reduces \(2h\) by two. Both endpoint signs persist against the \(O(\eta^3)\) target. The local coarse replacements and their common trailing zeros still give an ascending step \(\eta^3/8+O(\eta^4)\) in reverse order of \(4j+3-g\), including the carry when \(j\) changes. The medium successor cut has the five-row guard \(01000\), giving step \(\eta^4/4+O(\eta^5)\) and span \(5\eta^3/32+O(\eta^4)\). Using \(\mathcal T-\eta^4/64\) in both stages gives a deficit to \(\mathcal T\) between \(\eta^4/64\) and \((17/64+O(\eta))\eta^4\). [Inherited coarse and medium comparisons](inputs/c57-ranking/inputs/c56-positive/inputs/r652/sources/sshx-r649-coherent-order-and-depth805.Rmx069aY/pell-c53-positive/inputs/r648-positive/PROOF.md#chronological-native-word-and-inherited-brackets)

Every mixed fine-slot seam has the nine-row common zero guard, including the final cut four addresses into \(\mathcal A\). The full-normalization mixed slot comparisons agree below degree five, so the \(O(\eta^{-2/3})=o(K)\) reservations leave ordinary span at least \((16/51-o(1))\eta^4\), strictly above the medium deficit. After medium the terminal phase is \(O(\eta^3)\) for every fine configuration by the \(O(K\eta^5)\) bound on fine variation. At a cut \(\beta\) rows into slot \(i\), count backward using the 60 attachment sides and one center to obtain
\[
 x_i=y_{\rm end}-[136(K-i)-\beta+60]\ell-\log c+O((K-i+1)\eta^3)
     =-1+i/K+O(\eta).
\]
At the right edge the distance coefficient \(68(K-i)-\beta/2+29\) increases by one relative to the 59-address construction and is at least 90 for the cuts used here. This preserves the inherited right-edge signs. The interior grid still places each bank at its original, separated anchor up to \(O(\eta)\). Thus the archived comparisons through bank 22 leave \(0\le\mathcal T-y_{\rm end}=O(\eta^{28})\) with bank 23 at its lower settings. [Inherited stages through bank 22](inputs/c57-ranking/inputs/c56-positive/PROOF.md#target-and-inherited-stages)

Bank 23 uses size-seven slots \(U_0=A^{29}F^{32}A^7\) and \(V_0=A^7F^{32}A^{29}\) at cuts 14 rows into a successor. The four ordered seams have at least 29 trailing zero rows. This gives cut mass error \(O(\eta^{31})\) at equal phase and scalar tracking error \(O(\eta^{32})\). Their leading scalar slot difference is \(\eta^5 f(x)\) with \(f(x)=44\operatorname{sech}^2x\), and each translates by \(68\eta+O(\eta^2)\). The chronological doubling \(U_{j+1}=U_jV_j,\ V_{j+1}=V_jU_j\) gives leading scalar difference \((-1)^j2^{j(j-1)/2}68^j\eta^{j+5}f^{(j)}(x)\) by Taylor expansion of the compositions. The archived rational bracket \(\tanh x_{23}\in(-1959,-1958)/10000\) isolates the root of \(f^{(23)}\) and gives \(f^{(24)}(x_{23})<0\). At a start \(d\) slots to the right of \(\lfloor K(1+x_{23})\rfloor\) the grid gives \(x=x_{23}+68d\eta+O(\eta+d\eta^2)\). The switch \(U_{23}\to V_{23}\) therefore gains
\[
 a_{23}d\eta^{29}+O(\eta^{29}+d\eta^{30}+d^2\eta^{30}),\qquad
 a_{23}=-2^{253}68^{24} f^{(24)}(x_{23})>0
\]
at the terminal cut, including the continuation error \(O(\eta^{32}+\eta^2|d_y|)\).

Use \(M=2^{23}\) slots per tile. In the half-open windows at offsets \([B,2B)\) for \(B=\lfloor\eta^{-2/3}\rfloor\) and its floor halvings, put one entry slot, \(\lfloor(B-2)/M\rfloor\) tiles and one successor slot, with either guard and all spare sites set to \(U_0\). Stop at the last radius \(B\ge D\) for fixed sufficiently large \(D\ge32M\). The disjoint windows stay within the strip and away from all earlier banks since \(\lfloor\eta^{-2/3}\rfloor=o(K)\). Every tile starts at \(B<d<2B\), and there are at least \(B/(2M)\) tiles. For sufficiently small \(\eta\) the relative error is at most \(1/2\), giving gains in \([a_{23}B\eta^{29}/2,3a_{23}B\eta^{29}]\). The initial span has order at least \(\eta^{83/3}\), which covers the incoming \(O(\eta^{28})\) deficit. Each next span covers the preceding maximum step since \(B'=\lfloor B/2\rfloor\ge D\) implies \(B'^2>12M(2B'+1)\ge12MB\). At each radius keep an exact hit or the predecessor of the first weak crossing. With the final radius less than \(2D\), the resulting word satisfies
\[
 \eta^{29}\le Y_{28}-y_{\rm end}\le C_{\rm phase}\eta^{29},
 \qquad C_{\rm phase}=1+6a_{23}D .
\]
All switches preserve identity return, counts, duration and the attachment. The archived bank-23 anchor, moments and slot traces replay exactly. [Bank 23](inputs/c57-ranking/inputs/c56-positive/PROOF.md#bank-23) · [Seams and bank parameters](certificate.json)

For an interval name of \(\eta\), the included selector enumerates identity prefixes followed by \(\mathcal A\) with total length at most \(\lfloor(153/5)/\eta_-\rfloor\), after obtaining an enclosure \([\eta_-,\eta_+]\) with \((153/5)\eta_+/\eta_-<92/3\). It outwardly encloses \(Y_{28}-y_{\rm end}\) for each candidate until the width is at most \(\eta_-^{29}/2\). The physical chart and positive norm give continuity for each finite word, so the precision search terminates. Among intervals with lower endpoint at least \(\eta_-^{29}/2\), it takes the word with least upper endpoint, using enumeration order at equality. The bank-selected word makes the feasible set nonempty and bounds the returned deficit by \((C_{\rm phase}+1/2)\eta^{29}\). The cap gives \(n\eta<92/3\) for this selector as well. [Interval-name selector](select_c57.py)

## Exact matched loss and physical correction

Let \(F_a(\eta,y)\) be the loss from the pure inlet whose exit phase through \(a\) equals \(y\). Let \(y_*(\eta)\) and \(G_a(\eta)=F_a(\eta,y_*)\) be its analytic stationary phase and value. The projective and trace-normalized recurrences independently give the same phase through degree 29 and the same stationary loss through degree 58. Newton iteration in each inlet variable gives a stationary residual \(O(\eta^{30})\), and the nonzero inlet Hessian makes the resulting loss error \(O(\eta^{60})\). The analytic matching proof applies with \(R=2^{-16}\) since \(112R<1/32,\ 3/32+112R<1/8,\ 5R<1/2\). The critical bounds \(|y_*|<1/8,\ |G_a|<3\) on the disk give, for \(\eta\le R/2\),
\[
 |y_*-Y_{28}|\le R^{-29}\eta^{29}/4,\qquad
 |G_a-P_{57}|\le 6R^{-58}\eta^{58}.
\]
At zero defect \(F_a(0,y)=1-(1+\tanh^2(y/2))^{-1/2}\), with curvature \(1/4\) at zero. The real curvature is bounded in absolute value by one near the branch. Thus \(y_{\rm end}=Y_{28}+O(\eta^{29})\) gives \(F_a(\eta,y_{\rm end})-G_a(\eta)=O(\eta^{58})\). A terminal offset \(\lambda\eta^{29}+O(\eta^{30})\) gives the leading excess \(\lambda^2\eta^{58}/8\). Exact Cayley controls for \(\lambda=\pm1\) reproduce that excess. Offsets of \(\pm\eta^{28}+O(\eta^{29})\) instead give \(1/8\) in degree 56, checking the need to control the phase through degree 28. [Analytic matching estimates](inputs/c57-ranking/inputs/c56-uniform/PROOF.md#analytic-matching-ordering-and-tail) · [Stationary jets and phase controls](certificate.json)

Match the physical and pure paths at terminal \(z=\tanh(y_{\rm end}/2)\). For \(x=(b,q,T)/\eta^2\) and small \(\eta\le2^{-19}\), the row drift and invariant place both paths in \(|z|\le\epsilon/2+56\eta<\epsilon\) and \(\|\eta x\|_\infty\le3\eta<\epsilon\), where \(\epsilon=2^{-12}\). The rational derivative caps give
\[
 \|\delta x_{i+1}\|_\infty\le2\eta\|\delta x_i\|_\infty+|\delta z_i|,
 \qquad
 |\delta z_{i+1}-\delta z_i|\le\eta^2\|\delta x_i\|_\infty+2\eta|\delta z_i|.
\]
With \(M_i,Z_i\) the two suprema on cuts from \(i\) onward, equal terminal phase yields \(Z_i\le56\eta^2 M_i+112\eta Z_i\le56\eta^2 M_i+Z_i/2\), so \(M_{i+1}\le3\eta M_i\), with \(M_0\le3\). The loss formula \(1-(1-2b-q)/\sqrt{1+z^2}\) bounds the equal-phase error by \(9\cdot3^{56}\eta^{58}\).

To compute its leading term, \(z_{\rm end}=O(\eta^3)\) implies \(z=O(\eta)\) at each fixed cut, including immediately before the attachment's row preceding \(a\). In the scaled row map \(x'=\Phi(\eta,\eta x,z)\), the derivative \(D_J\Phi(0,0,0)\), \(J=\eta x\), sends a mass contrast \((b,q,T)\) to \((b/4,q/2+eT/4,eq/2+T/2)\) at a side of sign \(e\), and to \((b/2,0,0)\) at the center. Since \(\delta z_i=O(\eta^{i+2})\), the leading term of \(\delta x_{i+1}\) is \(\eta D_J\Phi(0,0,0)\delta x_i\), with error \(O(\eta^{i+2})\). The immediately preceding side has leading scaled mass \(x=(1/64,3/16,1/4)+O(\eta)\) since its input has \(J=O(\eta)\) and \(z=O(\eta)\). Across \(a\) the 55 side rows multiply the leading \(b\) contrast by \(4^{-55}\), the penultimate center multiplies it by \(1/2\) and erases the leading \(q,T\), and the terminal loss weights \(b\) by \(2+O(\eta^2)\). Therefore
\[
 D_+-F_a(\eta,y_{\rm end})=2^{-116}\eta^{58}+O(\eta^{59}).
\]
The same calculation on its last 55 rows, preceded by row 1, gives \(2^{-114}\eta^{57}+O(\eta^{58})\). This degree-57 correction is exactly the gap between the pure critical polynomials at depths 55 and 56. The certificate recovers both corrections from exact mixed-inlet matching and reproduces the leading mass maps directly from the row recurrence. Combining the depth-56 physical, phase and Taylor estimates yields the asserted degree-57 witness. With the bounded phase displacement \(\lambda(\eta)=(y_{\rm end}-y_*)/\eta^{29}\), the degree-58 remainder is \((C_{58}^{\rm pure}+2^{-116}+\lambda(\eta)^2/8)\eta^{58}+O(\eta^{59})\). The selector bound allows the phase displacement to vary with the prefix. [Exact physical and phase probes](certificate.json)

## Reproduction

The work target holds a byte copy of the supplied ranking and its exact dependencies, including the pinned gate table, both series recurrences, and the archived phase construction. Python 3.11 and its standard library suffice.

~~~sh
set -o pipefail
sha256sum --check --strict evidence.sha256
python3 -B verify_c57_positive.py | cmp - certificate.json
(cd inputs/c57-ranking && python3 -B replay_c57.py | cmp - certificate.json)
(cd inputs/c57-ranking/inputs/c56-uniform && python3 -B verify.py | cmp - certificate.json)
(cd inputs/c57-ranking/inputs/c56-positive && python3 -B verify_c56_positive.py | cmp - certificate.json)
~~~

The selector smoke test uses a synthetic phase target at \(\eta=1/2\) and cap 61. The full bank-selected walk is established by the uniform phase brackets. The exact replay executes the attachment, seam and finite count probes, and both matched loss recurrences. The bank construction requires at least \(\lfloor\eta^{-2/3}\rfloor\ge 2^{28}\), already implying \(\eta\le2^{-42}\). [Verifier](verify_c57_positive.py) · [Evidence hashes](evidence.sha256)
