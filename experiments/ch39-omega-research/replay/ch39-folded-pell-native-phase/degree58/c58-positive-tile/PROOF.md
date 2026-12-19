# Chapter 39 positive native witness through degree 58

Fix the 64-address model at revision \(\mathtt{33b070763fe518b562f133e8d4abe9b2ea54f734}\), seed \(ww^{\mathsf T}/10\) with \(w=(2,1,1,-2)^{\mathsf T}\), reader \(B=ZZ+ZX+XZ-XX\), and retention \(1-\eta\). For every sufficiently small real \(\eta>0\), the construction below gives a finite chronological native word with \(n\eta<92/3\) and \(S>0\). Uniformly as \(\eta\downarrow0\),
\[
D_+=1-S/(2\sqrt2)=D_{\rm abs}=1-|S|/(2\sqrt2)=P_{58}(\eta)+O(\eta^{59}),
\qquad
[\eta^{58}]P_{58}=\frac{4722541931852681611495824711233865609168746277957891025481819655738015}{2^{169}}.
\]
The bank construction itself has \(n\eta<153/5\). The separating jet gives the matching all-word lower bound on its stated interval. [Separating jet](inputs/sshx-r657-portable-boundaries.oDCY95ku/c58-separating-jet/PROOF.md) · [Exact witness certificate](certificate.json)

## Attachment, counts, and earlier stages

Put \(a=(10)^{27}21\) and \(r=0a\) in chronological row notation. In address notation set \(A=(0,10)\), \(F=(1,26)\), \(J=(8,0,1,58)\), and \(J'=(11,16,11,16)\). Use \(\mathcal A=A[0]^3[8]^{54}[1,37]\), with \(00000a\) as its 61 rows, \(r\) as the last 57, and \(0r\) as the last 58. Its entering lag from row \(0\) is \(-49\). Exact multiplication gives its reader pullback \(+B\). Every prefix block below returns the frame to identity. The physical invariant \(U>0,\ V>|T|\) thus gives \(S/(2\sqrt2)=(U+V)/2>0\). [Frame and physical invariant](inputs/sshx-r656-forward-models.3kzpVUKf/c57-positive/PROOF.md#native-word-and-exact-duration)

Use the degree-57 word counts. With \(c=1-\eta,\ H=\log(4/3),\ \ell=\log((1-\eta/2)/c),\ \Delta=2\ell+\log c\), set
\[
\begin{gathered}
Q=\lfloor H/\ell\rfloor,\quad \theta=H/\ell-Q,\quad X=(4+\theta)\ell/\Delta,\quad k=\lfloor X\rfloor,\\
m=k+((61-Q-k)\bmod2),\quad n=Q-4+3m,\quad
N=\lfloor5/(8\eta)\rfloor,\quad K=\lfloor1/(68\eta)\rfloor .
\end{gathered}
\]
Split \(m-7\) into one odd part when odd and into \(1,m-8\) otherwise. Append the odd clusters \([11]A^{(b-1)/2}[16]\) for these parts \(b\). With \(p\) parts let \(2h=n-m-74-p-8N-136K\). The coarse block is \(A(JA)^g(J'A)^{3-g}A^{h-j}F^j\) for \(0\le g\le3,\ 0\le j\le h\). Append \(N\) medium blocks \(AFAF\) or \(AAFF\), \(K\) fine slots, and \(\mathcal A\). Each fine slot has 136 addresses, 104 row zeros, 32 row ones, and lag eight. The new slot choices have these same data, so the inherited parity, length and center formulas apply also at floor switches. In particular \(n\eta\le30+2H-\eta/2<153/5\).

Use target \(\mathcal T=Y_{29}(\eta)-\eta^{30}\), with \(Y_{29}\) the degree-29 truncation of the pure stationary terminal phase \(y_*=\log(V_*/U_*)\) on \(r\). Its degree-29 coefficient is \(736839821802076641151737173897/2^{81}\). Fix bank 24 at its lower settings and run the inherited stages through bank 23 at \(\mathcal T\), with coarse and medium at \(\mathcal T-\eta^4/64\).

The coarse lag is \(2h-4j+8+g+8K-49\). Its endpoints straddle the \(O(\eta^3)\) target with order-\(\eta^2\) margins. The new slots preserve the \(01000\) guard at the medium successor cut and the nine zero rows at mixed fine cuts, including the attachment. The medium step and span are \(\eta^4/4+O(\eta^5)\) and \(5\eta^3/32+O(\eta^4)\). At mixed fine cuts exact full-normalization jets through degree five give \(O(\eta^5)\) variation per slot. Higher-bank reservations occupy \(O(\eta^{-2/3})=o(K)\) slots, so their endpoint effect is \(O(\eta^{13/3})\) and the ordinary span is at least \((16/51-o(1))\eta^4\). This covers the medium deficit of at most \((17/64+O(\eta))\eta^4\).

After medium, \(y_{\rm end}=O(\eta^3)\) uniformly in the fine settings by their total \(O(K\eta^5)\) variation. At a cut \(\beta\) rows into slot \(i\), backward counting gives
\[
x_i=y_{\rm end}-[136(K-i)-\beta+60]\ell-\log c+O((K-i+1)\eta^3)
=-1+i/K+O(\eta).
\]
The attachment and inherited right-edge cuts give the same right-edge signs. The new anchor is separated from every inherited interior anchor and both edges. Each earlier local comparison has its original guards and a common continuation of length \(O(\eta^{-1})\) with uniform chart bounds. These are the inherited bracket hypotheses. Their conclusion through bank 23 is \(0\le\mathcal T-y_{\rm end}=O(\eta^{29})\). [Earlier phase brackets](inputs/sshx-r656-forward-models.3kzpVUKf/c57-positive/PROOF.md#terminal-phase-selection-on-the-61-address-word) · [Uniform compact chart and continuation](inputs/sshx-r656-forward-models.3kzpVUKf/c57-positive/inputs/c57-ranking/inputs/c56-positive/inputs/r652/sources/sshx-r649-coherent-order-and-depth805.Rmx069aY/pell-c53-positive/inputs/prior/R612-brackets.md#uniform-compact-chart-and-count-switches)

## Bank 24

Use \(U_0=A^{28}F^{32}A^8,\ V_0=A^8F^{32}A^{28}\), with cuts 16 rows into a successor of the same size. The four ordered seams have at least 33 common trailing zeros. On a matched cut these rows put the physical mass \(\mu=(b,q,T)\) within \(O(\eta^{35})\) of the pure-inlet mass graph. The derivative of phase in mass is \(O(\eta)\), so a fixed tile tracks the graph's scalar maps to \(O(\eta^{36})\). At the common successor cut with phase gap \(d_y\), the mass gap is \(O(\eta^{35}+\eta^2|d_y|)\) by the graph's \(O(\eta^2)\) phase derivative. The uniform continuation estimate then changes the gap by \(O(\eta^{36}+\eta^2|d_y|)\).

The fully normalized cross-axis polynomial of the guarded comparison is \(160\rho(1-\rho)\eta^5+O(\eta^6)\) with \(\rho=V_{\rm in}^2/2\) at the pure inlet. At zero defect the normalized axis factors are one and \(\rho(1-\rho)=\operatorname{sech}^2(x)/4\). Thus the scalar phase gain is \(\eta^5 f(x)+O(\eta^6)\) with \(f(x)=40\operatorname{sech}^2 x\). All Taylor estimates hold in every fixed smooth norm by analyticity of the graph and maps on the compact phase neighborhood. Both maps translate by \(136\ell+O(\eta^3)\) with derivative \(1+O(\eta^3)\) there. [Exact slot comparisons](certificate.json)

Set \(U_{j+1}=U_jV_j,\ V_{j+1}=V_jU_j\) chronologically and reuse the labels for their scalar maps. For \(D_j=V_j-U_j\) the next difference is
\[
D_{j+1}=U_j\circ(U_j+D_j)-U_j\circ U_j-D_j\circ U_j
=-2^j68\eta D'_j+O(\eta^2\|D_j\|_{C^{k+2}})
\]
in \(C^k\). The first two terms give \(D_j+O(\eta^3\|D_j\|_{C^{k+2}})\). In the last term the translation is \(2^j68\eta+O(\eta^2)\). Induction up to the fixed order 24 gives
\[
D_j=(-1)^j2^{j(j-1)/2}68^j\eta^{j+5}f^{(j)}(x)+O(\eta^{j+6}).
\]
For \(t=\tanh x\), set \(L_0=1,\ L_{j+1}=((1-t^2)L_j)'\), so \(f^{(j)}(x)=40(1-t^2)L_j(t)\). The bracket \((-948,-947)/10000\) gives signs \(-,+\) for \(L_{24}\) and a strictly positive rational lower bound for \(L_{25}\). The derivative of \(f^{(24)}\) is therefore positive throughout the bracket in \(x\). This isolates a simple anchor \(x_{24}\in(-1,0)\), disjoint from all earlier anchors. Put \(i_{24}=\lfloor K(1+x_{24})\rfloor\). At slot \(i_{24}+d\) the cut is at \(x=x_{24}+68d\eta+O(\eta+d\eta^2)\). Thus the switch \(U_{24}\to V_{24}\) gives terminal gain
\[
a_{24}d\eta^{30}+O(\eta^{30}+d\eta^{31}+d^2\eta^{31}),
\qquad a_{24}=2^{276}68^{25}f^{(25)}(x_{24})>0.
\]
The tracking and common-continuation error fits this bound uniformly over all other tile settings.

Both tiles have \(M=2^{24}\) slots. Reserve half-open windows \([i_{24}+B,i_{24}+2B)\) for \(B_0=\lfloor\eta^{-2/3}\rfloor\) and its floor halvings down to the last \(B\ge D\), where \(D\ge32M\) is a sufficiently large fixed integer. Put a \(U_0\) entry guard, \(\lfloor(B-2)/M\rfloor\) tiles initially set to \(U_{24}\), a \(U_0\) successor guard, and \(U_0\) in spares. The windows are disjoint and lie within the strip for small \(\eta\) since \(B_0=o(K)\). There are at least \(B/(2M)\) tiles, starting at offsets \(B<d<2B\). The relative gain error is \(O(1/d+\eta+d\eta)\) and is at most \(1/2\) by increasing \(D\) and reducing the cutoff. Each step is between \(a_{24}B\eta^{30}/2\) and \(3a_{24}B\eta^{30}\). The initial span is at least \(a_{24}B_0^2\eta^{30}/(4M)=\Omega(\eta^{86/3})\), covering the incoming \(O(\eta^{29})\) deficit. Each successive span covers the preceding step since \(B'=\lfloor B/2\rfloor\ge D\) implies \(B'^2>12M(2B'+1)\ge12MB\).

Switch chronologically at each radius and keep an exact hit or the predecessor of the first weak crossing. The final radius is below \(2D\). This word satisfies
\[
\eta^{30}\le Y_{29}(\eta)-y_{\rm end}\le (1+6a_{24}D)\eta^{30}.
\]
The certificate includes the anchor signs, signed tile moments, guarded phase jet, and reservation geometry at exact input \(\eta=2^{-60}\). [Bank certificate](certificate.json)

For an interval name of \(\eta\), the included selector refines to \(0<\eta_-\le\eta_+<1\) with \((153/5)\eta_+/\eta_-<92/3\). It enumerates identity prefixes followed by \(\mathcal A\) up to total length \(\lfloor (153/5)/\eta_-\rfloor\). Outward rational row and log propagation enclose \(y_{\rm end}-Y_{29}\) with width at most \(\eta_-^{30}/2\) for each candidate. Each refinement terminates by continuity and strict positivity of the trace and axes for a finite word. Choosing the least upper bound on the absolute phase error, with ties broken in enumeration order, bounds the selected error by \(C_{\rm sel}\eta^{30}\), where \(C_{\rm sel}=1+6a_{24}D+1/2\), since the bank-selected word is a candidate. This selector has \(n\eta<92/3\) and handles real inputs at floor or target equalities. [Selector](select_c58.py)

## Physical mass and phase terms

Let \(F_r(\eta,y)\) be the pure-inlet loss on \(r\) with terminal phase matched to \(y\), and \(G_r(\eta)=F_r(\eta,y_*)\) its stationary value. Match at terminal \(z=\tanh(y_{\rm end}/2)\) and write \(x=(b,q,T)/\eta^2\) for the scaled mass. The rational derivative caps on \(|z|\le2^{-12},\ \|\eta x\|_\infty\le2^{-12}\) apply for length \(L=57\) or \(58\), using \(\eta\le2^{-19}\), \(|z_{\rm end}|\le2^{-13}\), and backward phase drift. For the mass and phase suprema \(M_i,Z_i\) from cut \(i\) onward, backward phase summation gives \(Z_i\le L\eta^2 M_i+2L\eta Z_i\le L\eta^2 M_i+Z_i/2\). The mass recurrence then gives \(M_{i+1}\le3\eta M_i\), and \(M_0\le3\). The loss \(1-(1-2b-q)/\sqrt{1+z^2}\) has total mass weight at most three, giving error at most \(9\cdot3^L\eta^{L+2}\) at equal exit phase.

The predecessor of \(r\) is side \(0\), which produces scaled mass \((1/64,3/16,1/4)+O(\eta)\) since each phase in this fixed tail is \(O(\eta)\) and the entering physical mass is \(O(\eta^2)\). At a side of sign \(e\) the leading scaled mass contrast map is \(\eta(b/4,q/2+eT/4,eq/2+T/2)\). At a center it is \(\eta(b/2,0,0)\). The matched phase gap at cut \(i\) is \(O(\eta^{i+2})\), one order above the leading mass update. The 56 side rows multiply the leading \(b\) contrast by \(4^{-56}\). The center multiplies by \(1/2\) and erases the leading \(q,T\). The terminal loss weights \(b\) by \(2+O(\eta^2)\), hence
\[
D_+-F_r(\eta,y_{\rm end})=2^{-118}\eta^{59}+O(\eta^{60}).
\]
Matching through \(a\) gives the physical term \(2^{-116}\eta^{58}\) by the same calculation with 55 sides. This is the difference between the degree-58 coefficients of \(G_a\) and \(P_{58}\). Exact mixed-inlet matching through \(r\) gives the \(2^{-118}\) coefficient and agrees through degree 59 with the stationary jet on \(0r\).

The analytic radius \(R=2^{-16}\) satisfies \(2LR<1/32\) and \(3/32+2LR<1/8\) for both lengths. Use the inherited \(|y_*|<1/8,\ |G_r|<3\), and \(|\partial_y^2F_r|\le1\) near the real stationary branch. For \(\eta\le R/2\) the stationary phase tail is bounded by \(R^{-30}\eta^{30}/4\). The selected phase penalty therefore has bound \(\frac12(C_{\rm sel}+R^{-30}/4)^2\eta^{60}\). The zero-defect curvature is \(1/4\), from \(F_r(0,y)=1-(1+\tanh^2(y/2))^{-1/2}=y^2/8+O(y^4)\). For bounded \(\lambda=(y_{\rm end}-Y_{29})/\eta^{29}\) this gives \(\lambda^2\eta^{58}/8+O(\eta^{59})\). For the selected scaling \(\delta=(y_{\rm end}-Y_{29})/\eta^{30}\), the first possible phase term is \((\delta-c_{30})^2\eta^{60}/8+O(\eta^{61})\), where \(c_{30}\) is the stationary coefficient of degree 30. The exact \(1/8\) penalties for both signs of the unit offset at degrees 29 and 30 agree in two recurrences. [Analytic and transfer estimates](inputs/sshx-r657-portable-boundaries.oDCY95ku/c58-separating-jet/PROOF.md#rational-separation-and-all-word-lower-bound) · [Exact loss and phase controls](certificate.json)

These bounds give the degree-58 witness and the more precise native degree-59 term \(([\eta^{59}]G_r+2^{-118})\eta^{59}\). In fact the stationary jet on \(0r\) has that coefficient and gives the same critical phase through degree 30. Using \(0r\) with the explicit depth-58 mass bound, Taylor bound, and phase bound yields an order-\(\eta^{60}\) remainder with constant \(9\cdot3^{58}+6R^{-60}+\frac12(C_{\rm sel}+R^{-30}/4)^2\).

## Exact replay

Run the following command from the task directory.
~~~
python3 -B replay.py
~~~
Python 3.11 and GNU coreutils suffice. The replay checks the byte copies in the input manifest and compares the separating jet, degree-57 witness, and new witness certificates byte for byte. For the separating jet it rebinds the archived input root in memory and retains its original provenance labels for the comparison.

The saved evidence includes exact argv, exit codes, and raw stdout and stderr. Initial checker runs exposed a negative-anchor call to the positive log enclosure, an oversized rational in the selector smoke fixture, and an enclosure-width assertion tighter than that fixture supported. The final checker uses reciprocal log bounds and a dyadic synthetic target with an exact enclosure-width bound. The replay covers the native frames, slot guards, phase and loss jets, anchor, tile moments, counts, reservation geometry, and a finite selector smoke test at \(\eta=1/2\) with that synthetic target. The full bank walk uses the proven uniform gains with an implicit sufficiently small cutoff. [Replay](replay.py) · [Input hashes](exact-inputs.sha256) · [Execution evidence](replay-evidence/)
