# Degree-38 positive native Pell witness for trureturing-books #8453

Use the fixed Pell seed \((2,1,1,-2)/\sqrt{10}\), the reader \(B=ZZ+ZX+XZ-XX\), the 64-address alphabet pinned at \(\mathtt{33b070763fe518b562f133e8d4abe9b2ea54f734}\), and shared retention \(1-\eta\) before each normalized square. There exist \(C,\eta_0>0\) such that every real \(0<\eta<\eta_0\) admits a finite native word of length \(n<31/\eta\) with positive reader score and
\[
 |D_+-P_{38}(\eta)|=|D_{\rm abs}-P_{38}(\eta)|\le C\eta^{39},
 \qquad P_{38}=P_{37}+
 \frac{47874110822378326792163292602962895571851}{2^{111}}\eta^{38}.
\]
Here \(D_+=1-S/(2\sqrt2)\) and \(D_{\rm abs}=1-|S|/(2\sqrt2)\). This gives the asymptotic upper witness for both finite-word infima. The global fixed-retention crossing remains open. [Pinned model](inputs/pinned.lean) · [Full polynomial and exact replay](exact-run/stdout)

## Recentered loss and exact lift

For a chronological suffix \(s\), let \(F_s(\eta,y)\) denote the loss of a pure positive-plus inlet matched to terminal phase \(y=\log(V/U)\). At zero defect the terminal phase map is the identity. The local analytic inverse and the pure-ray loss give \(F_{s,yy}(0,0)=1/4\). Recompute the four winning R633 parents of length 36 and their twelve left extensions by a single row. The plus-half-trace and unit-trace recurrences agree on all sixteen centered jets through degree 38. The centers satisfy
\[
 a_{19}=-3581934069476467037/2^{54},\qquad
 Y_{19}=Y_{18}-4a_{19}\eta^{19},\qquad
 F_{s,y}(\eta,Y_{19})=a_{20}\eta^{20}+O(\eta^{21}),
 \quad a_{20}=-25673557152472516815/2^{56}.
\]
All sixteen jets extend \(P_{37}\), and the degree-38 recentering correction at \(Y_{19}\) is \(-2a_{19}^2\) in every case. The independent unit-trace recurrence matches \(Y_{20}=Y_{19}-4a_{20}\eta^{20}\), which has the same loss jet. In the plus-half-trace recurrence, matching \(Y_{19}\) through degree 19 gives phase error \(O(\eta^{20})\), so slope and curvature bound the loss error by \(O(\eta^{40})\). [R633 exact input](inputs/r633-exact.json) · [Exact slopes and both gauges](exact-run/stdout)

For \(e=y-Y_{19}=O(\eta^{19})\), Taylor expansion gives
\[
 F_s(\eta,Y_{19}+e)-F_s(\eta,Y_{19})=\tfrac18 e^2+O(\eta^{39}).
\]
The error terms are \(O(\eta^{20}|e|+\eta e^2+|e|^3)\). Within this phase band a remainder \(O(\eta^{39})\) therefore requires and is supplied by \(e=O(\eta^{39/2})\) for the selected matched suffix. R633's generic \(O(\eta^{19})\) bound remains of that order after moving the target to \(Y_{19}\). It allows \(e=\pm\eta^{19}\), and the exact shifted controls verify the \(+\eta^{38}/8\) penalty. Targeting \(Y_{18}\) itself also incurs the nonzero \(\,2a_{19}^2\eta^{38}\) penalty. Bank fourteen below guarantees \(e=O(\eta^{20})\). [Shifted jets](exact-run/stdout)

The degree-38 increments over the 36-row parent are \(2^{-76}\) for a prepended side and \(2^{-74}\) for a prepended center. The leading smaller-plus seed mass is \(\eta^2/64\) or \(\eta^2/16\), followed by 35 factors \(\eta/4\), one \(\eta/2\), and loss weight two. The center eliminates the leading difference in the minus mass. The twelve extensions have gaps \(0,3/2^{76},262141/2^{72},4194259/2^{76}\) with multiplicities \(4,2,4,2\). The full R633 attachment is in the third class. This ranks the stated extensions, as needed for the upper witness.

The pinned graph has 576 products reached by all 64 addresses. Backward viability with prescribed destination rows and terminal pullback \(+B\), and a forward search retaining least prefixes, agree on the least shortest lift of each winning suffix. Lengths in suffix order are \(38,39,38,39\). Choose \(\mathcal A=[0]^3[8]^{33}[1,37]\) with final 37 rows
\[
 \mathtt{0010101010101010101010101010101010120}.
\]
This attachment has 37 sides, one center and lag \(-30\) entering from row 0. All preceding blocks return to the identity. The positive chart \(U>0,\ V>|T|\) and the verified \(+B\) pullback give \(S/(2\sqrt2)=(U+V)/2>0\). [Graph and seed verification](inputs/r623_audit.py) · [Lift certificates](exact-run/stdout)

## Coarse counts and inherited tuning

Use \(Y_{19}-\eta^4/64\) for coarse and medium selection and \(Y_{19}\) for fine selection. Reserve all fourteen banks before coarse selection. With
\[
 H=\log(4/3),\quad \ell=\log((1-\eta/2)/(1-\eta)),\quad
 \Delta=\log(1+\eta^2/[4(1-\eta)]),\quad
 Q=\lfloor H/\ell\rfloor,\quad \theta=H/\ell-Q,
\]
set \(X=(4+\theta)\ell/\Delta,\ k=\lfloor X\rfloor,\ m=k+((38-Q-k)\bmod2)\) and \(n=Q-4+3m\). Let \(N=\lfloor5/(8\eta)\rfloor\), \(K=\lfloor1/(68\eta)\rfloor\). Partition \(m-7\) into either one positive odd cluster or the two odd clusters \(1,m-8\). With \(p\) clusters, \(2h=n-m-14-37-p-8N-136K\) is even and positive for small \(\eta\). Uniformly over \(0\le\theta<1\),
\[
 m\eta=8+2\theta+O(\eta),\qquad
 2h\eta=2H+9+4\theta+O(\eta),\qquad
 n\eta=2H+24+6\theta+O(\eta)<31.
\]
The nominal phase is \(\Delta(m-X)\), with \(|m-X|\le1\). The coarse lag \(2h-4j+8+g+8K-30\) decreases by one at each step, including the carry. The scaled endpoint bounds in units \(8y/\eta^2\) are \(2H+7+2/17+O(\eta)\) from below at the high end and \(-2H-7+2/17+O(\eta)\) from above at the low end. The medium span \((5/32+O(\eta))\eta^3\) covers each coarse increase \((1/8+O(\eta))\eta^3\). Taking the strict lower predecessors at the two weak crossings leaves a fine deficit in \([\eta^4/64,(17/64+o(1))\eta^4]\).

Every replacement slot has 136 sides and lag eight. The size-four slots have the inherited mixed four-address seams with all legacy slots. At most \(O(\eta^{-2/3})\) reserved positions affect the earlier fine span by \(O(\eta^{13/3})\), using the uniform \(O(\eta^5)\) substitution cost per slot. The available fine span remains at least \((16/51-o(1))\eta^4\). At cut \(\beta=4,6,8\) in slot \(i\) with \(K-i\ge1\), the leading backward coefficient \(68(K-i)-\beta/2+37/2-1\) is at least \(163/2\). The interior grid is \(x_i=-1+i/K+O(\eta)\). The later reservations are separated from the old anchors and occupy \(o(K)\) slots. The original cut signs and uniform physical gain estimates for banks one through thirteen apply with the new common continuation, yielding \(0\le Y_{19}-y_{\rm end}=O(\eta^{19})\) with bank fourteen still at its initial settings. The new target has the same \(O(\eta^3)\) size and leading term as \(Y_{18}\). The bounds use the exact floor and parity rules with bounded floor errors, including at cell changes, integer carries and simultaneous resets. [R633 uniform handoff](../../sshx-r633-finite-gates-and-depth804.x1jVD9tP/c37-positive-upper/PROOF.md) · [Count and reset replay](phase-replay/stdout)

## Fourteenth bank and seventeen common rows

Write \(A=(0,10)\) and \(F=(1,26)\), with traces \(00\) and \(10\) and identity return. Start with \(U_0=A^{32}F^{32}A^4,\ V_0=A^4F^{32}A^{32}\) and concatenate chronologically \(U_{j+1}=U_jV_j,\ V_{j+1}=V_jU_j\). For \(j=14\) there are \(M=16384\) slots, \(2228224\) rows and lag \(131072\) per tile. The guards before and after each run are \(U_0\). At a cut eight rows into a slot, each ordered size-four slot pair has eight identical addresses on each side of the boundary. The preceding physical row is also row 0, since the final \(F\) in \(U_0\) ends in row 0 and \(V_0\) has a longer final \(A\) run. The same seventeen physical rows apply at entry, at internal cuts, and eight rows into the actual trailing guard. The cumulative cut product is identity by the return of each slot and each \(A\). The four ordered guarded tile pairs, all mixed outer contacts, positive continuation, exact base jet probes and signed moments are in the replay. The moment at degree 14 is \(2^{91}14!\) and all earlier moments vanish. [Native seams and guards](phase-replay/stdout)

At this cut use the equal-terminal-phase graph formed by seventeen pure-start row-0 steps. Its scalar slot maps satisfy \(G(x)=x+68\eta+O_{C^r}(\eta^2)\) and \(G'=1+O_{C^r}(\eta^3)\) on the inherited compact phase strip. The phase dependence starts at order three because the side correction uses a factor \(O(\eta)\) times the \(O_{C^r}(\eta^2)\) minus-axis component. The analytic size-four slot law gives \(D_0=V_0-U_0=\eta^5 f_4+O_{C^r}(\eta^6)\) with \(f_4=56\operatorname{sech}^2 x\) for the scalar maps. Adding one earlier common row to the graph used at stage thirteen changes its equal-phase mass by \(O_{C^r}(\eta^{18})\) by matching through the sixteen common rows. It changes a fixed slot's phase by \(O_{C^r}(\eta^{19})\), so the degree-five law holds in the longer chart. [Analytic size-four law and compact transport](../../sshx-r630-order34-and-depth803.JOYcyBxA/c34-lower/PROOF.md#twelfth-stage-and-the-matching-upper-bound) · [Exact new-cut probes](phase-replay/stdout)

Writing \(D_j=V_j-U_j\) for the map gap, chronological concatenation gives \(D_{j+1}=U_j\circ V_j-V_j\circ U_j\). Taylor expansion about \(U_j\) and the leading translation \(2^j68\eta\) give \(-2^j68\eta D_j'\) with error \(O_{C^r}(\eta^2\|D_j\|_{C^{r+2}})\). One can start with sufficiently many derivatives on a larger compact because the recursion depth is fixed. Thus
\[
 D_{14}(x)=2^{91}68^{14}\eta^{19}f_4^{(14)}(x)+O_{C^r}(\eta^{20}).
\]
For each common block of seventeen rows, compare the physical masses with the pure-start graph at equal exit phase. The row bounds for mass gap \(m_i\) and phase gap \(\delta y_i\) are \(m_{i+1}=O(\eta m_i+\eta^2|\delta y_i|)\) and \(\delta y_{i+1}-\delta y_i=O(\eta m_i+\eta^3|\delta y_i|)\). Summing phase backward on the fixed block and absorbing gives a contraction \(O(\eta)\) per row from an initial \(O(\eta^2)\) mass gap. The graph error at each cut is \(O(\eta^{19})\). The phase tracking error over each slot and over the fixed number of slots in the tile is \(O(\eta^{20})\). At the successor cut the mass gap between the physical alternatives is \(O(\eta^{19}+\eta^2|\delta y|)\), with \(\delta y=O(\eta^{19})\). Over the remaining \(O(\eta^{-1})\) common rows, the geometric sum of mass errors and absorption of \(O(\eta^2)\) times the phase maximum give a net change \(O(\eta m_0+\eta^2|\delta y|)=O(\eta^{20})\). This includes the attachment and is uniform over other switch settings. [Earlier common-block and suffix inequalities](../../sshx-r630-order34-and-depth803.JOYcyBxA/c34-lower/replay/inputs/r629-upper.md)

Write \(f_4^{(j)}=56(1-t^2)L_j(t)\) with \(t=\tanh x,\ L_0=1,\ L_{j+1}=((1-t^2)L_j)'\). The exact rational strip \((-77/500,-153/1000)\) has signs \(+,-\) for \(L_{14}\), a strictly negative upper bound for \(L_{15}\), and fixed separation from earlier anchors. Thus there is a simple root \(x_{14}\in(-1,0)\) with \(f_4^{(15)}(x_{14})<0\). Put \(i_{14}=\lfloor K(1+x_{14})\rfloor\) and \(a=2^{91}68^{15}|f_4^{(15)}(x_{14})|>0\). At offset \(d>0\) within a reserved window, the phase grid is \(x_{14}+68d\eta+O(\eta+d\eta^2)\). The upward switch \(V_{14}\to U_{14}\) increases actual terminal phase by
\[
 a d\eta^{20}+O(\eta^{20}+d\eta^{21}+d^2\eta^{21}).
\]

Start at \(B_0=\lfloor\eta^{-2/3}\rfloor\). For the successive floored halvings \(B\ge D\), with fixed sufficiently large \(D\ge32M\), reserve \([i_{14}+B,i_{14}+2B)\). Each has a guard, \(\lfloor(B-2)/M\rfloor\ge B/(2M)\) initially \(V_{14}\) tiles, an exit guard, and fill in size-four slots. Tile starts have \(B<d<2B\), and the windows are disjoint since \(2\lfloor B/2\rfloor\le B\). For large \(D\) and small \(\eta\), the gain per switch is in \([aB\eta^{20}/2,3aB\eta^{20}]\). The first span is at least \(a B_0^2\eta^{20}/(4M)\), of order \(\eta^{56/3}\), covering the \(O(\eta^{19})\) input deficit. At the next radius \(B'=\lfloor B/2\rfloor\), the strict inequality \(B'^2>12M(2B'+1)\ge12MB\) ensures the span covers the previous maximum step. The minimum arithmetic margin is \(68719280128\) at \(B'=32M\). Translation by \(M\) preserves packing and increases the margin. At arithmetic activation \(B_0=2^{19}\), equality is at \(\eta=\sqrt2/2^{29}\), with exact dyadic probes on either side. The uniform proof uses the larger fixed cutoff \(D\) when needed for analytic error control. At each radius keep an exact hit or the lower predecessor of the first crossing. The last radius is below \(2D\), giving \(0\le Y_{19}-y_{\rm end}\le6aD\eta^{20}\). [Anchor, packing and reset certificates](phase-replay/stdout)

## Matched transfer and finite rational intervals

Across the last 37 rows both the physical path and the pure-start path matched to the physical terminal phase have \(z=\tanh(y/2)=O(\eta)\). Use the local bounds \(b+q\le2\eta^2,\ |T|\le\sqrt2q\) on the scaled masses \((b,q,T)/\eta^2\). If \(d_i\) is their sup-norm discrepancy and \(M_i,H_i\) are the subsequent maxima of mass and Cayley-phase discrepancies, the row derivatives and equal terminal \(z\) give
\[
 d_{i+1}\le2\eta d_i+|\delta z_i|,\qquad H_i\le37\eta^2 M_i+74\eta H_i.
\]
For \(\eta\le1/296\) in the common derivative neighborhood, \(H_i\le74\eta^2 M_i\), so every later \(d_j\le3\eta M_i\). Thus \(M_i=d_i\), and the pure inlet gives \(d_0\le3\). At equal \(z\), the compatible loss \(1-(1-2b-q)/\sqrt{1+z^2}\) differs by at most \(9\cdot3^{37}\eta^{39}\). Together with the recentered Taylor estimate and the uniform phase construction, this gives the claimed witness. [Local row derivative bounds](../../sshx-r630-order34-and-depth803.JOYcyBxA/c34-lower/PROOF.md#uniform-physical-lower-bound) · [Exact transfer arithmetic](exact-run/stdout)

The fixed native word \((0,10)^{1167}\mathcal A\) has length 2372. The rational certificate encloses the score and phase throughout two closed defect intervals of radius \(2^{-6900}\), with the same radius in retention coordinates, using independently normalized 7200-bit outward dyadic recurrences. The phase enclosure uses the positive series for \(2\operatorname{atanh}z\) with a geometric tail. Each interval has \(S/(2\sqrt2)>99/100\). The exact rational witness center is approximately \(0.000242827910770576\). In its interval, \(97/300<(Y_{19}-y)/\eta^{20}<103/300\) and the two losses have the same remainder \((D-P_{38})/\eta^{39}\in[61266005,61266006]\) in both gauges. The degree-19 deficit control certifies \(99/100<(Y_{19}-y)/\eta^{19}<101/100\) and \((D-P_{38}-\eta^{38}/8)/\eta^{39}\in[61266361,61266362]\). The uniform construction above selects a word at each sufficiently small real defect. [Two rational intervals and word hash](interval-replay/stdout)

The exact, phase and interval replays retain source snapshots and hashes, invocation, stdin, stdout, stderr and exit. The preliminary capture attempts hit a cached-source directory and the first interval launch exposed a missing inherited import. The first degree-19 control placed the displacement in degree 20. The successful receipts filter snapshot inputs, include the inherited imports, and apply the control displacement at its specified coefficient. Books verification belongs to hosted CI and Pages. [Exact invocation](exact-run/invocation.json) · [Phase invocation](phase-replay/invocation.json) · [Interval invocation](interval-replay/invocation.json) · [Preliminary interval exits](interval-import-initial/exit) · [Preliminary control exit](interval-control-initial/exit)

The scientific-critical-thinking skill guided the scope and evidence audit. Timothy Kassis, Vinayak Agarwal, Yuhuan He, Darshil Patel, and Aubrey M. Brueckner (2026), *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*. [arXiv:2609.00065](https://arxiv.org/abs/2609.00065)
