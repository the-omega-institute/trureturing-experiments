# Chapter 39 positive physical witness through degree 56

Use revision \(\mathrm{33b070763fe518b562f133e8d4abe9b2ea54f734}\), the definite-sheet seed \(ww^{\mathsf T}/10\) with \(w=(2,1,1,-2)^{\mathsf T}\), reader \(B=ZZ+ZX+XZ-XX\), the 64 native zero-based addresses, and common retention \(1-\eta\). For every sufficiently small prescribed real \(\eta>0\), the selector below gives a chronological addressed word of length \(n\) with \(n\eta<92/3\) and \(S>0\). Its physical losses are
\[
 D_+=1-S/(2\sqrt2)=D_{\rm abs}
 =P_{55}(\eta)+
 \frac{1009562959110155735772433223231972141748200098035491811826114410835}{2^{164}}\eta^{56}
 +O(\eta^{57}).
\]
The error is uniform in \(\eta\). The construction uses the degree-55 recovery's physical chart and phase selectors through bank 22, and the degree-56 split's winning pure-reference branch. [Degree-55 recovery](inputs/r652/PROOF.md) · [Degree-56 split](inputs/r653/PROOF.md) · [Exact certificate](certificate.json)

## Native word and length

Set \(A=(0,10)\), \(F=(1,26)\), \(J=(8,0,1,58)\), and \(J'=(11,16,11,16)\). A bracketed address denotes repetition of that one address. The attachment
\[
 \mathcal A=(0,10)[0]^3[8]^{52}[1,37]
\]
has 59 rows \(00000(10)^{26}21\). Its actual last 55 rows are \(s_{55}=0(10)^{26}21\), preceded by a side \(0\). Exact native tracing gives pullback \(+B\). Every prefix primitive below returns the frame to identity, with each odd cluster returning as a unit. The physical invariant gives \(U>0,\ V>|T|\) and hence \(S/(2\sqrt2)=(U+V)/2>0\). The attachment has one center, lag \(-47\) from entering row \(0\), and the same four leading zero rows as the degree-55 attachment. [Native chronology and frame](certificate.json)

Let \(H=\log(4/3)\), \(c=1-\eta\), \(\ell=\log((1-\eta/2)/c)\), and \(\Delta=\log(1+\eta^2/(4c))=2\ell+\log c\). Use
\[
 \begin{gathered}
 Q=\lfloor H/\ell\rfloor,\quad \theta=H/\ell-Q,\quad
 X=(4+\theta)\ell/\Delta,\quad k=\lfloor X\rfloor,\\
 m=k+((59-Q-k)\bmod2),\qquad n=Q-4+3m,\\
 N=\lfloor5/(8\eta)\rfloor,\qquad K=\lfloor1/(68\eta)\rfloor .
 \end{gathered}
\]
Split \(m-7\) into its single odd part if odd, otherwise into \(1,m-8\). For each part \(b\) append \([11]A^{(b-1)/2}[16]\), of trace \(2^b0\). With \(p\) clusters put \(2h=n-m-72-p-8N-136K\). Append \(A(JA)^g(J'A)^{3-g}A^{h-j}F^j\) for \(0\le g\le3,\ 0\le j\le h\), then \(N\) medium blocks from \(AFAF,AAFF\), \(K\) fine slots of length 136, and \(\mathcal A\). A size-\(a\) fine slot, \(2\le a\le7\), has choices \(A^{36-a}F^{32}A^a,\ A^aF^{32}A^{36-a}\). All fine slots have 104 zero rows, 32 one rows, and lag eight. Banks through 22 use their original slots. Bank 23 uses size seven.

The clusters have length \(m-7+p\), the coarse block length \(20+2h\) and six centers, and the attachment length 59 and one center. Thus the word has exactly \(n\) addresses and \(m\) centers. Since \(n\) is odd and \(p\equiv m-7\bmod2\), \(2h\) is even. Uniformly over \(\theta\) the expansions are \(m\eta=8+2\theta+O(\eta)\) and \(2h\eta=2H+9+4\theta+O(\eta)\), giving admissible counts. The floor and parity give \(|m-X|\le1\). The bounds \(\ell\ge\eta/2\), \(\ell\le\eta/(2c)\), and \(\log(1+t)\ge t/(1+t)\) for \(t>0\) give \(Q\eta\le 2H-\theta\eta\) and \(\ell/\Delta\le 2/\eta+\eta/(2c)\). Therefore
\[
 n\eta\le30+2H-\eta+\frac{15\eta^2}{2c}
 \le30+2H-\eta/2<153/5<92/3
\]
for \(0<\eta\le1/16\) with admissible counts. The strict \(H<3/10\) follows from the rational atanh enclosure. The proof uses the actual floors at every input, and exact probes include both sides of the simultaneous \(N,K,\lfloor\eta^{-2/3}\rfloor\) change at \(136^{-6}\) and counts at \(2^{-60}\). [Count certificate](certificate.json)

## Target and inherited stages

Write \(Y_{28}=Y_{27}+a_{28}\eta^{28}\), with
\[
 a_{28}=\frac{164976090449987497312577313701}{7\cdot2^{77}},
 \qquad \mathcal T=Y_{28}-\eta^{29}.
\]
The full rational phase jet starts at degree three. Reserve bank 23 at the lower settings specified below and run the inherited stages through bank 22 at \(\mathcal T\), with coarse and medium run at \(\mathcal T-\eta^4/64\). The nominal phase is \(\Delta(m-X)\). The coarse lag is \(2h-4j+8+g+8K-47\). The added two sides and the two fewer free side rows change the coarse extreme lags by a bounded amount, so their order-\(\eta^2\) margins and the local ascending step \(\eta^3/8+O(\eta^4)\) persist. The medium phase step \(\eta^4/4+O(\eta^5)\) and span \(5\eta^3/32+O(\eta^4)\) use the same five-row successor guard, verified also with size seven. The medium deficit to \(\mathcal T\) is between \(\eta^4/64\) and \((17/64+O(\eta))\eta^4\). The nine-row common guard at ordinary cuts still holds with size seven and at the attachment. The two size-seven mixed-slot jets agree below degree five with the size-two reference. Thus the total \(O(\eta^{-2/3})=o(K)\) higher-bank reservations leave the ordinary span at least \((16/51-o(1))\eta^4\), exceeding the medium deficit.

After medium, the phase at the end is \(O(\eta^3)\) in every fine configuration by the uniform \(O(K\eta^5)\) span bound. At a cut \(\beta\) rows into slot \(i\), counted from zero, each remaining side contributes \(\ell+O(\eta^3)\) and the attachment center contributes \(\log c\). The phase there is
\[
 y_{\rm end}-[136(K-i)-\beta+58]\ell-\log c+O((K-i+1)\eta^3)
 =-1+i/K+O(\eta).
\]
The right-edge distance coefficient \(68(K-i)-\beta/2+29-1\) increases by one from the degree-55 construction, preserving its signs. The new interior anchor has positive distance from all earlier interior anchors and both edges. All unchanged local comparisons use the inherited common-continuation estimate uniformly in the new settings. Together these are the hypotheses of the inherited coarse, medium, ordinary and bank brackets. Bank 22 uses its original size-six guards and produces \(0\le\mathcal T-y_{\rm end}=O(\eta^{28})\) while bank 23 stays at its lower settings. [Inherited brackets and bank 22](inputs/r652/PROOF.md#terminal-phase-selection) · [Compact chart and continuation](inputs/r652/sources/sshx-r649-coherent-order-and-depth805.Rmx069aY/pell-c53-positive/inputs/prior/R612-brackets.md)

## Bank 23

Use \(U_0=A^{29}F^{32}A^7\), \(V_0=A^7F^{32}A^{29}\), cutting 14 rows into each slot. Every ordered size-seven seam has at least 29 common trailing zero rows at the cut. Match the phase there to the pure reference of those 29 zeros. The inherited fixed-guard contraction puts the physical mass \((b,q,T)\) within \(O(\eta^{31})\) of its analytic graph at equal phase. Phase sensitivity to mass is \(O(\eta)\). Consequently scalar tracking for a fixed tile incurs \(O(\eta^{32})\) phase error. At the successor cut the mass difference for local gap \(d_y\) is \(O(\eta^{31}+\eta^2|d_y|)\), using the graph's \(O(\eta^2)\) phase derivative. The fixed common continuation of length \(O(\eta^{-1})\) changes the gap by \(O(\eta^{32}+\eta^2|d_y|)\). These estimates use the physical compact chart where the phase stays bounded by per-row drift and the duration bound.

The full-normalization cross-axis jet of the two guarded cuts first differs by \(176r(1-r)\eta^5\), where \(r=V_{\rm in}^2/2\) at the pure unit-trace inlet. At zero defect \(r(1-r)=\operatorname{sech}^2(x)/4\) for phase \(x\). The cross-axis difference gives the same leading log-ratio difference since the axes are divided by their inlet values and the normalized axes at \(\eta=0\) are one. The scalar gain is \(\eta^5 f(x)+O(\eta^6)\), \(f(x)=44\operatorname{sech}^2x\). The guard graph and maps are analytic on the real compact neighborhood and these errors hold in every fixed smooth norm. Each map translates by \(136\ell+O(\eta^3)\) with derivative \(1+O(\eta^3)\), since the phase-dependent side corrections start at degree three.

Define chronological concatenations \(U_{j+1}=U_jV_j,\ V_{j+1}=V_jU_j\). For the associated scalar maps put \(D_j=V_j-U_j\). Chronology gives
\[
 D_{j+1}=U_j\circ(U_j+D_j)-U_j\circ U_j-D_j\circ U_j .
\]
The first two terms give \(D_j+O(\eta^3\|D_j\|_{C^{k+2}})\) in the \(C^k\) norm. Since \(U_j(x)=x+2^j68\eta+O(\eta^2)\), the last term before subtraction is \(D_j+2^j68\eta D'_j+O(\eta^2\|D_j\|_{C^{k+2}})\). Induction in the fixed smooth norms yields
\[
 D_j=(-1)^j2^{j(j-1)/2}68^j\eta^{j+5} f^{(j)}(x)+O(\eta^{j+6}).
\]
The two tiles have equal length, identity return, and equal counts and lag. The signed chronological polynomial is \(\prod_{r=0}^{22}(1-Z^{2^r})\), with moments zero through degree 22 and moment \(-2^{253}23!\) at degree 23.

With \(t=\tanh x\), recursively set \(L_0=1\), \(L_{j+1}=((1-t^2)L_j)'\). Then \(f^{(j)}(x)=44(1-t^2)L_j(t)\). On \((-1959,-1958)/10000\), exact endpoints of \(L_{23}\) have signs \(+,-\), and an interval upper bound for \(L_{24}\) is strictly negative. This isolates a simple root \(x_{23}\in(-1,0)\) after applying \(\operatorname{atanh}\). Let \(i_{23}=\lfloor K(1+x_{23})\rfloor\). At slot \(i_{23}+d\), the phase at the cut is \(x_{23}+68d\eta+O(\eta+d\eta^2)\). For \(d>0\), the switch \(U_{23}\to V_{23}\) has terminal gain
\[
 a_{23}d\eta^{29}+O(\eta^{29}+d\eta^{30}+d^2\eta^{30}),\qquad
 a_{23}=-2^{253}68^{24} f^{(24)}(x_{23})>0 .
\]
Here the \(O(\eta^{32}+\eta^2|d_y|)\) tracking and continuation error fits the displayed remainder. All estimates are uniform with other tile settings fixed arbitrarily. [Exact guards, cross-axis jets, signs and moments](certificate.json)

Use \(M=2^{23}\), \(B_0=\lfloor\eta^{-2/3}\rfloor\), and the radii from \(B_0\) by floor-halving through the last radius at least a fixed sufficiently large \(D\ge32M\). For each radius \(B\), reserve \([i_{23}+B,i_{23}+2B)\). Place a \(U_0\) entry slot, \(\lfloor(B-2)/M\rfloor\) tiles initially in setting \(U_{23}\), a \(U_0\) successor slot and \(U_0\) in any spare sites. These windows are disjoint by floor-halving, inside the strip for small \(\eta\), and separated from the earlier banks since \(B_0=o(K)\). Every tile starts at \(B<d<2B\) and there are at least \(B/(2M)\) tiles. Increasing the fixed \(D\) and decreasing the implicit defect threshold makes the relative gain error \(O(1/d+\eta+d\eta)\) uniformly at most \(1/2\). Each step is then between \(a_{23}B\eta^{29}/2\) and \(3a_{23}B\eta^{29}\). The initial span is at least \(a_{23}B_0^2\eta^{29}/(4M)=\Omega(\eta^{83/3})\), which covers the incoming \(O(\eta^{28})\) deficit. For \(B'=\lfloor B/2\rfloor\ge D\), \(B'^2>12M(2B'+1)\ge12MB\), so each next span covers the preceding maximum step.

Process radii from largest to smallest. Within a window switch in chronological order, keeping an exact hit or the predecessor of the first weak crossing of \(\mathcal T\). The last radius is below \(2D\). The output satisfies
\[
 \eta^{29}\le Y_{28}-y_{\rm end}\le C_{\rm phase}\eta^{29},
 \qquad C_{\rm phase}=1+6a_{23}D.
\]
This proves one-sided \(O(\eta^{29})\) accuracy and hence \(o(\eta^{28})\), with the same total word length.

### Selection from an interval name

An explicit selector using rational operations alone is included. It also handles exact floor or target equalities. From a positive interval name of \(\eta\), refine to endpoints \([\eta_-,\eta_+]\) with \((153/5)\eta_+/\eta_-<92/3\) and \(\eta_+<1\). Enumerate identity prefixes followed by \(\mathcal A\) up to total length \(\lfloor153/(5\eta_-)\rfloor\). For each word bound \(Y_{28}-y_{\rm end}\) to width at most \(\eta_-^{29}/2\) using outward-rounded rational intervals and an atanh series enclosure for the log. Continuity, positive phase axes and positive normalization ensure each precision search terminates for the finite word. Among intervals with lower endpoint at least \(\eta_-^{29}/2\), choose the least upper endpoint and use enumeration order for ties. The bank witness is present and qualifies, so the returned deficit is positive and at most \((C_{\rm phase}+1/2)\eta^{29}\). The enumeration cap gives \(n\eta<92/3\). [Portable selector](select_c56.py)

## Physical remainder and exact coefficients

For the pure matched loss on \(s_{55}\), the inherited complex row estimates apply at \(R=2^{-16}\) since \(3/32+110R<1/8,\ 110R<1/32,\ 5R<1/2\). The pure matched loss differs from \(1-(1+z^2)^{-1/2}\) by at most \(16|\eta|^2\) for \(|z|\le1/16\), where \(z=(V-U)/(V+U)\). The perturbation derivative on \(|z|=1/32\) is at most \(512R^2\), below the reference derivative modulus. Thus the critical branch is analytic with \(|y_*|<1/8,\ |G_{s_{55}}|<3\), and the real pure loss has curvature bounded in absolute value by one near the critical branch. The exact normalized block-square recurrence uses inlet curvature four and Newton doubling to solve the stationary inlet modulo \(\eta^{29}\). The loss error from that truncation begins at degree 58 by stationarity. Evaluating the loss through degree 56 and the terminal logarithm through degree 28 gives \(P_{56}\) and \(Y_{28}\) coefficient by coefficient, in agreement with the archived split. Cauchy's bound gives
\[
 |y_*-Y_{28}|\le R^{-29}\eta^{29}/4,\qquad
 |G_{s_{55}}-P_{56}|\le6R^{-57}\eta^{57}.
\]
For the selected word the resulting phase penalty is at most \(\tfrac12(C_{\rm phase}+1/2+R^{-29}/4)^2\eta^{58}\). The zero-defect curvature \(1/4\) explains the degree-56 sensitivity, since an offset \(\lambda\eta^{28}\) about \(Y_{28}\) adds \(\lambda^2/8\) in degree 56. [Pure reference and curvature](inputs/r653/PROOF.md#physical-mass-and-phase-corrections) · [Exact coefficients and rational bounds](certificate.json)

Match the physical and pure paths at terminal \(z\) along the actual last 55 rows. In the scaled mass coordinates \(x=(b,q,T)/\eta^2\) the invariant and backward row drift place the two paths in \(|z|\le\epsilon/2+55\eta<\epsilon,\ \|\eta x\|_\infty\le3\eta<\epsilon\) for \(\epsilon=2^{-12}\) and sufficiently small \(\eta\le2^{-19}\). The rational derivative caps give
\[
 \|\delta x_{i+1}\|_\infty\le2\eta\|\delta x_i\|_\infty+|\delta z_i|,\qquad
 |\delta z_{i+1}-\delta z_i|\le\eta^2\|\delta x_i\|_\infty+2\eta|\delta z_i|.
\]
For the corresponding suprema \(M_i,Z_i\) on cuts from \(i\) onward, backward summation gives \(Z_i\le55\eta^2 M_i+110\eta Z_i\) and hence \(Z_i\le110\eta^2M_i\). It follows that \(M_{i+1}\le3\eta M_i\), \(M_0\le3\). At equal terminal \(z\), the loss \(1-(1-2b-q)/\sqrt{1+z^2}\) has total mass weight at most three. The discrepancy is bounded by \(9\cdot3^{55}\eta^{57}\). Combining the two loss bounds with the phase penalty proves the positive physical witness. [Inherited analytic and real estimates](inputs/r652/sources/sshx-r650-depth807-and-native.wKR4n6kA/c54-uniform/PROOF.md) · [Depth-55 transfer](inputs/r653/PROOF.md#uniform-lower-bound)

## Reproduction and scope

The work target keeps byte copies of the reviewed proofs, exact inputs and prior outputs. The degree-55 recovery and degree-56 split checkers both replay with exit zero, empty stderr and stdout byte-identical to their archived records. The new checker uses only the Python 3.11 standard library and local copies. The first interval smoke probe used too little precision for the 59-row interval propagation. The corrected probe checks nested enclosures at 160 and 192 bits. A separate finite-search smoke test uses a synthetic target and a cap of 59 addresses. The defect threshold for the full bank selection is implicit. Even \(B_0\ge32M\) forces \(\eta\le2^{-42}\), so the verification covers exact jets, physical transfer bounds, addressed chronology, slot checks and count arithmetic. A full numerical walk of a bank-selected word was not executed. [Prior replay](prior-replay/invocation.json) · [Corrected checker](verify_c56_positive.py) · [Manifest](evidence.sha256)

~~~sh
env LC_ALL=C PYTHONHASHSEED=0 TZ=UTC python3 -B verify_c56_positive.py | cmp - certificate.json
cmp prior-replay/stdout inputs/r653/exact-c56.json
sha256sum --check --strict evidence.sha256
~~~
