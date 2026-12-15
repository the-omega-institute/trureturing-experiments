# A positive finite Pell word through degree 54

Fix the definite-sheet seed \(ww^{\mathsf T}/10\) with \(w=(2,1,1,-2)^{\mathsf T}\), the sheet-blind reader \(B=ZZ+ZX+XZ-XX\), and the 64 zero-based native addresses at revision \(\mathtt{33b070763fe518b562f133e8d4abe9b2ea54f734}\). Use common retention \(1-\eta\). For every sufficiently small real \(\eta>0\) the selector below gives a finite chronological word of length \(n\) and score \(S>0\) with
\[
n\eta<92/3,\qquad
D_+=D_{\rm abs}=P_{54}(\eta)+O(\eta^{55}),\qquad
P_{54}(\eta)=P_{53}(\eta)+C_{54}\eta^{54},
\]
where \(D_+=1-S/(2\sqrt2)\), \(D_{\rm abs}=1-|S|/(2\sqrt2)\), and
\[
C_{54}=-\frac{6632496616707949123941008999780209100116370008619074818278174021}{2^{158}}.
\]
The cutoff is implicit, and the error constant is uniform in the real defect. The result concerns the small-defect asymptotic expansion along finite words. The global fixed-strength crossing remains open. [Exact coefficients and phase](coefficients.json)

## R649 audit and the degree-54 coefficient

All 304 entries of the two R649 manifests verify. Fresh executions of the positive exact arithmetic, positive addressed-phase certificate, and uniform rank-and-transfer certificate reproduce the archived stdout byte for byte. Each execution has exit zero and empty stdin and stderr. The positive and uniform \(P_{53}\) vectors agree at all degrees, including
\[
C_{53}=-\frac{28084286621780397499035815512965555072156035835819386004971721}{2^{155}}.
\]
The depth-52 minimum through degree 53 contains the strict ending-\(1\) suffix \(s_*=(10)^{25}21\), its tied alternative \(s_{\mathrm t}=00(10)^{24}21\), and their reflections. The strict pair is separated from the alternatives at degree 54 by \(67108861/2^{104}\). The R649 positive proof gives \(2^{76}\) as the denominator of the degree-27 phase term in its endpoint discussion. Both archived exact phase vectors and the fresh recurrences give \(3\cdot 2^{75}\). The C53 witness uses the phase through degree 26, so the prose error lies outside its used phase jet. [R649 positive proof](../../sshx-r649-coherent-order-and-depth805.Rmx069aY/pell-c53-positive/PROOF.md) · [R649 uniform proof](../../sshx-r649-coherent-order-and-depth805.Rmx069aY/pell-c53-uniform/PROOF.md) · [Fresh replay receipts](replays.json)

Let \(G_s\) be the analytic critical loss of the pure inlet through suffix \(s\), near terminal phase zero. The unit-trace recurrence starts with a pure inlet proportional to \((1+u^2,0,1-u^2-2u,1-u^2+2u,0)\) in \((p,q,U,V,T)\). A side with sign \(e=(-1)^{\rm row}\) exchanges \(\eta(p-q)/2\) from \(p\) to \(q\), subtracts \(\eta(V-eT)/2\) from \(V\), adds \(e\eta(V-eT)/2\) to \(T\), and retains \(1-\eta\) of \(U\). A center retains \(p,q,U\) and multiplies \(V,T\) by \(1-\eta\). After the pinch, squaring gives the five entries
\[
\left(\frac{p^2+(U^2+V^2)/2}{2},\
\frac{q^2+T^2/2}{2},\ pU,\ pV,\ qT\right).
\]
Divide by the sum of the first two entries. A second recurrence sets \(U=1\) after every row and divides by the total trace at the end. The first uses centered differences to recover the inlet slope and Hessian exactly as formal series, and the second propagates the first two inlet derivatives explicitly. Formal Newton gives a stationary inlet modulo \(\eta^{28}\) in both charts. The inlet Hessians at zero are \(4\) and \(1/4\), respectively. Stationarity then gives an \(O(\eta^{56})\) loss error at the truncated inlet. The two recurrences agree through degree 54 for both parents and their six ending-\(1\) children, and also agree on each child's phase jet through degree 27. Reflection exchanges \(0,1\) and negates \(T\) while preserving phase and loss.

At depth 53 a side prepend contributes \(v=2^{-108}\) to degree 54 of either parent, and a center contributes \(4v\). All these children retain \(P_{53}\). The least degree-54 coefficient among the children is reached by \(0s_*,1s_*\) and their reflections. A prepend to a depth-52 parent preserves coefficients through degree 53 by the R649 matched analytic prepend bound. Consequently the children of other parents already have a positive leading loss gap in degree 53 or earlier. For the selected suffix \(s=0s_*\),
\[
C_{54}=[\eta^{54}]G_{s_*}+2^{-108},\qquad
Y_{27}=Y_{26}+\frac{9883341900212854715607706715}{3\cdot2^{75}}\eta^{27}.
\]
Here \(Y_{27}\) is the degree-27 Taylor polynomial of the critical terminal phase of \(s\) in \(y=\log(V/U)\). Matching only 52 rows gives an \(O(\eta^{54})\) physical mass discrepancy. Matching the actual 53 rows includes the displayed degree-54 correction. [Coefficient replay](verify_c54.py)

## The addressed word and the inherited phase brackets

Use the attachment
\[
\mathcal A_{54}=(0,10)[0]^3[8]^{50}[1,37].
\]
Its 57 rows are \(00000(10)^{25}21\), including one center, and the last 53 rows are \(s=0(10)^{25}21\). The doubled terminal matrix is exactly the R649 matrix. Its congruence, divided by four, is \(+B\). The first four addresses are the R649 first four, with row trace \(0000\), and the mixed successor cut still has nine common zeros. All preceding blocks return to the identity frame. Since the physical chart preserves \(U>0\) and \(V>|T|\), the score satisfies \(S/(2\sqrt2)=(U+V)/2>0\). [Exact addressed chronology](coefficients.json)

Put \(A=(0,10)\), \(F=(1,26)\), \(J=(8,0,1,58)\), \(J'=(11,16,11,16)\), and set
\[
\begin{gathered}
H=\log(4/3),\quad c=1-\eta,\quad
\ell=\log((1-\eta/2)/c),\quad
\Delta=2\ell+\log c,\\
Q=\lfloor H/\ell\rfloor,\quad \theta=H/\ell-Q,\quad
X=(4+\theta)\ell/\Delta,\quad k=\lfloor X\rfloor,\quad
m=k+((57-Q-k)\bmod2),\quad n=Q-4+3m,\\
N=\lfloor5/(8\eta)\rfloor,\qquad K=\lfloor1/(68\eta)\rfloor.
\end{gathered}
\]
Split \(m-7\) into one odd part if odd, or into \(1,m-8\) otherwise. Use one cluster \([11]A^{(b-1)/2}[16]\) with row trace \(2^b0\) per part \(b\). If there are \(p_{\rm cl}\) clusters, put \(2h=n-m-14-56-p_{\rm cl}-8N-136K\). After the clusters use \(A(JA)^g(J'A)^{3-g}A^{h-j}F^j\), where \(0\le j\le h\) and \(0\le g\le3\). Then append \(N\) medium blocks from \(AFAF,AAFF\), \(K\) fine slots and \(\mathcal A_{54}\). A size-\(a\) fine slot for \(a=2,\dots,6\) has choices \(A^{36-a}F^{32}A^a,A^aF^{32}A^{36-a}\).

The new attachment has two extra sides and the same center count and length parity. Consequently \(m,n\) are the R649 counts and the preceding variable-length portion has two fewer side rows. The parity formula and \(p_{\rm cl}\equiv m-7\bmod2\) make \(2h\) even. Uniformly in the cell, \(m\eta=8+2\theta+O(\eta)\) and \(2h\eta=2H+9+4\theta+O(\eta)\), so all counts are valid at small \(\eta\). The same inequalities \(\ell\ge\eta/2\), \(\ell/\Delta\le 2/\eta+\eta/(2c)\) and \(|m-X|\le1\) give \(n\eta\le 30+2H-\eta/2<92/3\) for \(0<\eta\le1/16\). The counts and this bound use the actual floors and hold at parity and cell carries. [R649 count bounds and prior derivation](../../sshx-r649-coherent-order-and-depth805.Rmx069aY/pell-c53-positive/inputs/r648-positive/PROOF.md#chronological-native-word-and-inherited-brackets)

Use target \(\mathcal T=Y_{27}-\eta^{28}\). Reserve bank 22 at its lower settings as described below, then apply the inherited selectors through bank 21 at this target, with coarse and medium run at \(\mathcal T-\eta^4/64\). Here are the changes to the bracket hypotheses. The attachment's entering lag from row zero is \(-45\), changed from \(-43\), and the two fewer free side rows change the coarse extreme lags by a bounded amount. Thus the extreme phases retain their leading signs at order \(\eta^2\), and the ascending coarse step is still \(\eta^3/8+O(\eta^4)\) in reverse order of \(4j+3-g\). The medium cuts and the fine slot types are the same and the attachment still provides the four leading zero rows for the final fine comparison. The medium span \(5\eta^3/32+O(\eta^4)\) and step \(\eta^4/4+O(\eta^5)\) therefore give a deficit between \(\eta^4/64\) and \((17/64+O(\eta))\eta^4\). Every higher reservation, including bank 22, uses \(O(\eta^{-2/3})=o(K)\) slots in total. Every reservation uses the same size-six slots already covered by the exact mixed-slot jet agreement below degree five. Consequently the unreserved ordinary slots still give a span of at least \((16/51-o(1))\eta^4\).

The grid at a cut \(\beta\) rows into slot \(i\) now has phase
\[
x_i=y_{\rm end}-[136(K-i)-\beta+56]\ell-\log c+O((K-i+1)\eta^3)
    =-1+i/K+O(\eta).
\]
Indeed the remaining fine rows are sides, and each side adds \(\ell+O(\eta^3)\) on the fixed compact physical phase range. After medium, every fine configuration has \(y_{\rm end}=O(\eta^3)\) from the \(O(K\eta^5)\) maximum variation in fine settings. On the right edge the leading distance coefficient increases by one to \(68(K-i)-\beta/2+28-1\). This preserves the inherited right-edge signs and all interior grid estimates. All the comparisons use a fixed common continuation of \(O(\eta^{-1})\) rows with the other settings held fixed. These hypotheses give \(0\le \mathcal T-y_{\rm end}=O(\eta^{27})\) after bank 21, with the bank 22 reservation still at its lower settings. [Inherited coarse, medium and fine comparisons](../../sshx-r649-coherent-order-and-depth805.Rmx069aY/pell-c53-positive/inputs/r648-positive/PROOF.md#chronological-native-word-and-inherited-brackets) · [Inherited banks 20 and 21](../../sshx-r649-coherent-order-and-depth805.Rmx069aY/pell-c53-positive/inputs/r648-positive/PROOF.md#banks-twenty-and-twenty-one)

## Bank 22 and the uniform phase error

Use \(U_0=A^{30}F^{32}A^6\), \(V_0=A^6F^{32}A^{30}\), cuts 12 rows into a size-six slot and common guards of 25 zero rows at every ordered seam. The scalar maps on the guard's analytic matched mass graph have base gain \(V_0-U_0=\eta^5 f(x)+O_{C^k}(\eta^6)\) for \(f(x)=48\operatorname{sech}^2x\) on a fixed compact phase interval. The maps translate by \(68\eta+O_{C^k}(\eta^2)\) with derivative \(1+O_{C^k}(\eta^3)\). Both facts follow from the slot jet \(192r(1-r)\) with \(r(1-r)=\operatorname{sech}^2x/4\) at zero defect, and from the side corrections beginning at degree three. Take chronological concatenations \(U_{j+1}=U_j V_j,\ V_{j+1}=V_j U_j\). For the scalar map difference \(D_j=V_j-U_j\), the next difference is \(U_j\circ(U_j+D_j)-U_j\circ U_j-D_j\circ U_j\). The first two terms give \(D_j+O_{C^k}(\eta^3\|D_j\|_{C^{k+2}})\), and the last term is \(D_j+2^j68\eta D_j'+O_{C^k}(\eta^2\|D_j\|_{C^{k+2}})\). It follows by induction that
\[
D_j=(-1)^j 2^{j(j-1)/2}68^j\eta^{j+5}f^{(j)}(x)+O_{C^k}(\eta^{j+6}).
\]
The signed slot moment polynomial is \(\prod_{r=0}^{j-1}(1-z^{2^r})\), with first nonzero moment \((-1)^j2^{j(j-1)/2}j!\). Both choices of tile have the same length, counts, lag and identity frame return. [Exact guards, slot jet and tile moments](coefficients.json)

On a fixed guard of 25 common rows the matched pure graph approximates the physical mass to \(O(\eta^{27})\). The mass-to-phase sensitivity is \(O(\eta)\), so tracking the scalar sequence through the fixed \(2^{22}\)-slot tile adds absolute error \(O(\eta^{28})\). At the successor cut the physical mass difference is \(O(\eta^{27}+\eta^2|d_y|)\) for local phase difference \(d_y\). Along the common continuation the inherited transfer adds \(O(\eta^{28}+\eta^2|d_y|)\) to that phase difference. The estimates are uniform in all other tile settings, using the compact chart and the guard graph phase derivative \(O(\eta^2)\). [Compact common-row comparison](../../sshx-r649-coherent-order-and-depth805.Rmx069aY/pell-c53-positive/inputs/prior/R612-brackets.md#uniform-compact-chart-and-count-switches)

For \(t=\tanh x\) set \(L_0(t)=1\), \(L_{j+1}(t)=((1-t^2)L_j(t))'\), so \(f^{(j)}(x)=48(1-t^2)L_j(\tanh x)\). The exact rational bracket \((-1026,-1025)/10000\) has opposite \(L_{22}\) endpoint signs \(+,-\) and a strictly negative interval upper bound on \(L_{23}\). In \(x\) it isolates a simple root \(x_{22}\) distinct from the earlier interior anchors. Put \(i_{22}=\lfloor K(1+x_{22})\rfloor\). At offset \(d\) from \(i_{22}\), the grid gives \(x=x_{22}+68d\eta+O(\eta+d\eta^2)\). The upward switch is \(V_{22}\to U_{22}\), and its terminal gain is
\[
a_{22}d\eta^{28}+O(\eta^{28}+d\eta^{29}+d^2\eta^{29}),\qquad
a_{22}=-2^{231}68^{23} f^{(23)}(x_{22})>0 .
\]
The absolute \(O(\eta^{28})\) transfer error is allowed because its ratio to the leading gain is \(O(1/d)\). This allows the same 25-row guard at this order. [Exact root and derivative sign](coefficients.json)

Let \(M=2^{22}\). Use half-open windows \([i_{22}+B,i_{22}+2B)\) for \(B=\lfloor\eta^{-2/3}\rfloor\) and successive \(B'=\lfloor B/2\rfloor\), retaining radii at least a sufficiently large fixed \(D\ge32M\). Each window has a \(U_0\) entry guard, \(\lfloor(B-2)/M\rfloor\) tiles starting in \(V_{22}\), a \(U_0\) successor guard, and \(U_0\) in any leftover sites. The windows lie inside the strip and are disjoint from each other and earlier banks for small \(\eta\). In each window \(B<d<2B\) and there are at least \(B/(2M)\) tiles. After increasing \(D\) and decreasing the defect cutoff, every step is in \([a_{22}B\eta^{28}/2,\,3a_{22}B\eta^{28}]\). The span is at least \(a_{22}B^2\eta^{28}/(4M)\). At the first radius its order is \(\eta^{80/3}\), so it covers the incoming \(O(\eta^{27})\) deficit. At successive radii \(B'^2>12M(2B'+1)\ge12MB\), so the span covers the preceding maximum step even at an odd carry.

At each radius sweep the unused tiles chronologically, keeping the exact hit or the predecessor of the first weak crossing. If the starting word already hits, keep it. The last radius is less than \(2D\). With \(C_{\rm phase}=1+6a_{22}D\), the selected finite word satisfies
\[
\eta^{28}\le Y_{27}-y_{\rm end}\le C_{\rm phase}\eta^{28}.
\]
This works at each sufficiently small real defect, including simultaneous floor, parity and bracket carries. A selection from a rational interval name of \(\eta\) is also possible. Refine a positive enclosure \([\eta_-,\eta_+]\) until \((153/5)\eta_+/\eta_-<92/3\). Enumerate prefixes returning to identity followed by \(\mathcal A_{54}\), of total length at most \(\lfloor153/(5\eta_-)\rfloor\). The constructed word is in the list because \(H<3/10\) and \(n\eta\le30+2H\). Compute a rational enclosure of each deficit \(Y_{27}-y_{\rm end}\) of width at most \(\eta_-^{28}/2\). Keep candidates with lower endpoint at least \(\eta_-^{28}/2\), and select one with the smallest upper endpoint. The constructed word passes, so the chosen deficit is positive and at most \((C_{\rm phase}+1/2)\eta^{28}\). The finite row maps from the exact seed have positive trace normalizers and a positive phase ratio, so their phase can be enclosed to the required accuracy. This gives an alternative with finite interval comparisons and an implicit small-defect cutoff.

## Physical loss transfer and remainder

Use \(z=\tanh(y/2)\), \(x=(b,q,T)/\eta^2\), with \(b\) the smaller plus eigenvalue and \(q\) the minus trace. The R649 complex estimates apply at depth 53 on \(R=2^{-16}\) since \(3/32+106R<1/8\) and \(106R<1/32\). The pure inlet matching a terminal \(|z|\le1/16\) is simple and holomorphic. For \(F_s\) the matched loss, the perturbation from \(1-(1+z^2)^{-1/2}\) is bounded by \(16|\eta|^2\). The derivative perturbation on the critical circle \(|z|=1/32\) is at most \(512R^2<1/64\), giving the simple holomorphic critical phase and the bound \(|G_s|<3\). The resulting \(y_*\) has modulus below \(1/8\). The real \(y\) curvature has modulus at most one near the critical phase, by the same Cauchy derivative bounds for \(F_s\) in \(z\) and \(|z_y|,|z_{yy}|\le 1/2\).

The two real paths, matched in terminal phase, have \(|z|=O(\eta)\) along the fixed suffix because the physical row drift is at most \(2\eta\) in \(y\). For \(\eta\le2^{-19}\) sufficiently small the real derivative caps give
\[
\|\delta x_{i+1}\|_\infty\le 2\eta\|\delta x_i\|_\infty+|\delta z_i|,\qquad
|\delta z_{i+1}-\delta z_i|\le \eta^2\|\delta x_i\|_\infty+2\eta|\delta z_i|.
\]
Writing \(M_i,Z_i\) for the two suprema after cut \(i\), equality of the terminal phase gives \(Z_i\le53\eta^2M_i+106\eta Z_i\), hence \(Z_i\le106\eta^2M_i\). Every later mass difference is bounded by \((2\eta+106\eta^2)M_i\le 3\eta M_i\), so the max occurs at the cut and \(M_{i+1}\le3\eta M_i\). The initial gap is at most three by the physical invariant, and at matched phase \(D=1-(1-2b-q)/\sqrt{1+z^2}\) has mass weights with norm at most three. This bounds the physical discrepancy by \(9\cdot3^{53}\eta^{55}\). Cauchy's estimate bounds \(|G_s-P_{54}|\) by \(6R^{-55}\eta^{55}\) and \(|y_*-Y_{27}|\) by \((1/4)R^{-28}\eta^{28}\) for \(0\le\eta\le R/2\). The phase error contributes at most \(\tfrac12(C_{\rm phase}+(1/4)R^{-28})^2\eta^{56}\) by stationarity and the curvature bound. These inequalities give the uniform physical remainder in both losses. [R649 analytic and physical boxes](../../sshx-r649-coherent-order-and-depth805.Rmx069aY/pell-c53-uniform/PROOF.md#uniform-analytic-ranking) · [Exact depth-53 inequalities](coefficients.json)

## Replay

From this isolated target run the exact certificate against the preserved R649 evidence tree.

~~~sh
env PATH=/usr/bin:/bin LC_ALL=C PYTHONHASHSEED=0 TZ=UTC /usr/bin/python3.11 -B verify_c54.py > c54.replay.json
cmp c54.replay.json coefficients.json
sha256sum --check --strict evidence.sha256
~~~

The replay uses exact standard-library arithmetic and contains the two recurrence outputs, the native addressed chronology, signed moment and root certificates, and physical transfer constants. [Replay invocations and comparisons](replays.json) · [Evidence hashes](evidence.sha256)
