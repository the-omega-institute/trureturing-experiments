# Degree-52 positive finite Pell witness

For every sufficiently small real \(\eta>0\) the construction below selects a finite addressed word of length \(n\) with \(n\eta<92/3\) and physical score \(S>0\). Its two losses satisfy
\[
D_+=D_{\rm abs}
=P_{51}(\eta)+
 \frac{9723409165890602875636530256178139966504854577275409720079183}{2^{153}}
 \eta^{52}+O(\eta^{53}).
\]
The constants and the smallness threshold are independent of the choice of \(\eta\) and of all floor and parity carries. The threshold is implicit. The construction uses the seed \(ww^{\mathsf T}/10\) for \(w=(2,1,1,-2)^{\mathsf T}\) on the definite sheet, the sheet-blind reader \(B=ZZ+ZX+XZ-XX\), the 64 zero-based native addresses at revision \(33b070763fe518b562f133e8d4abe9b2ea54f734\), and shared retention \(1-\eta\). This is a finite positive witness in the small-defect regime. The global fixed-strength crossing remains open. [Exact recurrence](exact52.py) · [Native replay](phase52.py) · [Pinned model](inputs/model/pinned.lean)

## Exact recurrence and independent R647 audit

Take half block traces \(p,q\), plus axes \(U,V\), and scaled minus imbalance \(T\). The center retains \(U,p,q\) and multiplies \(V,T\) by \(1-\eta\). On a side of sign \(e=(-1)^{\text{row}}\), put \(\delta_p=\eta(p-q)/2\), \(\delta_V=\eta(V-eT)/2\), then replace the coordinates by
\[
(p-\delta_p,\ q+\delta_p,\ (1-\eta)U,\ V-\delta_V,\ T+e\delta_V).
\]
Every pinch is followed by squaring and normalization. To compute the squared plus block independently of the R647 projective recurrence, rotate its basis so that its diagonal entries are \(a=p+(V+U)/2,\ d=p-(V+U)/2\) and its off-diagonal entry is \(k=(V-U)/2\). The squared entries are \(a^2+k^2,\ d^2+k^2,\ (a+d)k\). The squared minus trace coordinate and imbalance are \(q^2+T^2/2,\ 2qT\). Divide by the sum of half traces. The normalized plus axial coordinate \((V+U)/2\) gives the loss \(1-(V+U)/2\) and \(z=k/((V+U)/2)=\tanh(y/2)\) for \(y=\log(V/U)\).

Start in the pure inlet with \(p=1+u^2,\ q=T=0,\ (V+U)/2=1-u^2,\ (V-U)/2=2u\). At zero defect the terminal Cayley coordinate is \(2u/(1-u^2)\), and the loss Hessian in \(u\) is \(4\) at zero. For a Newton step of target precision \(m\), evaluate the exact block recurrence at \(u,u\pm\eta^m\) modulo \(\eta^{3m}\). Centered differences compute the inlet slope and Hessian through degree \(m-1\). Doubling the precision and dividing by the Hessian yields the stationary inlet through degree 26. The final centered slope vanishes through degree 26. Analytic inversion at the stationary inlet and the nonzero Hessian identify this jet with the analytic critical inlet modulo \(\eta^{27}\). The loss of the truncated inlet differs from the critical value by \(O(\eta^{54})\).

The independent recurrence agrees with the R647 positive and uniform certificates on every coefficient of \(P_{51}\), every coefficient of their common phase through degree 25, the four degree-51 gap classes, and all four fixed-phase positive controls. In particular
\[
 C_{51}=\frac{86761969942195236925016535609245287748301354301027112856721}{2^{148}} .
\]
For those controls the worst phase displacement from stationarity is \(O(\eta^{25})\). Matching to precision \(\eta^{28}\) preserves their degree-52 coefficient because the phase slope is \(O(\eta^{25})\). This also independently reproduces the degree-50 gap \(([\eta^{25}]Y_{25})^2/8\) when the degree-25 phase term is dropped. [Exact branch jets and controls](runs/exact52-final/stdout) · [R647 positive proof](inputs/prior/R647-positive.md) · [R647 uniform proof](inputs/prior/R647-uniform.md)

The strict 50-row reference \(s_{50}=(10)^{24}21\) and its reflection have the least degree-52 critical value among the four degree-51 winners at depth 50. The other two have gap \(33554429/2^{100}\) in degree 52. The 12 children of these four winners all retain \(P_{51}\). A prepended side adds \(2^{-104}\) to the parent's degree-52 coefficient and a center adds \(2^{-102}\). Thus the four degree-52 descendant groups have gaps \(0,\ 3/2^{104},\ 33554429/2^{100},\ 33554429/2^{100}+3/2^{104}\) and multiplicities \(4,2,4,2\). Choose \(s_{51}=0(10)^{24}21\) from the least group. The exact common terminal stationary jet through degree 26 is
\[
Y_{26}=Y_{25}+\frac{7454400711046907457258987}{2^{67}}\eta^{26}.
\]
At \(s_{51}\), the phase loss curvature is \(1/4\) at zero defect. The exact Cayley matches at \(Y_{26}\pm\eta^{26}\) each add \(1/8\) to degree 52. Matching to \(Y_{25}\) adds \(([\eta^{26}]Y_{26})^2/8\). This identifies the phase accuracy required to realize the displayed \(C_{52}\). [Exact branch jets and phase displacements](runs/exact52-final/stdout)

## Chronological native word and inherited brackets

The attachment \(\mathcal A=A[0]^3[8]^{48}[1,37]\) uses \(A=(0,10)\), and its row trace is \(00000(10)^{24}21\). Its last 51 rows are \(s_{51}\). Take \(F=(1,26)\), \(J=(8,0,1,58)\), and \(J'=(11,16,11,16)\). Each of these and \(A\) returns the identity frame, with traces \(10,2200,2020,00\), respectively. A cluster \([11]A^{(b-1)/2}[16]\) for odd \(b>0\) closes to the identity with row trace \(2^b0\). The medium choices \(AFAF,AAFF\) and each of the two size-\(a\) fine choices \(A^{36-a}F^{32}A^a,\ A^aF^{32}A^{36-a}\), \(a=2,\dots,6\), close to identity. The fine choices all have 136 sides, 32 rows of label 1, and lag eight. Products accumulate by multiplying each new addressed gate on the left. The attachment terminates at a frame with doubled matrix
\[
\begin{pmatrix}
1&1&-1&-1\\
1&1&1&1\\
-1&1&1&-1\\
-1&1&-1&1
\end{pmatrix}.
\]
Its congruence pulls the physical reader back to \(+B\), so \(S/(2\sqrt2)=(U+V)/2>0\) by \(U>0,\ V>|T|\). [Full attachment and primitive gate chronology](runs/phase52-final/stdout)

Write \(H=\log(4/3)\), \(c=1-\eta\), \(\ell=\log((1-\eta/2)/c)\), and \(\Delta=2\ell+\log c=\log(1+\eta^2/(4c))\). Define
\[
 Q=\lfloor H/\ell\rfloor,\quad \theta=H/\ell-Q,\quad
 X=(4+\theta)\ell/\Delta,\quad k=\lfloor X\rfloor,\quad
 m=k+((55-Q-k)\bmod2),\quad n=Q-4+3m.
\]
Put \(N=\lfloor5/(8\eta)\rfloor,\ K=\lfloor1/(68\eta)\rfloor\). Make one cluster of size \(m-7\) if it is odd, or two of sizes \(1,m-8\) otherwise. If there are \(p_{\rm cl}\) clusters, put \(2h=n-m-14-54-p_{\rm cl}-8N-136K\). The prefix after the clusters is \(A(JA)^g(J'A)^{3-g}A^{h-j}F^j\) for \(0\le g\le3,\ 0\le j\le h\). Append \(N\) medium blocks, \(K\) fine slots, and \(\mathcal A\). The word length is exactly \(n\) and the center count is \(m\). The parity formula makes \(n\) odd and \(2h\) even. Uniformly over \(\theta\in[0,1)\), \(m\eta=8+2\theta+O(\eta)\), \(2h\eta=2H+9+4\theta+O(\eta)\), so the counts are valid at small \(\eta\). The exact floors give \(|m-X|\le1\). Using \(\ell\ge\eta/2,\ \ell/\Delta\le 2/\eta+\eta/(2c)\), one obtains
\[
n\eta\le 30+2H-\eta+15\eta^2/(2c)<92/3
\quad (0<\eta\le1/16).
\]
The bounds follow from \(\ell=\int_c^{1-\eta/2}dt/t\) and \(\log(1+x)\ge x/(1+x)\) with \(x=\eta^2/(4c)\). The strict inequality uses \(15\eta/(2c)\le1/2\) and \(H<1/3\). [R647 count proof](inputs/prior/R647-positive.md#native-word-and-length) · [Exact rational count probes](runs/phase52-final/stdout)

For the phase selector use \(\mathcal T=Y_{26}-\eta^{27}\). The R647 brackets through bank nineteen apply to this target, whose magnitude is \(O(\eta^3)\), and leave \(0\le\mathcal T-y_{\rm end}=O(\eta^{25})\) with the later banks preset to their lower settings. The hypotheses for this transfer are as follows. Physical phases stay on a fixed compact since the per-row drift is bounded by \(-\log c\) and \(n\eta<92/3\). The mass \(\mu=(b,q,T)\) is \(O(\eta^2)\) by the invariant box. The derivatives of its update with respect to mass and phase are \(O(\eta),O(\eta^2)\) and those of the phase increment are \(O(\eta),O(\eta^3)\). Summing these inequalities over a common continuation of \(O(\eta^{-1})\) rows shows that the exit phase gap differs from the inlet phase gap by \(O(\eta\|\delta\mu\|+\eta^2|\delta y|)\). On a fixed common guard of \(p_0\) rows, matching the exit phase to a pure reference contracts the inlet mass gap to \(O(\eta^{p_0+2})\). One way to see this is to iterate the forward mass inequalities and sum the phase inequalities backward from the matched exit. The pure reference mass graph at the cut has phase derivative \(O(\eta^2)\) by analyticity. [Common-row comparison](inputs/prior/R612-brackets.md#uniform-compact-chart-and-count-switches)

At a side the phase increment is \(\ell+\log(1+e\eta T/((2-\eta)V))\). After a side of sign \(e'\), \(T/V=e'\eta^2/4+O(\eta^3)\). After a center it is \(O(\eta^4)\). Thus the coarse endpoint phase is \(\Delta(m-X)\) plus \(\eta^3/8\) times its lag \(2h-4j+8+g+8K-43\), up to \(O(\eta^3)\). The high and low endpoints in units of \(\eta^2/8\) are separated from zero by the bounds \(2H+7+2/17+O(\eta)\) and \(-2H-7+2/17+O(\eta)\), respectively. The lag increases by one in reverse order of \(4j+3-g\). The local replacements \(JA,J'A\) and \(A,F\) change lag by one and four, and a carry uses one of the latter against three of the former. Their common trailing row yields \(O(\eta^4)\) phase error under continuation, giving ascending steps \(\eta^3/8+O(\eta^4)\).

Medium choices share two initial zeros and share a five-row guard at the cut two rows into the successor, with row trace ending in \(01000\). Full trace normalization independently gives the cross-axis coefficient \(1/4\) in degree four, and zero below it. Matching at the entry guard and using the common successor cut preserves the terminal step \(\eta^4/4+O(\eta^5)\). The medium span \(5\eta^3/32+O(\eta^4)\) exceeds a coarse step. Use the target \(\mathcal T-\eta^4/64\) at both stages. Keep an exact hit or the predecessor of the first weak crossing. The deficit to \(\mathcal T\) after medium lies between \(\eta^4/64\) and \((17/64+O(\eta))\eta^4\).

At mixed cuts four addresses into the successor the nine-row guard and the independent full-normalization jets give a single-slot substitution cost \(O(\eta^5)\) for all sizes. The ordinary size-two gain is \(64\eta^5\operatorname{sech}^2x+O(\eta^6)\) at inlet phase \(x\). All later reservations together use \(O(B_0)=o(K)\) slots, \(B_0=\lfloor\eta^{-2/3}\rfloor\), and the ordinary span still exceeds the medium deficit since \(16/51>17/64\) and \(\cosh^2(1)<3\). After medium, every fine configuration has \(y_{\rm end}=O(\eta^3)\). Counting backward to a cut \(\beta\) rows into slot \(i\) gives
\[
 x_i=y_{\rm end}-[136(K-i)-\beta+54]\ell-\log c+O((K-i+1)\eta^3)
     =-1+i/K+O(\eta).
\]
At the right edge the leading distance coefficient is \(68(K-i)-\beta/2+27-1\ge88\) for the inherited cuts. The inherited right-edge selections therefore retain their signs, and the interior banks are separated by order \(K\) slots. With both new reservations held fixed during the inherited stages, all comparisons employ the same common-continuation bound. [R647 brackets through bank nineteen](inputs/prior/R647-positive.md#phase-through-bank-nineteen) · [Independent seam and phase checks](runs/phase52-final/stdout)

## Banks twenty and twenty-one

Use size-six slots \(U_0=A^{30}F^{32}A^6\), \(V_0=A^6F^{32}A^{30}\) and cuts twelve rows into a slot. All four ordered size-six seams have 25 preceding common zeros. Entry and successor guards are actual size-six slots. The degree-five cross-axis polynomial of the guarded slot difference is \(192r(1-r)\), where \(r=V_{\rm in}^2/2\) in the pure chart. At \(\eta=0\), \(r(1-r)=\operatorname{sech}^2x/4\), so the scalar gain is \(\eta^5f(x)+O_{C^k}(\eta^6)\) with \(f(x)=48\operatorname{sech}^2x\) in every fixed derivative norm on the compact. The scalar maps on the common guard graph translate by \(68\eta+O_{C^k}(\eta^2)\), with derivative \(1+O_{C^k}(\eta^3)\) because the nonconstant side corrections start at degree three. [Full normalization and size-six seams](runs/phase52-final/stdout)

Define the chronological tiles \(U_{j+1}=U_jV_j,\ V_{j+1}=V_jU_j\). With \(D_j=V_j-U_j\) for the corresponding scalar maps, chronological order gives
\[
D_{j+1}
 = U_j\circ(U_j+D_j)-U_j\circ U_j-D_j\circ U_j
 = -2^j68\eta D_j' + O_{C^k}\big(\eta^2\|D_j\|_{C^{k+2}}\big).
\]
The first difference is \(D_j+O_{C^k}(\eta^3\|D_j\|_{C^{k+2}})\), and the second is expanded using the translation \(2^j68\eta+O_{C^{k+2}}(\eta^2)\). At order \(j\) this yields
\[
D_j=(-1)^j2^{j(j-1)/2}68^j\eta^{j+5}f^{(j)}(x)+O_{C^k}(\eta^{j+6}).
\]
The guarded mass comparison bounds scalar tracking on each fixed \(2^j\)-slot tile by \(O(\eta^{28})\). At its successor cut the two actual masses differ by \(O(\eta^{27}+\eta^2|d_y|)\). Thus continuation to the terminal phase adds \(O(\eta^{28}+\eta^2|d_y|)\) to the local gain \(d_y\). This preserves the leading terms and error orders for \(j=20,21\), uniformly over all other tile settings.

Let \(L_0(t)=1\), \(L_{j+1}(t)=((1-t^2)L_j(t))'\). Then \(f^{(j)}(x)=48(1-t^2)L_j(\tanh x)\). The rational checks give opposite endpoint signs \(-,+\) for \(L_{20}\) on \((-1119,-1118)/10000\) and for \(L_{21}\) on \((-2127,-2126)/10000\), with strictly positive interval lower bounds on \(L_{21}\) and \(L_{22}\), respectively. These intervals isolate simple roots \(x_{20},x_{21}\) after applying inverse hyperbolic tangent. Both lie in \((-1,0)\). The exact rational anchor intervals are disjoint from all prior anchor intervals and from each other. Since \(f^{(j+1)}>0\) there, the upward switches are \(U_{20}\to V_{20}\) and \(V_{21}\to U_{21}\). The exact generating polynomial for chronological \(V_j-U_j\) slot signs is \(\prod_{i=0}^{j-1}(1-z^{2^i})\). Its moments vanish below \(j\), with degree-\(j\) moment \((-1)^j2^{j(j-1)/2}j!\), giving an independent chronology check. [Anchor and signed moment checks, tile hashes](runs/phase52-final/stdout)

For each \(j\in\{20,21\}\), put \(i_j=\lfloor K(1+x_j)\rfloor,\ M_j=2^j\), and \(a_j=2^{j(j-1)/2}68^{j+1}f^{(j+1)}(x_j)>0\). The inlet grid at offset \(d\) from \(i_j\) gives \(x=x_j+68d\eta+O(\eta+d\eta^2)\). The upward switch changes terminal phase by
\[
 a_j d\eta^{j+6}
 +O(\eta^{j+6}+d\eta^{j+7}+d^2\eta^{j+7}).
\]
Reserve half-open windows \([i_j+B,i_j+2B)\) for \(B=B_0,\lfloor B_0/2\rfloor,\ldots\) down to the last radius at least a fixed sufficiently large \(D_j^{\rm cut}\ge32M_j\). They are disjoint because \(2\lfloor B/2\rfloor\le B\), and the different banks occupy disjoint portions of the strip for small \(\eta\) since \(B_0=o(K)\). In each window place an entry guard, \(\lfloor(B-2)/M_j\rfloor\) tiles, and a successor guard, with every tile initialized at the appropriate lower setting. Use \(U_0\) for both guards and any spare slots. The tile starts satisfy \(B<d<2B\), with at least \(B/(2M_j)\) tiles. After increasing \(D_j^{\rm cut}\) and decreasing the uniform threshold, each step lies in \([a_j B\eta^{j+6}/2,\ 3a_j B\eta^{j+6}]\). The first span is at least \(a_jB_0^2\eta^{j+6}/(4M_j)\), of order \(\eta^{j+6-4/3}\), greater than an \(O(\eta^{j+5})\) deficit. At each next radius \(B'=\lfloor B/2\rfloor\ge D_j^{\rm cut}\), \(B'^2>12M_j(2B'+1)\ge12M_j B\), so the span exceeds the previous maximum step.

Switch tiles in chronological order within a window and keep an exact hit or the predecessor of the first weak crossing at \(\mathcal T\). Bank twenty leaves deficit \(O(\eta^{26})\) and the initial bank-twenty-one span is of order \(\eta^{77/3}\), which covers that deficit. The last radius in bank twenty-one is below \(2D_{21}^{\rm cut}\). Hence
\[
 \eta^{27}\le Y_{26}-y_{\rm end}
 \le (1+6a_{21}D_{21}^{\rm cut})\eta^{27}.
\]
The stages select from finite ordered lists for every fixed real input, including exact hits and count carries. For an interval name of \(\eta\), one can dovetail precision and all finite addressed words with identity prefix product followed by \(\mathcal A\). The strict tests \(n\eta<92/3\) and \(0<Y_{26}-y_{\rm end}<(2+6a_{21}D_{21}^{\rm cut})\eta^{27}\) certify a word, and the proof supplies a word satisfying both. A known larger integer constant can replace \(2+6a_{21}D_{21}^{\rm cut}\) once the asymptotic constants are fixed.

## Transfer to physical loss

Match a pure inlet through \(s_{51}\) to the actual terminal phase. The phase map is a local analytic inverse in the pure inlet variable, since its derivative at zero defect and zero inlet is \(4\). On both physical paths \(z=O(\eta)\) along this fixed suffix. Write \(x=(b,q,T)/\eta^2\). The rational derivative enclosures in the physical box imply
\[
\|\delta x_{i+1}\|\le2\eta\|\delta x_i\|+|\delta z_i|,
\qquad
|\delta z_{i+1}-\delta z_i|\le\eta^2\|\delta x_i\|+2\eta|\delta z_i|.
\]
For the suprema \(M_i,Z_i\) after cut \(i\), equal terminal phase gives \(Z_i\le51\eta^2M_i+102\eta Z_i\). For \(\eta\le2^{-19}\) it follows that \(Z_i\le102\eta^2 M_i\) and all later mass gaps are at most \(3\eta M_i\). Thus the maximum is attained at cut \(i\) and contracts by \(3\eta\) per row. The invariant \(b+q\le2\eta^2,\ |T|\le3\eta^2\) and the initially pure reference give \(M_0\le3\). The loss at equal \(z\) is \(1-(1-2b-q)/\sqrt{1+z^2}\), so the physical-to-pure error is at most \(9\cdot3^{51}\eta^{53}\).

Let \(F_{s_{51}}(\eta,y)\) be the pure terminal-matched loss. The analytic critical phase differs from \(Y_{26}\) by \(O(\eta^{27})\), and the selected physical phase has the same accuracy. Taylor expansion about the critical phase with bounded curvature gives \(F_{s_{51}}(\eta,y_{\rm end})=G_{s_{51}}(\eta)+O(\eta^{54})\), where \(G_{s_{51}}\) is the analytic critical value whose Taylor coefficients are computed above. For an analytic tail bound take \(R=2^{-16}\) in the R647 complex row box. A length-51 match with \(|z|\le1/16\) stays in the smaller row box because \(3/32+102R<1/8\) and \(5R<1/2\). The terminal drift is bounded by \(102R<1/32\), giving the simple holomorphic match by Rouché on the inlet circle of radius \(1/32\). As at depth 50, the two mass weights and the loss denominator bound the deviation from \(1-(1+z^2)^{-1/2}\) by \(16|\eta|^2\). On the critical circle \(|z|=1/32\), the derivative perturbation \(512R^2\) is below \(1/64\), a lower bound for the modulus of the unperturbed derivative. Rouché gives the simple holomorphic critical point, and the matched loss bound gives \(|G_{s_{51}}|<3\). Cauchy's estimate bounds the Taylor tail by \(6R^{-53}\eta^{53}\) for \(\eta\le R/2\). Combining the tail and the physical transfer with the phase error proves the claimed remainder for both positive-score losses. [Rational derivative check](runs/phase52-final/stdout) · [R647 analytic row box](inputs/prior/R647-uniform.md#uniform-ranking-of-the-critical-values)

## Reproduction

From the isolated target, use fresh output names.

~~~sh
python3 -B capture.py exact52-repeat exact52.py
python3 -B capture.py phase52-repeat phase52.py
~~~

Every run retains source and input snapshots, their hashes, invocation, exact stdin, stdout, stderr and exit. The first exact trial used inconsistent axis scaling in the rotated block and failed the reciprocal check. The second used dyadic arithmetic for a general rational phase match and failed the denominator check. The first phase trial expected unit squared trace in the half-block gauge, whose constant squared trace is two. The final runs fix these issues and preserve the earlier process evidence. [Capture wrapper](capture.py)
