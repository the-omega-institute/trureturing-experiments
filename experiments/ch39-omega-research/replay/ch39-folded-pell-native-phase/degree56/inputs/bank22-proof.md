# Chapter 39 degree-55 positive finite-word witness

Fix the definite-sheet seed \(ww^{\mathsf T}/10\) for \(w=(2,1,1,-2)^{\mathsf T}\), the sheet-blind reader \(B=ZZ+ZX+XZ-XX\), the 64 native zero-based addresses at revision 33b070763fe518b562f133e8d4abe9b2ea54f734, and common retention \(1-\eta\). For every sufficiently small prescribed real \(\eta>0\), the selector gives a chronological word of length \(n\) with \(n\eta<92/3\) and \(S>0\). Its physical losses satisfy
\[
D_+=1-S/(2\sqrt2)=D_{\rm abs}=P_{55}(\eta)+O(\eta^{56}),\qquad
[\eta^{55}]P_{55}=-\frac{12553456028712077678405932091340748437985510745644169394160720723}{2^{157}}.
\]
The error constant is uniform in \(\eta\), and the defect cutoff is implicit. The result uses the inherited physical invariant, compact-chart continuation and phase brackets through bank 21. The derivation below checks the terminal phase, bank 22, the native attachment, duration, and the extension of the physical transfer to 54 rows. [Independent certificate](independent-replay/stdout)

## Terminal phase and critical loss

Write \(p,q\) for the block traces and \(U,V,T\) for the axes. At a side of sign \(e=(-1)^{\rm row}\), transfer \(\eta(p-q)/2\) from \(p\) to \(q\), multiply \(U\) by \(1-\eta\), and transfer \(\eta(V-eT)/2\) from \(V\) to \(eT\). At a center only \(V,T\) are multiplied by \(1-\eta\). Squaring the two blocks gives
\[
\left(\frac{p^2+(U^2+V^2)/2}{2},\frac{q^2+T^2/2}{2},pU,pV,qT\right).
\]
Divide all five entries by the new trace. For a pure unit-trace inlet parameter \(u\), put \(A=(1-u^2)/(1+u^2)\), \(E=2u/(1+u^2)\) and start from \((1,0,A-E,A+E,0)\). At the terminal read \(D=1-(U+V)/2\), \(z=(V-U)/(V+U)\), and \(y=\log((1+z)/(1-z))\). The checker implements these row formulas and differentiates in \(u\) using the preserved series and differentiation types. At zero defect the inlet curvature is \(4\) and \(\partial_u z=2\). Newton doubling makes \(\partial_u D=0\bmod\eta^{28}\). The loss error from truncating the analytic stationary inlet at degree 27 is quadratic, so the loss jet is exact through degree 55. [Independent checker](derive_c55.py)

The depth-53 parents \(p_*=0(10)^{25}21\) and \(p'_* =1(10)^{25}21\) have first gap \(83886077/2^{106}\) at degree 55. Their six ending-1 children share \(P_{54}\). The prepend costs at degree 55 are \(v=2^{-110}\) for a side and \(4v\) for the center. The child \(s=00(10)^{25}21\) gives the stated coefficient. Reflection exchanges side labels and negates \(T\), preserving phase and loss. With \(a_{\rm gap}=83886077/2^{106}\), the gaps including reflections are \(0,3v,a_{\rm gap},a_{\rm gap}+3v\) with multiplicities \(4,2,4,2\). The R650 analytic prepend estimate bounds the change on a depth-\(j\) parent by \(O(\eta^{j+2})\), so the earlier positive gaps in the R650 ranking persist. The witness itself requires only the selected child. [R650 analytic comparison](sources/sshx-r650-depth807-and-native.wKR4n6kA/c54-uniform/PROOF.md#analytic-estimates-at-depth-53)

The phase jet \(Y_{27}\) agrees across the checked branches and with corrected R650. Its degree-27 coefficient is
\[
a=\frac{9883341900212854715607706715}{3\cdot2^{75}}.
\]
R649's prose and the initial R650 positive assertion used \(2^{76}\), giving \(3a/2\). The zero-defect curvature in \(y\) is \(1/4\), from \(D(0,y)=1-(1+\tanh^2(y/2))^{-1/2}\). Replacing \(a\) by \(a+\delta\) therefore changes the degree-54 loss by \(\delta^2/8\). Exact rational controls implement the offset using \(\partial_u y=4\) and give zero excess for the corrected fraction, \(a^2/32\) for the old denominator, and \(a^2/8\) when the term is omitted. An \(O(\eta^{28})\) selection error leaves these leading excesses unchanged. The earlier degree-53 witness uses \(Y_{26}\). [Exact phase controls](independent-replay/stdout) · [Original failed assertion](sources/sshx-r650-depth807-and-native.wKR4n6kA/c54-positive/c54-initial.stderr)

## Native word and duration

The attachment \(\mathcal A=(0,10)[0]^3[8]^{50}[1,37]\) reads \(00000(10)^{25}21\), whose actual last 54 rows are \(s\). Every prefix block specified below closes to identity. The attachment has \(+B\) pullback and the physical invariant \(U>0,\ V>|T|\) gives \(S/(2\sqrt2)=(U+V)/2>0\). The replay traces all 57 address and frame steps directly from the pinned data. [Chronology](independent-replay/stdout) · [Pinned source](sources/sshx-r649-coherent-order-and-depth805.Rmx069aY/pell-c53-positive/inputs/model/pinned.lean)

Put \(H=\log(4/3)\), \(c=1-\eta\), \(\ell=\log((1-\eta/2)/c)\), \(\Delta=\log(1+\eta^2/(4c))\), \(Q=\lfloor H/\ell\rfloor\), and \(\theta=H/\ell-Q\). Let \(X=(4+\theta)\ell/\Delta\), \(k=\lfloor X\rfloor\), \(m=k+((57-Q-k)\bmod2)\), and \(n=Q-4+3m\). Take \(N=\lfloor5/(8\eta)\rfloor\) and \(K=\lfloor1/(68\eta)\rfloor\). Write \(A=(0,10)\), \(F=(1,26)\), \(J=(8,0,1,58)\), and \(J'=(11,16,11,16)\). Split \(m-7\) into its single odd part if odd, otherwise into \(1,m-8\). For each part \(b\) append \([11]A^{(b-1)/2}[16]\) of trace \(2^b0\). With \(p_{\rm cl}\) clusters, put \(2h=n-m-70-p_{\rm cl}-8N-136K\). Append \(A(JA)^g(J'A)^{3-g}A^{h-j}F^j\) for \(0\le g\le3,0\le j\le h\), \(N\) medium blocks from \(AFAF,AAFF\), \(K\) fine slots of length 136, and the attachment. The coarse block has length \(20+2h\) and six centers. Summing the blocks gives exactly \(n\) addresses and \(m\) centers. The parity gives even \(2h\) and the uniform expansions \(m\eta=8+2\theta+O(\eta)\), \(2h\eta=2H+9+4\theta+O(\eta)\) give admissible counts for small \(\eta\).

The floors give \(|m-X|\le1\), and \(\ell\ge\eta/2\) gives \(Q\eta\le2H-\theta\eta\). From \(\ell\le\eta/(2c)\) and \(\log(1+t)\ge t/(1+t)\), we get \(\ell/\Delta\le2/\eta+\eta/(2c)\). Hence
\[
n\eta\le30+2H-\eta+\frac{15\eta^2}{2c}\le30+2H-\eta/2<153/5<92/3
\]
for \(0<\eta\le1/16\) wherever the word counts are valid. The strict \(H<3/10\) bound comes from a rational bracket on the atanh series. The independent exact count probes use \(1/137\), \(1/509\), and inputs just below, at, and above \(136^{-6}\), where the floors for \(N,K,\lfloor\eta^{-2/3}\rfloor\) change together. [Bound and count evidence](independent-replay/stdout)

## Terminal phase selection

The counts give nominal phase \(\Delta(m-X)\). The attachment adds two sides compared with R649 and changes the entering lag from \(-43\) to \(-45\), with two fewer sides in the variable prefix. The bounded lag changes affect the coarse bracket by \(O(\eta^3)\), within its order-\(\eta^2\) signed margins. At \(\mathcal T=Y_{27}-\eta^{28}\), run the coarse and medium stages with the common shift \(-\eta^4/64\). The medium span \(5\eta^3/32+O(\eta^4)\) and step \(\eta^4/4+O(\eta^5)\) leave a deficit to \(\mathcal T\) between \(\eta^4/64\) and \((17/64+O(\eta))\eta^4\). The last fine slot retains the nine common zeros at the attachment cut. The higher banks reserve \(O(\eta^{-2/3})=o(K)\) slots and their mixed slot jets first differ at degree five. The ordinary span therefore keeps its leading margin \(16/51-17/64>0\). The two extra sides move the grid by \(O(\eta)\) and increase the right-edge distance coefficient by one. With bank 22 held at its lower settings, the inherited selectors through bank 21 leave a nonnegative \(O(\eta^{27})\) deficit to \(\mathcal T\). [R650 bracket hypotheses](sources/sshx-r650-depth807-and-native.wKR4n6kA/c54-positive/PROOF.md#the-addressed-word-and-the-inherited-phase-brackets) · [Brackets through bank 21](sources/sshx-r649-coherent-order-and-depth805.Rmx069aY/pell-c53-positive/inputs/r648-positive/PROOF.md)

For bank 22, take \(U_0=A^{30}F^{32}A^6\), \(V_0=A^6F^{32}A^{30}\), and cut 12 rows into each successor size-six slot. The four ordered seams have 25 common zeros. At matched phase the cut mass error is \(O(\eta^{27})\), giving \(O(\eta^{28})\) scalar tracking error across a fixed tile. The inherited scalar gain is \(\eta^5 f(x)+O(\eta^6)\), \(f(x)=48\operatorname{sech}^2x\), with translation \(68\eta+O(\eta^2)\) and phase derivative \(1+O(\eta^3)\). These estimates hold in fixed smooth norms. Chronological concatenations \(U_{j+1}=U_jV_j,\ V_{j+1}=V_jU_j\) give the next scalar difference from \(D_j=V_j-U_j\) by \(U_j\circ(U_j+D_j)-U_j\circ U_j-D_j\circ U_j\). Taylor expansion gives its leading term \(-2^j68\eta D_j'\). Induction yields
\[
V_j-U_j=(-1)^j2^{j(j-1)/2}68^j\eta^{j+5} f^{(j)}(x)+O(\eta^{j+6}).
\]
The chronological slot polynomial \(\prod_{r=0}^{21}(1-Z^{2^r})\) gives zero moments through degree 21 and moment \(2^{231}22!\) at degree 22. [Guard, slot jet and moments](historical-replay/r650-positive/stdout) · [Continuation estimates](sources/sshx-r649-coherent-order-and-depth805.Rmx069aY/pell-c53-positive/inputs/prior/R612-brackets.md#uniform-compact-chart-and-count-switches)

For \(t=\tanh x\), let \(L_0=1\), \(L_{j+1}=((1-t^2)L_j)'\), giving \(f^{(j)}=48(1-t^2)L_j(t)\). The rational bracket \((-1026,-1025)/10000\) gives \(L_{22}\) signs \(+,-\) and a negative interval upper bound on \(L_{23}\), isolating a simple root \(x_{22}\) separate from earlier anchors. At offset \(d\) from \(\lfloor K(1+x_{22})\rfloor\), the phase is \(x_{22}+68d\eta+O(\eta+d\eta^2)\). To its right the terminal gain of \(V_{22}\to U_{22}\) is
\[
a_{22}d\eta^{28}+O(\eta^{28}+d\eta^{29}+d^2\eta^{29}),\qquad
a_{22}=-2^{231}68^{23}f^{(23)}(x_{22})>0 .
\]
The long continuation contributes \(O(\eta^{28}+\eta^2|d_y|)\) at local phase gap \(d_y\), within that error. With \(M=2^{22}\), take disjoint windows at offsets \([B,2B)\) for \(B=\lfloor\eta^{-2/3}\rfloor\) followed by its floor halvings down to a fixed sufficiently large minimum radius \(D\ge32M\). Each window has entry and successor guards and at least \(B/(2M)\) tiles initially set to \(V_{22}\). The gains lie between \(a_{22}B\eta^{28}/2\) and \(3a_{22}B\eta^{28}\). The initial span is \(\Omega(\eta^{80/3})\), enough for the incoming \(O(\eta^{27})\) deficit. For \(B'=\lfloor B/2\rfloor\ge32M\), \(B'^2>12M(2B'+1)\ge12MB\), so each next span covers the preceding maximum step. Keeping an exact hit or the predecessor of the first weak crossing of \(\mathcal T\) gives
\[
\eta^{28}\le Y_{27}-y_{\rm end}\le C_{\rm phase}\eta^{28},\qquad
C_{\rm phase}=1+6a_{22}D .
\]
The switches preserve the word length and identity prefix. The R651 interval-name variant also follows. Refine a positive enclosure \([\eta_-,\eta_+]\) until \((153/5)\eta_+/\eta_-<92/3\), then enumerate identity prefixes followed by the attachment up to length \(\lfloor153/(5\eta_-)\rfloor\). Enclose each deficit to width \(\eta_-^{28}/2\) or smaller. Keep intervals with lower endpoint at least \(\eta_-^{28}/2\) and take the one with the least upper endpoint. The bank witness passes, bounding the selected deficit by \((C_{\rm phase}+1/2)\eta^{28}\). [Root and window evidence](independent-replay/stdout) · [Archived interval selector](sources/sshx-r651-frontier-delivery.UQ8qMVoQ/c55-positive/PROOF.md#selector-for-the-prescribed-input)

## Physical remainder

Use \(x=(b,q,T)/\eta^2\), where \(b\) is the smaller plus eigenvalue. The inherited complex row bounds apply to \(L=54\) at \(R=2^{-16}\): \(3/32+108R<1/8\), \(108R<1/32\), and \(5R<1/2\). The match at terminal \(|z|\le1/16\) exists and is holomorphic by Rouché. The pure matched loss differs from \(1-(1+z^2)^{-1/2}\) by at most \(16|\eta|^2\). Its derivative perturbation on \(|z|=1/32\) is at most \(512R^2\), below the reference derivative modulus. This yields a simple analytic critical phase with \(|y_*|<1/8\) and \(|G_s|<3\). The Cauchy bounds are \(|G_s-P_{55}|\le6R^{-56}\eta^{56}\) and \(|y_*-Y_{27}|\le R^{-28}\eta^{28}/4\). The real curvature is at most one in absolute value near the critical point by the first and second derivative bounds and the chain rule. Stationarity bounds the loss change from phase selection by \(\frac12(C_{\rm phase}+R^{-28}/4)^2\eta^{56}\), using \(C_{\rm phase}+1/2\) for the interval selector. [Inherited complex boxes](sources/sshx-r650-depth807-and-native.wKR4n6kA/c54-uniform/PROOF.md#analytic-estimates-at-depth-53)

Match the physical path and the pure reference along \(s\) at terminal \(z\). The backward row drift and invariant put both paths in \(|z|\le\epsilon/2+54\eta<\epsilon\) and \(\|\eta x\|_\infty\le3\eta<\epsilon\), with \(\epsilon=2^{-12}\), \(\eta\le2^{-19}\) sufficiently small. The replayed derivative bounds give
\[
\|\delta x_{i+1}\|_\infty\le2\eta\|\delta x_i\|_\infty+|\delta z_i|,\qquad
|\delta z_{i+1}-\delta z_i|\le\eta^2\|\delta x_i\|_\infty+2\eta|\delta z_i|.
\]
Let \(M_i,Z_i\) be the corresponding suprema from cut \(i\) onward. Equality of terminal phases gives \(Z_i\le L\eta^2 M_i+2L\eta Z_i\), hence \(Z_i\le2L\eta^2 M_i\). Every later mass difference is bounded by \((2\eta+2L\eta^2)M_i\le3\eta M_i\), so \(M_{i+1}\le3\eta M_i\). The invariant and the pure inlet give \(M_0\le3\). At common terminal \(z\) the loss \(1-(1-2b-q)/\sqrt{1+z^2}\) has total mass weight at most three. The discrepancy is therefore bounded by \(9\cdot3^{54}\eta^{56}\). This and the two analytic error estimates give the physical result. The exact replay control with initial mass \(\eta^2(1,1,1)\) agrees with the pure loss through degree 55 after matching terminal phase through degree 27 along 54 rows. The corresponding 53-row control has a positive degree-55 discrepancy \(2^{-104}\). [Physical controls and rational bounds](independent-replay/stdout)

## Evidence and remaining questions

- R650 positive and uniform manifests verified all 80 entries. Both corrected certificates and interrupted R651 reproduced original stdout byte for byte at the original paths, each with empty stderr and exit zero. The portable uniform run agrees after comparing its provenance keys by relative path and hash. The independent replay exits zero. [Historical receipts](historical-replay/receipts.json) · [Portable receipts](portable-replay/receipts.json)
- The first archived mathematical failure was the initial R650 denominator assertion. Its source snapshot, empty stdout, original traceback and exit-1 receipt are preserved. Reexecuting the snapshot reproduces the assertion with the snapshot filename in the traceback. The initial independent checker also exited at a tuple API error. Its snapshot and streams are preserved, and the corrected independent replay completes. [R650 original receipt](sources/sshx-r650-depth807-and-native.wKR4n6kA/c54-positive/replays.json) · [Independent initial capture](independent-initial-replay)
- The interrupted R651 target retained its three original replay captures and receipts. Its proof points to an absent evidence manifest, and the target lacks a ready result envelope. The local manifest covers the byte copies and new captures. [R651 original receipts](sources/sshx-r651-frontier-delivery.UQ8qMVoQ/c55-positive/replay/receipts.json) · [Local manifest](evidence.sha256)
- The replay covers exact jets, addressed suffix chronology, count probes and uniform physical estimates. A full numerical walk of a bank-selected word remains unexecuted. Even the necessary \(\lfloor\eta^{-2/3}\rfloor\ge32\cdot2^{22}\) forces \(\eta\le 2^{-81/2}\), where the lengths are on the order of tens of trillions of rows. A sufficient explicit defect cutoff for the entire selector and the global fixed-strength crossing remain open here.

## Reproduction

Run from this work target with Python 3.11 and a fresh name for the capture directory.

~~~sh
/usr/bin/python3.11 -B replay_evidence.py replay-fresh
env PATH=/usr/bin:/bin LC_ALL=C PYTHONHASHSEED=0 TZ=UTC /usr/bin/python3.11 -B derive_c55.py < independent-replay/stdin > independent-fresh.stdout 2> independent-fresh.stderr
cmp independent-fresh.stdout independent-replay/stdout
cmp independent-fresh.stderr independent-replay/stderr
sha256sum --check --strict evidence.sha256
~~~
