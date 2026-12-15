# Positive addressed degree-39 Pell witness for trureturing-books #8453

Fix the Pell seed \((2,1,1,-2)^{\mathsf T}/\sqrt{10}\), reader \(B=ZZ+ZX+XZ-XX\), the 64 numbered gates at revision **33b070763fe518b562f133e8d4abe9b2ea54f734**, and shared retention \(1-\eta\) before each normalized square. There exist \(C,\eta_0>0\) such that every real \(0<\eta<\eta_0\) has an addressed word of length \(n<31/\eta\) with \(S>0\) and
\[
 |D_+-P_{39}(\eta)|=|D_{\rm abs}-P_{39}(\eta)|\le C\eta^{40},
 \qquad
 C_{39}=\frac{158984891195930975439251103025669447645305}{2^{111}} .
\]
Here \(D_+=1-S/(2\sqrt2)\), \(D_{\rm abs}=1-|S|/(2\sqrt2)\), and \(C_{39}\) is the degree-39 coefficient of \(P_{39}\). This yields an asymptotic upper bound on both finite-word infima. The global fixed-retention crossing remains open. [Pinned model](inputs/pinned.lean) · [Exact polynomial and candidate jets](runs/exact/stdout)

## Exact loss, phase tolerance and address word

Let \(F_s(\eta,y)\) be the loss of the pure plus inlet matched to terminal \(y=\log(V/U)\) through chronological suffix \(s\). The terminal phase map at zero defect is the identity on pure states. The analytic inverse gives \(F_s\) near \((0,0)\). Its zero-defect value is \(1-(1+\tanh^2(y/2))^{-1/2}\), with curvature \(1/4\) at the origin.

The two exact rational recurrences, normalized by the plus trace and the full trace, recompute all four winning R634 37-row parents and twelve one-row left extensions. Their loss jets agree through degree 39 and reproduce \(P_{38}\) through degree 38 for all sixteen references. Differentiating the plus-trace recurrence and dividing by the terminal phase derivative gives the same matched slope for all sixteen,
\[
 F_{s,y}(\eta,Y_{19})=a_{20}\eta^{20}+O(\eta^{21}),\qquad
 a_{20}=-25673557152472516815/2^{56}.
\]
The polynomial \(Y_{20}=Y_{19}-4a_{20}\eta^{20}\) yields the same loss jet through degree 39. For \(e=y-Y_{19}\), the loss error is \(O(\eta^{20}|e|+e^2)\), so matching through degree 19 suffices to compute through degree 39. The replay checks this by increasing match precision. The signed phase controls at \(e=\pm\eta^{19}\) give a degree-38 penalty \(1/8\). A shift \(u\eta^{20}\) preserves the coefficients through degree 39 and changes degree 40 by \(a_{20}u+u^2/8\). Bank thirteen hands off an \(O(\eta^{19})\) deficit. Bank fourteen brings it to \(O(\eta^{20})\) at \(Y_{19}\), giving a loss cost \(O(\eta^{40})\). [Original R634 jets](inputs/r634-exact.json) · [New jets, phase polynomials and signed controls](runs/exact/stdout)

For the twelve extensions a prepended side adds \(2^{-78}\) and a prepended center adds \(2^{-76}\) to the parent's degree-39 value. The initial smaller-plus mass coefficient \(1/64\) or \(1/16\) acquires 36 side factors \(1/4\), one center factor \(1/2\), and loss weight two. The center removes the leading discrepancy in the minus mass. The gaps in the candidate set are \(0,3/2^{78},327677/2^{74},5242835/2^{78}\) with multiplicities \(4,2,4,2\). The full R634 attachment has the third gap.

Forward least-prefix search and backward viability on the pinned 576-product graph give the same shortest positive lifts of the four winners, with lengths \(39,40,39,40\) in suffix order. Take the lexicographically first among the shortest lifts,
\[
 \mathcal A=[0]^3[8]^{34}[1,37],
 \qquad s=\mathtt{00101010101010101010101010101010101021}.
\]
The full attachment has 38 sides, one center and entering lag \(-31\). Each preceding block returns to identity. The terminal pullback \(+B\) and chart \(U>0,\ V>|T|\) give \(S/(2\sqrt2)=(U+V)/2>0\). [Lifts and endpoint counts](runs/exact/stdout) · [Graph, seed and chart equations](inputs/r623_audit.py)

## Counts and coarse phase for the new attachment

Reserve all fine banks before coarse selection. Use \(Y_{19}-\eta^4/64\) through the medium stage and \(Y_{19}\) in the fine stage. For \(c=1-\eta\) set
\[
 H=\log(4/3),\quad \ell=\log((1-\eta/2)/c),\quad
 \Delta=\log(1+\eta^2/(4c)),\quad Q=\lfloor H/\ell\rfloor,\quad
 \theta=H/\ell-Q,\quad X=(4+\theta)\ell/\Delta,\quad k=\lfloor X\rfloor.
\]
Use \(m=k+((39-Q-k)\bmod 2)\), \(n=Q-4+3m\), \(N=\lfloor5/(8\eta)\rfloor\), and \(K=\lfloor1/(68\eta)\rfloor\). Partition \(m-7\) into one positive odd cluster when odd or \(1,m-8\) when even. With \(p\) clusters, the free side budget \(2h=n-m-14-38-p-8N-136K\) is even by \(p\equiv m-1\bmod2\) and \(n\equiv39\bmod2\). A cluster with \(b\) centers is \([11]A^{(b-1)/2}[16]\), with \(A=(0,10)\). Let \(F=(1,26)\), \(J=(8,0,1,58)\), \(J'=(11,16,11,16)\). The word consists of the clusters, then \(A(JA)^g(J'A)^{3-g}A^{h-j}F^j\), \(N\) medium blocks, \(K\) fine slots and \(\mathcal A\). The medium alternatives are \(AFAF,AAFF\). The fine alternatives of size \(a=2,3,4\) are \(A^{36-a}F^{32}A^a,A^aF^{32}A^{36-a}\). They have 136 sides and lag eight and return to identity. [R634 phase schedule](inputs/R634-PROOF.md) · [Full block formulas](inputs/R628-PROOF.md)

Uniformly over \(0\le\theta<1\), the count expansions give \(m\eta=8+2\theta+O(\eta)\), \(2h\eta=2H+9+4\theta+O(\eta)\), \(n\eta=2H+24+6\theta+O(\eta)<31\). In units \(8y/\eta^2\), the nominal term \(8\Delta(m-X)/\eta^2\) lies in \([-2,2]+O(\eta)\), and the lag adds \(\eta(2h-4j+8+g+8K-31)+O(\eta)\). It decreases by one lag unit along \(4j+3-g\), including the carry. Traversing from low phase to high phase gives steps \(\eta^3/8+O(\eta^4)\), covered by the medium span \(5\eta^3/32+O(\eta^4)\). The scaled high and low coarse endpoints are bounded below by \(2H+7+2/17+O(\eta)\) and above by \(-2H-7+2/17+O(\eta)\), respectively. The strict lower predecessors at the coarse and medium weak crossings leave a fine deficit in \([\eta^4/64,(17/64+o(1))\eta^4]\). Replacing \(O(\eta^{-2/3})\) fine slots costs \(O(\eta^{13/3})\), from a uniform \(O(\eta^5)\) substitution cost at the mixed four-address contacts. The fine span is at least \((16/51-o(1))\eta^4\). [Phase bounds and reserves](inputs/R630-PROOF.md) · [New parity, endpoint and reset replay](runs/phase/stdout)

For a cut \(\beta=4,6,8\) rows into slot \(i\), the backward leading coefficient is \(68(K-i)-\beta/2+38/2-1\), at least \(82\) when \(K-i\ge1\). The interior grid is \(x_i=-1+i/K+O(\eta)\). These bounds preserve the early phase brackets for the new attachment. The later reservations have fixed separation between anchor neighborhoods and occupy \(o(K)\) slots. Stages through twelve leave \(0\le Y_{19}-y_{\rm end}=O(\eta^{18})\) with the last two banks in their initial settings. At a \(Q\) reset the new cell has \(\theta=0\) at equality. Inside a cell, \(X\) decreases because its positive numerator \(H+(4-Q)\ell\) decreases and \(\Delta\) increases. The floor takes the integer at equality, and when \(k\) decreases by one, \(m\) retains its value or drops by two. The uniform margins and bounded floor errors cover simultaneous resets. [Earlier stage brackets and resets](inputs/R633-PROOF.md) · [R634 transport to \(Y_{19}\)](inputs/R634-PROOF.md)

## R634 bank thirteen and bank fourteen

Start with \(U_0=A^{32}F^{32}A^4\), \(V_0=A^4F^{32}A^{32}\) and concatenate chronologically \(U_{j+1}=U_jV_j,\ V_{j+1}=V_jU_j\). At the cut eight rows into a guarded size-four slot the previous eight addresses and next eight addresses form \(A^8\). Bank thirteen uses sixteen common physical rows. Bank fourteen includes the physical row immediately before those rows, which is row 0 for both slot variants. In \(U_0\) that extra row is the last row of \(F\). Thus the cuts have sixteen or seventeen common physical rows as appropriate, including the actual cut in the trailing guard. Their products are identity. The replay reproduces R634's exact bank records and tests the guarded words with the new continuation. [R634 proof](inputs/R634-PROOF.md) · [Original phase replay](inputs/r634-phase.json) · [New phase replay](runs/phase/stdout)

The matched scalar phase maps on a compact strip satisfy \(D_0=V_0-U_0=\eta^5 f_4+O_{C^r}(\eta^6)\) with \(f_4=56\operatorname{sech}^2x\), and both have translation \(68\eta+O_{C^r}(\eta^2)\) and derivative \(1+O_{C^r}(\eta^3)\). Adding the seventeenth row to the matched chart changes equal-phase mass by \(O_{C^r}(\eta^{18})\), hence the slot phase by \(O_{C^r}(\eta^{19})\). Since chronological order reverses map composition,
\[
 D_{j+1}=U_j\circ V_j-V_j\circ U_j
        =-2^j68\eta D_j'+O_{C^r}(\eta^2\|D_j\|_{C^{r+2}}).
\]
On nested compacts finite induction yields
\[
 D_{13}=-2^{78}68^{13}\eta^{18}f_4^{(13)}+O_{C^r}(\eta^{19}),\qquad
 D_{14}= 2^{91}68^{14}\eta^{19}f_4^{(14)}+O_{C^r}(\eta^{20}).
\]
The signed moments and the chronological signs agree. [Analytic slot law](inputs/R628-PROOF.md) · [Sixteen-row phase proof](inputs/R632-PROOF.md) · [Seventeen-row phase proof](inputs/R634-PROOF.md)

The common-row bounds are \(m_{i+1}=O(\eta m_i+\eta^2|\delta y_i|)\) and \(\delta y_{i+1}-\delta y_i=O(\eta m_i+\eta^3|\delta y_i|)\), with \(m_i\) the unscaled mass difference. Matching at equal exit phase, the backward phase maximum on a fixed block is \(O(\eta)\) times the remaining mass maximum. Substitution gives a contraction \(O(\eta)\) per row. From initial mass gap \(O(\eta^2)\), the cut graph error after \(q\) rows is \(O(\eta^{q+2})\), and slot phase tracking costs \(O(\eta^{q+3})\). The same phase order holds over a tile with a fixed number of slots. At the successor cut the alternative masses differ by \(O(\eta^{q+2}+\eta^2|\delta y|)\). On the common continuation of \(O(\eta^{-1})\) rows, the geometric mass sum and absorption of \(O(\eta^2)\) times the phase maximum give at most \(O(\eta^{q+3}+\eta^2|\delta y|)\) further phase change. This yields the physical errors \(O(\eta^{19})\) and \(O(\eta^{20})\), respectively, including the new attachment and uniformly in other switch settings. [Compact transport bounds](inputs/R629-PROOF.md) · [R634 cut proof](inputs/R634-PROOF.md)

Writing \(f_4^{(j)}=56(1-t^2)L_j(t)\) for \(t=\tanh x\), the independent recurrence \(L_{j+1}=((1-t^2)L_j)'\) gives \(L_{13}\) signs \((-,+)\) at \((-323/1000,-161/500)\) and \(L_{14}>0\) there. It gives \(L_{14}\) signs \((+,-)\) at \((-77/500,-153/1000)\) and \(L_{15}<0\) there. Both anchors \(x_j\) are simple and separated from all previous anchors. To the right of \(i_j=\lfloor K(1+x_j)\rfloor\), the cut phase at offset \(d\) is \(x_j+68d\eta+O(\eta+d\eta^2)\). With the checked signs and transport, \(V_j\to U_j\) raises terminal phase by
\[
 a_j d\eta^{j+6}+O(\eta^{j+6}+d\eta^{j+7}+d^2\eta^{j+7}),\qquad
 a_j=2^{j(j-1)/2}68^{j+1}|f_4^{(j+1)}(x_j)|>0.
\]
[Exact signs, derivative bounds and separations](runs/phase/stdout)

Use \(M=2^j\), \(B_0=\lfloor\eta^{-2/3}\rfloor\) and its floored halvings \(B\ge D_j\) for a sufficiently large fixed \(D_j\ge32M\). Reserve \([i_j+B,i_j+2B)\), with two guards, \(\lfloor(B-2)/M\rfloor\) tiles initially \(V_j\), and \(U_0\) fill. For small \(\eta\), each gain lies in \([a_j B\eta^{j+6}/2,3a_j B\eta^{j+6}]\). The initial span is at least \(a_jB_0^2\eta^{j+6}/(4M)\), of order \(\eta^{53/3}\) or \(\eta^{56/3}\), covering orders 18 and 19, respectively. At the next radius \(B'\), \(B'^2>12M(2B'+1)\ge12MB\) covers the previous largest step for both parities. The minimum margins at \(32M\) are \(17179770880\) and \(68719280128\). Keep an exact hit or the lower predecessor at each window. The last radius is below \(2D_j\), and the final nonnegative deficit is at most \(6a_j D_j\eta^{j+6}\). This gives the \(18\to19\to20\) handoff with the actual R634 schedule. [R634 packing proof](inputs/R634-PROOF.md) · [Recomputed packing and activation](runs/phase/stdout)

## Fixed-depth physical transfer

Across the last 38 rows, match the pure-start path to the seeded path's terminal \(z=\tanh(y/2)\). Both paths have \(z=O(\eta)\) throughout the suffix, and the invariant \(b+q\le2\eta^2,\ |T|\le\sqrt2q\) controls the scaled masses. Let \(d_i\) be their difference in scaled sup norm, and \(M_i,H_i\) the remaining maxima of \(d_j,|\delta z_j|\). The inherited local row bounds and backward summation give
\[
 d_{i+1}\le2\eta d_i+|\delta z_i|,\qquad H_i\le38\eta^2 M_i+76\eta H_i.
\]
For \(\eta\le1/304\) inside the derivative neighborhood, \(H_i\le76\eta^2 M_i\), and all later \(d_j\le3\eta M_i\). Thus \(M_i=d_i\) and \(d_{38}\le3(3\eta)^{38}\) since the pure inlet has zero small masses. At equal \(z\) the loss \(1-(1-2b-q)/\sqrt{1+z^2}\) changes by at most \(3\eta^2d_{38}\le9\cdot3^{38}\eta^{40}\). Together with the matched Taylor bound this proves the uniform witness. [Local row bounds](inputs/R630-PROOF.md#uniform-physical-lower-bound) · [Transfer arithmetic](runs/exact/stdout)

## Outward finite probe

The fixed word \(A^{1167}\mathcal A\) has length 2373 and pullback \(+B\). Two 7400-bit outward dyadic recurrences certify the following bounds throughout the same closed defect interval of radius \(2^{-7100}\) around the exact rational center in the receipt, approximately \(0.0002427254704052115782\). The retention interval has the same radius. The enclosure of \(2\operatorname{atanh} z\) uses its positive series and a geometric upper tail. Both recurrences give
\[
 \frac{S}{2\sqrt2}>\frac{99}{100},\qquad
 \frac{97}{300}<\frac{Y_{19}-y}{\eta^{20}}<\frac{103}{300},\qquad
 112231686\le\frac{D_+-P_{39}(\eta)}{\eta^{40}}
          =\frac{D_{\rm abs}-P_{39}(\eta)}{\eta^{40}}\le112231687 .
\]
The secant iteration only selects the rational argument. The outward calculations certify the interval and \(n\eta<31\). The uniform small-defect proof chooses a finite word at each defect using the phase schedule above. [Exact rational endpoints, word and gauge receipts](runs/interval/stdout)

## Replay records

Each replay retains its inputs, executable source snapshot and hashes, invocation, original stdin, stdout and stderr, and an exit of zero. Books verification uses hosted CI and Pages. [Exact invocation](runs/exact/invocation.json) · [Phase invocation](runs/phase/invocation.json) · [Interval invocation](runs/interval/invocation.json)

The scientific-critical-thinking skill guided the evidence and scope audit. Timothy Kassis, Vinayak Agarwal, Yuhuan He, Darshil Patel and Aubrey M. Brueckner (2026), *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*. [arXiv:2609.00065](https://arxiv.org/abs/2609.00065)

## Full polynomial

Write \(P_{39}(\eta)=\sum_{k=0}^{39}c_k\eta^k\).

| \(k\) | \(c_k\) |
| ---: | ---: |
| 0 | `0` |
| 1 | `0` |
| 2 | `7/32` |
| 3 | `19/64` |
| 4 | `621/2048` |
| 5 | `2269/8192` |
| 6 | `15985/65536` |
| 7 | `8147/32768` |
| 8 | `1436639/4194304` |
| 9 | `19062249/33554432` |
| 10 | `131665715/134217728` |
| 11 | `908470699/536870912` |
| 12 | `50102424777/17179869184` |
| 13 | `173804898101/34359738368` |
| 14 | `4882184322501/549755813888` |
| 15 | `1085256269027/68719476736` |
| 16 | `3989643753390221/140737488355328` |
| 17 | `28779052168727927/562949953421312` |
| 18 | `415450938806449365/4503599627370496` |
| 19 | `748194148681583201/4503599627370496` |
| 20 | `42991309999525928349/144115188075855872` |
| 21 | `616176452095844629867/1152921504606846976` |
| 22 | `4414406098033311665169/4611686018427387904` |
| 23 | `15846115126991367625575/9223372036854775808` |
| 24 | `3653751445089615902873721/1180591620717411303424` |
| 25 | `6602135370126709463648755/1180591620717411303424` |
| 26 | `381729128261329194155258345/37778931862957161709568` |
| 27 | `1373174357077153206768748539/75557863725914323419136` |
| 28 | `78465481079418551915457511657/2417851639229258349412352` |
| 29 | `558404099176442216236121586477/9671406556917033397649408` |
| 30 | `8016236108369590087780261379981/77371252455336267181195264` |
| 31 | `7364681577585769245479045188563/38685626227668133590597632` |
| 32 | `7094903236598125744402760801996787/19807040628566084398385987584` |
| 33 | `105859537543538777096078903891353905/158456325028528675187087900672` |
| 34 | `735447707223223799382845087193854643/633825300114114700748351602688` |
| 35 | `4462765251027327067331075867749057229/2535301200456458802993406410752` |
| 36 | `198251716983575095594098536209643050991/81129638414606681695789005144064` |
| 37 | `812520794547386557027106645079951269029/162259276829213363391578010288128` |
| 38 | `47874110822378326792163292602962895571851/2596148429267413814265248164610048` |
| 39 | `158984891195930975439251103025669447645305/2596148429267413814265248164610048` |
