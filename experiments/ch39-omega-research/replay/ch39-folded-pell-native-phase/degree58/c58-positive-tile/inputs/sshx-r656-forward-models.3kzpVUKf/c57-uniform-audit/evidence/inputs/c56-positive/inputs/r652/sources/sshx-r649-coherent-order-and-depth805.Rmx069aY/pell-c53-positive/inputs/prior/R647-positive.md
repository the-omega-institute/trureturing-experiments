# Degree-51 positive finite-word Pell witness

For every sufficiently small real \(0<\eta<\eta_0\), there is a finite native addressed word with length \(n\), \(n\eta<92/3\), positive physical score \(S\), and
\[
D_+=D_{\rm abs}=P_{51}(\eta)+O(\eta^{52}),\qquad
P_{51}(\eta)=P_{50}(\eta)+
\frac{86761969942195236925016535609245287748301354301027112856721}{2^{148}}\eta^{51}.
\]
The threshold is implicit and the remainder is uniform in \(\eta\). The model uses the definite-sheet seed \(ww^{\mathsf T}/10\) with \(w=(2,1,1,-2)^{\mathsf T}\), the sheet-blind reader \(B=ZZ+ZX+XZ-XX\), the 64 zero-based native addresses at revision \(\mathtt{33b070763fe518b562f133e8d4abe9b2ea54f734}\), and common retention \(1-\eta\). Chronological gate products accumulate on the left. In the moving frame each beat swaps the sheet, applies the pulled-back pinch and squares with trace normalization. The losses are \(D_+=1-S/(2\sqrt2)\) and \(D_{\rm abs}=1-|S|/(2\sqrt2)\). The global fixed-strength crossing remains open. [Exact arrays](inputs/exact51.json) · [Pinned model](inputs/r646/inputs/r645-positive/inputs/pinned.lean)

## C50 audit and C51 coefficient

The preserved R646 exact and phase programs reproduce their archived outputs byte for byte. The C50 coefficient, all lower coefficients, and the complete \(Y_{25}\) phase agree with the R646 uniform certificate. In the phase proof, the identity frame at a new common continuation ensures the same row sequence for both trajectories. Its effect on a coarse step also requires a mass estimate at that continuation. The one-common-row bound below gives the missing order calculation, including across the coarse carry. The coarse search takes the *reverse* of the listed decreasing lag order. The medium comparison below uses explicit entry and successor cuts. These details retain the R646 degree-50 coefficient and phase error. [R646 positive proof](inputs/r646/PROOF.md) · [R646 uniform coefficients](inputs/r646/uniform-coefficients.json) · [Exact replay](runs/audit50-exact/stdout) · [Phase replay](runs/audit50-phase-verified/stdout)

For each of the four degree-50 winners, prepend any one of the three rows. Compute the critical inlet by formal Newton modulo \(\eta^{26}\) in the \(U=1\) gauge. The recurrence uses the three pulled-back pinches followed by block squaring. Independently, for the selected strict suffix, its reflection, and the suffix of the existing R646 attachment, start in the rational pure-inlet variable \(u\). The pre-normalization chart coordinates in this variable are
\[
p=1+u^2,\quad q=T=0,\quad U=1-u^2-2u,\quad V=1-u^2+2u .
\]
Trace-normalize after each square, compute the inlet slope and curvature with exact centered differences, and invert the curvature by formal Newton. At zero defect \(\eta=0\) both charts have nonzero inlet Hessian and nonzero inlet-to-exit phase derivative. The analytic critical inlet differs from each computed jet by \(O(\eta^{26})\). Stationarity makes the resulting loss error \(O(\eta^{52})\), allowing both charts to calculate through degree 51.

All twelve children share \(P_{50}\) and the critical terminal phase \(Y_{25}\) through degree 25. A prepended side adds \(2^{-102}\) to the respective parent's degree-51 coefficient. A prepend of row 2 adds \(2^{-100}\). With the two reflections included, the four gaps relative to the least coefficient are
\[
0,\qquad 3/2^{102},\qquad
20971517/2^{98},\qquad 20971517/2^{98}+3/2^{102},
\]
with multiplicities \(4,2,4,2\). Take \(s=(10)^{24}21\) from the least class. The existing R646 attachment has the last 50 rows \(00(10)^{23}21\), another member of that class. The fixed-phase calculation uses a third projective recurrence and a rational terminal Cayley match. It reproduces the degree-51 vector for \(Y_{25}\) and \(Y_{25}\pm\eta^{26}\). Dropping the degree-25 term increases degree 50 by \(([\eta^{25}]Y_{25})^2/8>0\). [Exact derivation](derive51.py) · [Fixed-phase controls and classes](runs/exact51-verified/stdout)

## Native word and length

Let
\[
A=(0,10),\quad F=(1,26),\quad J=(8,0,1,58),\quad J'=(11,16,11,16).
\]
Each returns to the identity frame and their row traces are \(00,10,2200,2020\). Use the attachment
\[
\mathcal A=A[0]^3[8]^{48}[1,37],\qquad
{\rm rows}(\mathcal A)=00000(10)^{24}21.
\]
It has 55 rows with 54 sides, one center and entering lag \(-43\) from row 0. Its terminal doubled product is
\[
\begin{pmatrix}
1&1&-1&-1\\
1&1&1&1\\
-1&1&1&-1\\
-1&1&-1&1
\end{pmatrix}.
\]
Conjugating the physical reader back by this product, with the factor \(1/2\) on each side, gives \(+B\). Every preceding block closes to identity. Thus the physical chart signs \(U>0,\ V>|T|\) give \(S/(2\sqrt2)=(U+V)/2>0\). [Chronological gate checks](runs/phase51/stdout) · [Physical invariant](inputs/r646/inputs/r645-positive/inputs/R641-uniform.md)

Set \(H=\log(4/3)\), \(c=1-\eta\), \(\ell=\log((1-\eta/2)/c)\), and \(\Delta=2\ell+\log c=\log(1+\eta^2/(4c))\). Form
\[
\begin{gathered}
Q=\lfloor H/\ell\rfloor,\quad \theta=H/\ell-Q,\quad
X=(4+\theta)\ell/\Delta,\quad k=\lfloor X\rfloor,\\
m=k+((55-Q-k)\bmod2),\quad n=Q-4+3m,\\
N=\lfloor5/(8\eta)\rfloor,\quad K=\lfloor1/(68\eta)\rfloor .
\end{gathered}
\]
Split \(m-7\) into one odd part if odd and \(1,m-8\) otherwise. For each such part \(b\), use the cluster \([11]A^{(b-1)/2}[16]\) with trace \(2^b0\). With \(p_{\rm cl}\) clusters set \(2h=n-m-14-54-p_{\rm cl}-8N-136K\). This is even because \(n\) is odd and \(p_{\rm cl}\equiv m-7\bmod2\). After the clusters use \(A(JA)^g(J'A)^{3-g}A^{h-j}F^j\) for \(0\le g\le3,\ 0\le j\le h\). Next use \(N\) medium blocks from \(AFAF,AAFF\), \(K\) fine slots, then \(\mathcal A\). At size \(a\in\{2,3,4,5,6\}\) the fine choices are \(A^{36-a}F^{32}A^a\) and \(A^aF^{32}A^{36-a}\), with 136 side rows, identical frame returns and lag eight. The total length is \(m-7+p_{\rm cl}+20+2h+8N+136K+55=n\) and the center count is \(m\).

Uniformly in the cell \(m\eta=8+2\theta+O(\eta)\) and \(2h\eta=2H+9+4\theta+O(\eta)\). All counts used above are valid at small \(\eta\). The formula gives \(|m-X|\le1\) even at integer \(X\), and assigns \(\theta=0\) at an exact cell reset. The bounds \(\eta/2\le\ell\le\eta/(2c)\), \(\log(1+x)\ge x/(1+x)\) for \(x\ge0\), give \(Q\eta\le2H-\theta\eta\) and \(X\eta\le(4+\theta)(2+\eta^2/(2c))\). Therefore for \(0<\eta\le1/16\),
\[
n\eta\le30+2H-\eta+15\eta^2/(2c)\le30+2H-\eta/2<92/3.
\]
This covers simultaneous floor changes and parity carries. [Exact count and gate probes](runs/phase51/stdout)

## Phase through bank nineteen

Write \(y=\log(V/U)\), let \(\mathcal T=Y_{25}-\eta^{26}\), and use the unscaled mass \(\mu=(b,q,T)\). All physical phases stay in a fixed compact interval because the seed phase is \(-H\) and the per-row drift has absolute value at most \(-\log c\). There \(\mu=O(\eta^2)\) by the physical invariant. Differentiating the row map on nested compact intervals gives \(O(\eta)\) and \(O(\eta^2)\) for the mass update derivatives in mass and phase, and \(O(\eta)\) and \(O(\eta^3)\) for those of the phase increment. Sum the mass recurrence forward and the phase recurrence along a common continuation to obtain the phase comparison
\[
\delta y_{\rm out}-\delta y_{\rm in}
=O\big(\eta\|\delta\mu_{\rm in}\|+\eta^2|\delta y_{\rm in}|\big)
\]
for \(O(\eta^{-1})\) common rows. For \(p\) fixed common rows followed by a cut, the backward phase inequality at a matched exit and the forward mass inequalities contract an \(O(\eta^2)\) initial mass difference to \(O(\eta^{p+2})\). Matching pure references through that guard gives an analytic mass graph with \(O(\eta^2)\) phase derivative. Thus without matching the two actual exit phases, the mass gap at the cut is bounded by \(O(\eta^{p+2}+\eta^2|\delta y|)\). [Inherited compact and common-row estimates](inputs/r646/inputs/r645-positive/inputs/R612-brackets.md#uniform-compact-chart-and-count-switches)

The nominal phase is \(\Delta(m-X)\). On a side of sign \(e\in\{1,-1\}\) the correction to \(\ell\) is \(\log(1+e\eta T/((2-\eta)V))\). Directly from the pinch and square, after an earlier side of sign \(e'\), \(T/V=e'\eta^2/4+O(\eta^3)\) uniformly on the compact. After a center it is \(O(\eta^4)\). The seed has \(T=0\). Thus the phase is the nominal term plus \(\eta^3/8\) times the lag, up to \(O(\eta^3)\) from the sum of \(O(\eta^4)\) corrections and the choice of entering sign at the seed. The new attachment gives lag \(2h-4j+8+g+8K-43\). In \(8y/\eta^2\) units the high endpoint is at least \(2H+7+2/17+O(\eta)\) and the low endpoint at most \(-2H-7+2/17+O(\eta)\).

For a bounded replacement with the same row counts and the same actual input, the nominal terms cancel and the lag law has error \(O(\eta^4)\). Comparing \(JA\) and \(J'A\) gives lag difference one. Comparing \(A\) and \(F\) after a zero gives four. The respective trailing common-zero lengths are three and one. The mass gap at the end of either replacement is \(O(\eta^3+\eta^2|\delta y|)\) by the one-row estimate, so the terminal phase gap retains the local leading term with \(O(\eta^4)\) error. A carry replaces three \(J'A\) by \(JA\) and one \(A\) by \(F\). Telescoping the four replacements changes lag by \(3-4=-1\) with the same terminal error. Therefore lag and terminal phase decrease in the index \(4j+3-g\). Search in reverse index order, with upward terminal steps of \(\eta^3/8+O(\eta^4)\).

For the medium comparison the gate blocks share their first two zero rows. Compute pure-inlet axes through those two rows, the rest of each block and the first two zeros of the next block. The cross-axis difference of the upper \(AAFF\) and lower \(AFAF\) has first term \(\eta^4/4\) after dividing out the pure input axes. The initial two shared rows give \(O(\eta^4)\) inlet mass mismatch at equal phase and therefore \(O(\eta^5)\) phase error on the fixed comparison. At the outgoing cut both traces end in \(01000\) and share the same cumulative frame. This cut has mass gap \(O(\eta^7+\eta^2|\delta y|)\). The terminal step is consequently \(\eta^4/4+O(\eta^5)\). The next cut is available also when the last medium block is followed by the first fine slot. The full medium span is \(5\eta^3/32+O(\eta^4)\), above a coarse step. At both stages use the shifted target \(\mathcal T-\eta^4/64\). Take the predecessor of the first weak crossing or its exact hit. The resulting deficit to \(\mathcal T\) lies in \([\eta^4/64,(17/64+O(\eta))\eta^4]\). [Local phase coefficients and gate cuts](runs/phase51/stdout)

Fix fine slot zero to the first size-two choice. Every mixed cut four addresses into a later slot has nine common preceding zeros and identity frame. The contact four addresses into \(\mathcal A\) has nine common preceding zeros and the same product across choices. The exact mixed cross-axis jets agree below degree five. The ordinary size-two gain is \(64\eta^5\operatorname{sech}^2 x+O(\eta^6)\) at inlet phase \(x\). The \(O(B_0)\) reserved slots for all higher banks, with \(B_0=\lfloor\eta^{-2/3}\rfloor\), are \(o(K)\). The ordinary fine span is at least \((16/51-o(1))\eta^4\) by \(\cosh^2(1)<3\), and exceeds the incoming deficit. After the medium selection every fine configuration has terminal \(y=O(\eta^3)\) from its total \(O(K\eta^5)\) variation.

Counting backward for a cut \(\beta\) rows into slot \(i\) gives the uniform grid
\[
x_i=y_{\rm end}-[136(K-i)-\beta+54]\ell-\log c+O((K-i+1)\eta^3)
=-1+i/K+O(\eta).
\]
At the right edge the distance coefficient \(68(K-i)-\beta/2+27-1\) is at least 88 for \(\beta=4,6,8,10,12\). The interior anchor separation is \(\Theta(K)\) in slots. The bounded attachment change leaves the uniform phase bounds, right-edge signs, earlier local gains and packing valid. Apply the R646 selection through bank nineteen at \(\mathcal T\), with bank twenty at its lower settings. This gives \(0\le \mathcal T-y_{\rm end}=O(\eta^{25})\). [Earlier chronological brackets](inputs/r646/inputs/r645-positive/PROOF.md#phase-brackets-on-the-new-attachment) · [Bank eighteen](inputs/r646/inputs/r645-positive/inputs/r644-positive/R643-positive.md#bank-eighteen) · [Inherited bracket estimates](inputs/r646/inputs/r645-positive/inputs/R612-brackets.md#brackets-through-the-fine-strip)

## Bank twenty and the signed phase error

Start with size-six slots \(U_0=A^{30}F^{32}A^6\), \(V_0=A^6F^{32}A^{30}\) and cut twelve rows into a slot. Each ordered size-six seam contains 25 common zero rows through the cut, including the trailing zero of any adjacent \(F\)-run. Use actual size-six entry and successor guards. The cross-axis difference at a matched cut starts with \(192r(1-r)\eta^5\) in the pure half-trace gauge, where \(r=V_{\rm in}^2/2\) refers to the pure inlet axis. At zero defect \(r(1-r)=\operatorname{sech}^2(x)/4\). Thus the scalar slot gain is \(\eta^5 f(x)+O_{C^r}(\eta^6)\) for \(f(x)=48\operatorname{sech}^2x\), in every fixed derivative norm on the required compact interval. Each scalar map translates by \(68\eta+O_{C^r}(\eta^2)\) and has derivative \(1+O_{C^r}(\eta^3)\).

Use the chronological recursions \(U_{j+1}=U_jV_j\), \(V_{j+1}=V_jU_j\). For the scalar difference \(D_j=V_j-U_j\), chronology gives
\[
D_{j+1}=U_j\circ(U_j+D_j)-U_j\circ U_j-D_j\circ U_j .
\]
The first two terms differ by \(D_j+O_{C^r}(\eta^3\|D_j\|_{C^{r+2}})\). Expand the last term as \(D_j+2^j68\eta D_j'+O_{C^r}(\eta^2\|D_j\|_{C^{r+2}})\). Iteration with a fixed sufficiently large derivative order gives \(D_{20}=2^{190}68^{20}\eta^{25}f^{(20)}+O_{C^r}(\eta^{26})\). The sign agrees with the positive order-20 moment \(2^{190}20!\) of the chronological \(V_{20}-U_{20}\) slot choices. The guards give mass mismatch \(O(\eta^{27})\) at equal phase. Scalar tracking on the fixed \(2^{20}\)-slot tile costs \(O(\eta^{28})\). The long common suffix adds \(O(\eta^{28}+\eta^2|d_y|)\) to the phase gain \(d_y=O(\eta^{25})\). These bounds hold uniformly in other tile settings.

For \(t=\tanh x\) set \(L_0=1\), \(L_{j+1}=((1-t^2)L_j)'\). Then \(f^{(j)}(x)=48(1-t^2)L_j(t)\). At the endpoints of \((-1119,-1118)/10000\), \(L_{20}\) has signs \(-,+\), and \(L_{21}\) has a positive rational lower bound throughout. This isolates a simple root \(x_*\) of \(f^{(20)}\), lying strictly in \((-1,0)\) and separated from earlier bank anchors. Write \(i_*=\lfloor K(1+x_*)\rfloor\). At slot \(i_*+d\) the grid gives \(x=x_*+68d\eta+O(\eta+d\eta^2)\). The terminal switch from \(U_{20}\) to \(V_{20}\) is
\[
a_*d\eta^{26}+O(\eta^{26}+d\eta^{27}+d^2\eta^{27}),\qquad
a_*=2^{190}68^{21}f^{(21)}(x_*)>0 .
\]
With \(M=2^{20}\), reserve the half-open windows \([i_*+B,i_*+2B)\) at dyadic radii \(B=B_0,\lfloor B_0/2\rfloor,\ldots\) down to the last radius at least a fixed sufficiently large \(D\ge32M\). The windows fit inside the strip and are disjoint even at odd floor carries. In each place an entry guard, \(\lfloor(B-2)/M\rfloor\ge B/(2M)\) tiles initialized to \(U_{20}\), then a successor guard. Fill spare slots with \(U_0\). Each step is between \(a_*B\eta^{26}/2\) and \(3a_*B\eta^{26}\), after enlarging \(D\) and shrinking the uniform threshold. The first span is at least \(a_*B_0^2\eta^{26}/(4M)\), of order \(\eta^{74/3}\), and exceeds the incoming \(O(\eta^{25})\) deficit. If \(B'=\lfloor B/2\rfloor\ge D\), then \(B'^2>12M(2B'+1)\ge12MB\), so each next span exceeds the previous largest step.

Switch tiles chronologically within each window and retain the predecessor of the first weak crossing, with exact hits retained. The last radius is less than \(2D\). The resulting signed phase error is
\[
\eta^{26}\le Y_{25}-y_{\rm end}\le (1+6a_*D)\eta^{26}.
\]
These finite selections are defined at every exact real input in the stated interval. Given an interval name for \(\eta\), one can also dovetail interval precision and finite words ending in \(\mathcal A\) with identity prefix product. The strict predicates \(n\eta<92/3\) and \(0<Y_{25}-y_{\rm end}<(2+6a_*D)\eta^{26}\) certify a witness and one such word exists by the preceding construction. Dovetailing prevents an earlier equality from stalling the search. [Exact seams, moments, signs and packing](runs/phase51/stdout)

## Physical transfer and remainder

Match a pure plus inlet through the last 50 rows \(s\) to the actual terminal phase. In this fixed suffix the phase chart \(z=\tanh(y/2)\) has \(z=O(\eta)\) and \(x=(b,q,T)/\eta^2\) is bounded. The rational interval derivative caps reproduced in the C50 replay give
\[
\|\delta x_{i+1}\|\le2\eta\|\delta x_i\|+|\delta z_i|,\qquad
|\delta z_{i+1}-\delta z_i|\le\eta^2\|\delta x_i\|+2\eta|\delta z_i|.
\]
For the suprema \(M_i,Z_i\) on the remaining suffix, equal exit phase gives \(Z_i\le50\eta^2M_i+100\eta Z_i\). At small \(\eta\), \(Z_i\le100\eta^2M_i\), and each later mass discrepancy is at most \(3\eta M_i\). Thus the supremum occurs at \(i\), contracting by \(3\eta\) per row. The initial scaled gap and terminal loss weight are each at most three, so the physical-to-pure loss gap has absolute value at most \(9\cdot3^{50}\eta^{52}\).

For \(R=2^{-16}\), \(1/16+100R<1/8\) and \(1/125+100R<1/32\) keep the depth-50 match in the inherited analytic box. The holomorphic phase match with \(\lvert F_s\rvert\le3\) holds for \(\lvert\eta\rvert\le R,\lvert y\rvert\le1/64\). The coefficient norm of \(Y_{25}\) at \(R\) is below \(R\). Cauchy's bound on the tail of \(F_s(\eta,Y_{25})\) is \(6R^{-52}\eta^{52}\) for \(\eta\le R/2\). The phase slope there is \(O(\eta^{26})\) by the exact stationarity residual, and the phase curvature is bounded. Hence the signed physical phase displacement changes the pure loss by \(O(\eta^{52})\). The same reasoning with the old attachment's winning length-50 suffix gives a second witness using the original R646 word family. [Interval caps](runs/audit50-phase-verified/stdout) · [Analytic chart](inputs/r646/inputs/r645-uniform/PROOF.md#physical-transfer-and-remainder) · [Exact bounds](runs/phase51/stdout)

## Replays

Run from this isolated target with fresh capture names.

~~~sh
python3 -B capture.py c50-exact-repeat replay50.py exact
python3 -B capture.py c50-phase-repeat replay50.py phase
python3 -B capture.py c51-exact-repeat derive51.py
python3 -B capture.py c51-phase-repeat phase51.py
~~~

The first C50 phase replay exposed a missing companion interval input in the local snapshot. The successful replay includes that exact file and matches the archive byte for byte. Captures retain exact inputs, invocation, stdin, stdout, stderr and exit for each run. [First phase replay](runs/audit50-phase/exit) · [Verified phase replay](runs/audit50-phase-verified/invocation.json) · [Evidence hashes](evidence.sha256)
