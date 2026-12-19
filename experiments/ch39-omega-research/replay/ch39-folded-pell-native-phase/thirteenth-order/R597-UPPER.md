# Thirteenth-order positive finite upper witness

**Approve the finite upper witness.** For every sufficiently small real \(\eta>0\), the fixed Pell laboratory admits a finite chronological word of \(O(\eta^{-1})\) addresses with positive reader score and signed and absolute loss
\[
 P_{12}(\eta)+\frac{173804898101}{34359738368}\eta^{13}
       +O(\eta^{40/3}).
\]
This uses the thirteenth-order matched-suffix jet assigned to the separate coefficient review. The fixed-strength global crossing remains open.

## Native word and score

Use \(ww^{\mathsf T}/10\) with \(w=(2,1,1,-2)^{\mathsf T}\), \(B=E_{02}+E_{21}+E_{20}-E_{12}\), shared retention \(c=1-\eta\), and the 64 native gates pinned at \(\texttt{33b070763fe518b562f133e8d4abe9b2ea54f734}\). The replay parses the pinned matrices directly. It extracts each row by matching the unordered column projectors of \(P_i^{\mathsf T}\) to the frame projectors, with \(P_i=G_{a_i}P_{i-1}\). This implements the chronological pullback of the laboratory row zero. The tail addresses are
\[
 (0,0,0,8,8,8,8,8,8,8,8,1,37).
\]
They produce row string 0001010101021 and terminal product
\[
 P=\frac12\begin{pmatrix}
 1&1&-1&-1\\
 1&1&1&1\\
 -1&1&1&-1\\
 -1&1&-1&1
 \end{pmatrix}.
\] In particular \(P^{\mathsf T}BP=B\). The last twelve rows are 001010101021, one of the supplied minimizing suffixes. The thirteen rows contain twelve sides and one center. Using signs \(s(0)=1,s(1)=-1,s(2)=0\), their internal lag sum is \(-6\), and the entering edge from row 0 adds \(+1\). The exact replay also checks the reversed address order and enumerates terminal products of the bare twelve rows from identity. [Pinned laboratory transport](replay-2/inputs/transport.lean) · [Exact matrix output](replay-2/stdout.json)

An odd cluster of \(b>0\) centers has addresses \((11)A^{(b-1)/2}(16)\), where \(A=(0,10)\), and yields \(2^b0\) with identity product. Take \(F=(1,26)\), \(U=(8,0,1,58)\), and \(V=(11,16,11,16)\). Follow the clusters by \((AU)^g(AV)^{3-g}A^{h-j+1}F^j\), followed by \(N\) medium blocks and \(K\) fine blocks. The medium choices are \(AFAF,AAFF\) and the fine choices are \(A^{34}F^{32}A^2,A^2F^{32}A^{34}\). Each block returns the prefix matrix to identity and ends in row 0. Every choice therefore has the same positive terminal pullback and the same number of centers and addresses. [Exact block output](replay-2/stdout.json)

The pinned frame projections give the five-coordinate pinch laws on the normalized chart. A side replaces \(v\pm t\) by \((a\pm s\eta/2)(v\pm t)\), where \(a=1-\eta/2\), and multiplies \(u\) by \(c\). A center multiplies \(v,t\) by \(c\) and keeps \(u\). The squaring step multiplies pinched \(u,v\) by the plus trace and \(t\) by the minus trace, with a shared positive divisor. The pinch has trace one and dominates \(c\) times the input. If mass outside the dominant eigenvalue is \(d\le 2\eta^2\), the post-square mass is at most \([(\eta+d)/(1-\eta-d)]^2\le2\eta^2\) for small \(\eta\). The pinched Rayleigh quotient along the prior dominant plus eigenvector is above \(1/2\), so the plus trace exceeds the minus trace. From the seed this preserves \(u,v>0\) and \(v\ge|t|\), and the score for the pulled-back reader is \(2(u+v)>0\). Thus signed and absolute losses agree on the word. [Exact chart checks](replay-2/stdout.json) · [Prior chart estimates](replay-2/inputs/r594-review.md)

## Counts and coarse phase endpoints

Put \(\ell=\log(a/c)\), \(\Delta=2\ell+\log c>0\), \(Q+\theta=\log(4/3)/\ell\) with \(0\le\theta<1\), and \(X=(4+\theta)\ell/\Delta\). If \(k=\lfloor X\rfloor\), take \(m=k+((k+Q+1)\bmod 2)\) and \(n=Q-4+3m\). Then \(n\) is odd and the seed angle \(-\log(4/3)\) plus \(n-m\) nominal side increments and \(m\) center increments is \(\Delta(m-X)\). The parity choice gives \(|m-X|\le1\), including \(X\) integer. Inside a cell \(X\) increases with \(\theta\), because \(\Delta=2\ell-\log(2e^\ell-1)\) is strictly convex with \(\Delta(0)=0\), so \(\Delta/\ell\) increases with \(\ell>0\). At \(X=k\) with \(k+Q\) odd the choices just before, at, and just after the boundary are \(k,k,k\). For even \(k+Q\) they are \(k-1,k+1,k+1\). At a phase reset use the new integer \(Q\) and \(\theta=0\). Every reserve uses the floor at its exact argument, including simultaneous equality.

Allocate \(m-7\) centers to one odd cluster when \(m\) is even and to clusters of sizes \(1,m-8\) when \(m\) is odd. For small \(\eta\) these are positive. Let \(p\) count the clusters. They use \(m-7+p\) addresses. The strip uses \(20+2h\) addresses and six centers, and the tail uses 13 addresses and one center. For \(N=\lfloor5/(8\eta)\rfloor\) and \(K=\lfloor1/(68\eta)\rfloor\), the free count is
\[
 2h=n-m-26-p-8N-136K.
\]
It is even by \(p\equiv m-7\pmod2\). Write \(T=2\log(4/3)\). Since \(\ell=\eta/2+O(\eta^2)\) and \(\Delta=\eta^2/4+O(\eta^3)\), the uniform length and free-pair estimates are \(n\eta=T+24+6\theta+O(\eta)\) and \(2h\eta=T+9+4\theta+O(\eta)\). In particular the free count is positive eventually.

Count each block's entering edge once. The clusters contribute zero. A joined gadget contributes \(3\) and a split gadget \(2\). Each free \(A\) contributes \(2\) and each \(F\) contributes \(-2\). The medium blocks contribute zero and a fine block contributes \(8\). Adding the tail gives
\[
 S_1=2h-4j+g+3+8K.
\]
Index the coarse choices by \(d=4j+3-g\), \(0\le d\le4h+3\). The lag sum drops by one at every step, including the rollover that changes three gadgets and converts one \(A\) to \(F\). The exact replay tests 3,240 native length, center, and lag cases over both cluster parities, multiple reserve counts, and all coarse choices for each tested free length. [Exact count output](replay-2/stdout.json)

The phase increment on a side is \(\ell+\log(1+s\eta t/(2av))\), and on a center it is \(\log c\). The invariant \(|t/v|\le1\) gives bounded phase along the \(O(\eta^{-1})\) words. The minor-mass bound and bounded phase then give \(t/v=O(\eta^2)\), so the actual and nominal phases differ by \(O(\eta^2)\) throughout. The reviewed coarse expansion has nominal endpoint \(\Delta(m-X)\), cubic contribution \(\eta^3 S_1/8\), and a degree-four sum of bounded local terms with cumulative error \(O(\eta^4)\). The endpoint contribution of that sum is \(O(\eta^3)\). A coarse step changes only a bounded number of equal-count slots and their row neighborhoods. The nominal phase is unchanged outside the edited slots, which makes the change of the degree-four sum \(O(\eta^4)\). Hence the decrease is \(\eta^3/8+O(\eta^4)\). [Reviewed coarse expansion](replay-2/inputs/r594-review.md)

The extreme lag sums are \(2h+6+8K\) and \(-2h+3+8K\). Using \(|8\Delta(m-X)/\eta^2|\le2+O(\eta)\) and \(8K\eta=2/17+O(\eta)\) gives
\[
 \frac{8y_{\rm high}}{\eta^2}\ge T+7+4\theta+\frac2{17}-C\eta,\qquad
 \frac{8y_{\rm low}}{\eta^2}\le -T-7-4\theta+\frac2{17}+C\eta.
\]
Both margins are uniform. The \(O(\eta^3)\) intermediate target therefore lies strictly inside the coarse bracket.

## Medium and fine phase endpoints

Take \(y_{\rm opt}=3\eta^3/16+15\eta^4/64+301\eta^5/2048+253\eta^6/2048\) and intermediate target \(y_{\rm opt}-\eta^4/64\). The first coarse choice at or below the intermediate target leaves a shortfall at most \(\eta^3/8+O(\eta^4)\). After the common suffix the medium increment is \(\eta^4/4+O(\eta^5)\) and its total span is \(5\eta^3/32+O(\eta^4)\), leaving margin \(\eta^3/32+O(\eta^4)\) above the largest coarse shortfall. The last medium choice at or below the intermediate target yields a deficit to \(y_{\rm opt}\) in \([\eta^4/64,(17/64)\eta^4+O(\eta^5)]\). [Reviewed medium estimates](replay-2/inputs/r594-review.md)

The fine-slot inlet at index \(i\) is \(-1+i/K+O(\eta)\) uniformly over configurations. From that inlet the remaining fine rows number \(136(K-i)\), all sides. Each contributes \(\ell+O(\eta^3)\), the new fixed tail contributes \(O(\eta)\), and every candidate endpoint is \(O(\eta^2)\) by nominal tracking. Together with \(136K\ell=1+O(\eta)\), these give the inlet grid.

The R595 fine estimate has terminal replacement gain
\[
 \eta^5 f(y_i)+\eta^6 g(y_i)+O(\eta^7),\qquad f(y)=64\,\operatorname{sech}^2 y,
\]
with a common analytic \(g\). This transfers to the changed tail. The four common leading rows allow a pure reference matched at their exit with mass discrepancy \(O(\eta^6)\) and the fixed-block phase error is \(O(\eta^7)\). Across the four common trailing rows the phase gain \(O(\eta^5)\) and an initial mass discrepancy \(O(\eta^2)\) give exit mass discrepancy \(O(\eta^6)\), by the fixed-length estimate \(m_{i+1}\le C(\eta m_i+\eta^2|d_y|)\) at prescribed endpoint phase difference \(d_y\). For any common suffix of length \(O(\eta^{-1})\), the phase transfer error is \(O(\eta\,\delta\mu+\eta^2|\delta y|)=O(\eta^7)\) with \(\delta\mu\) the exit mass discrepancy. The analytic first two coefficients of the fixed-block expansion are thus unaffected by the choice of common suffix. The medium transfer uses the same bound with two common trailing rows and exit mass discrepancy \(O(\eta^4)\). [Fine block and suffix estimates](replay-2/inputs/r595-proof.md) · [Independent twelfth-order upper review](replay-2/inputs/r596-review.md)

Since \(f\ge256/12\) on \([-1,0]\), the whole fine span is at least \((16/51)\eta^4-O(\eta^5)\), and the leading upper margin is \(16/51-17/64=157/3264\). This uses positive single increments uniformly for small \(\eta\). Numerical replays use the unchanged coarse, medium, and whole-bank fine schedules to check these brackets with actual native rows and to assemble a positive-score word at each sampled strength.

## Two groups and transfer to loss

Reserve the last \(J=\lfloor\eta^{-1/3}\rfloor\) fine slots and the preceding \(M=\lfloor\eta^{-3/4}\rfloor\), both initially left-packed with \(\lfloor L/2\rfloor\) selections for group length \(L\). Because \(M+J=o(K)\), initial selections and the omitted full span each contribute \(O((M+J)\eta^5)=o(\eta^4)\), preserving both strict fine endpoint margins. Unreserved selections leave a deficit \(O(\eta^5)\).

The adjacent comparison subtracts the gains relative to the configuration with both sites baseline. Inlet separation is \(136\ell+O(\eta^3)=68\eta+O(\eta^2)\), so the terminal step is \(68\eta^6 f'(y_i)+O(\eta^7)\). For either group the inlets satisfy \(|y_i|=O(L/K)\), giving step size \(O(\eta^6 L/K+\eta^7)\) since \(f'(0)=0\).

For each packed endpoint telescope gains from the same all-baseline group with the outside configuration fixed. On the grid \(x_i=-1+i/K\), replacing \(f(y_i)\) by \(f(x_i)\) costs \(O(\eta L/K+\eta^2)\) per term. The next coefficient \(g\) varies by \(O(L/K)\) in each paired left and right slot. The total paired error is \(O(L^2\eta^7)\). Each pair is separated by \((L-\lfloor L/2\rfloor)/K\), and its first half is below zero at distance at least a fixed multiple of \(L/K\) for small \(\eta\). Integrating \(f'\) there using \(f''(0)=-128\) gives a positive leading packed gain \(\Omega(L^3\eta^7)\). The error is smaller by \(O(1/L)\). This reproduces the independently reviewed span and mesh estimates in the new setting. [Independent phase review](replay-2/inputs/phase-review.md) · [Pinned phase proof](replay-2/inputs/phase-proof.md)

The outer span \(\Omega(\eta^{19/4})\) exceeds the \(O(\eta^5)\) deficit. At equality or immediately before the first strict crossing, the remaining deficit is \(O(\eta^{25/4})\). Fix that outer configuration. The inner span \(\Omega(\eta^6)\) exceeds this deficit and its crossing gives \(|y-y_{\rm opt}|=O(\eta^{20/3})\). Endpoint signs suffice along both finite exchange paths, even when individual steps vary in sign.

Match the pure inlet reference through the common last twelve rows at terminal angle \(y\). The fixed-length mass bound with \(d_y=0\) contracts the \(O(\eta^2)\) inlet discrepancy to \(O(\eta^{14})\), which transfers to loss because the loss at fixed phase is affine in \(q+2b\). With \(H=(y-y_*)/\eta^6\) and \(H_*=253/2048\), the residual is \(H-H_*=O(\eta^{2/3})\). The assigned jet gives a phase-square term \(O(\eta^{40/3})\) and a thirteenth-order coefficient variation \(O(\eta^{41/3})\) by local Lipschitz continuity. These and the \(O(\eta^{14})\) matched remainder give the claimed finite upper bound. [Root jet and scope](replay-2/inputs/root-proof.md)

## Replay coverage

The replay retains its input snapshot and SHA-256 manifest, command, stdout, stderr, and exit. The first attempt stopped at the gate parser because the table includes half-integers. The corrected replay reads exact fractions and retains the failed attempt. Three 80-digit chronological folds check the coarse, medium, and whole-bank fine brackets and produce positive scores at strengths \(1/2048\), \(1/2176\) (both \(N\) and \(K\) integer before rounding), and the reset \(\log(4/3)/\ell=1536\). The words use 60,785 to 65,615 addresses. The recorded fine deficits divided by \(\eta^4\) are about \(0.02627,0.02221,0.14822\), and the corresponding full fine spans divided by \(\eta^4\) are about \(0.71454,0.71612,0.71352\). The complete unscaled two-group construction is established by the uniform estimates above. The capacity samples at \(68^{-4}\) and \(69^{-4}\) check the exact integer reserve floors and illustrate the word lengths. At \(68^{-4}\), \(M=K=314432\) with \(J=277\), so capacity fails. At \(69^{-4}\) the same check leaves 4,548 unreserved slots and the length is 592,422,625. [Successful command](replay-2/command.json) · [Inputs](replay-2/inputs.json) · [Output](replay-2/stdout.json) · [Exit](replay-2/exit) · [First attempt](replay-1/stderr)
