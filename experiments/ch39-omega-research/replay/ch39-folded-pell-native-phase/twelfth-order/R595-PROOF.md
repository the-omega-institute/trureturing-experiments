# Twelfth-order infimum in the fixed Pell laboratory

Let \(D_{\rm signed}=1-S/(2\sqrt2)\) for the signed score \(S\), and \(D_{\rm abs}=1-|S|/(2\sqrt2)\). Use the seed \(ww^{\mathsf T}/10\), \(w=(2,1,1,-2)^{\mathsf T}\), the reader \(B=E_{02}+E_{21}+E_{20}-E_{12}\), the 64 chronological gates pinned at \(\texttt{33b070763fe518b562f133e8d4abe9b2ea54f734}\), and one shared retention \(1-\eta\) per word. Define \(P_{11}=P_{10}+(908470699/536870912)\eta^{11}\) with the reviewed \(P_{10}\) in the R593 proof. For each loss convention the infimum over finite words satisfies
\[
\inf D=P_{11}+\frac{50102424777}{17179869184}\eta^{12}+O(\eta^{25/2})
\qquad(\eta\downarrow0).
\]
The lower estimate has an \(O(\eta^{13})\) remainder uniform over all finite words. For every sufficiently small real \(\eta>0\), the upper estimate uses a word of length \(O(\eta^{-1})\) with strictly positive score and terminal pullback \(+B\). The fixed-strength global crossing remains open. [R593 proof][r593] · [R594 lower review][lower] · [R594 upper review][upper]

## Matched eleven-row expansion

Write \(y=\log(v/u)\), \(y_*=(3/16)\eta^3+(15/64)\eta^4+(301/2048)\eta^5\) and \(\mu=(b,q,t)\) for the lesser plus-block eigenvalue, the minus trace and the minus imbalance. In the reviewed near-minimal window the loss is \(1-(1-q-2b)F(y)\), with \(F(y)=(1+e^y)/\sqrt{2(1+e^{2y})}\), and all masses are \(O(\eta^2)\). R594 shows that \(D\le P_{11}+3\eta^{12}\) forces a minimizing ten-row ending and \(H=(y-y_*)/\eta^6=O(1)\). Its seed-angle localization gives length \(\Omega(\eta^{-1})\), so all eleven rows are present.

For a common fixed number of rows and equal terminal angle, the R594 mass and angle estimates contract the matched mass difference by \(C\eta\) per row. In detail, let \(m_i=\|\delta\mu_i\|\), with \(M_i,Y_i\) the maxima of the mass and phase differences from position \(i\) to the endpoint. If the terminal phase difference is \(d_y\), the same backward phase and forward mass sums give
\[
Y_i\le |d_y|+C\eta M_i+C\eta^3Y_i,\qquad
M_i\le m_i+C\eta M_i+C\eta^2Y_i .
\]
Absorbing the small coefficients and applying the one-step mass bound gives \(m_{i+1}\le C'(\eta m_i+\eta^2|d_y|)\). In particular, match a pure reference to the actual terminal angle using the analytic inverse of the pure-inlet angle map, whose zero-defect map is the identity. The inlet mass discrepancy is \(O(\eta^2)\), and eleven rows reduce it to \(O(\eta^{13})\). At equal terminal phase, the loss discrepancy is \(F(y)(\delta q+2\delta b)\). All constants work uniformly for the fixed set of suffixes and bounded \(H\). The exact mixed-inlet control \((b,q,\sqrt2t)=\eta^2(1/5,1/7,1/11)\) changes the matched ten-row loss for \(\texttt{0010101021}\) by \(\eta^{12}/1310720+O(\eta^{13})\). Its change for \(\texttt{00010101021}\) is \(O(\eta^{13})\). [Exact receipt](runs/twelfth.stdout.json)

For each of the twelve one-row extensions \(\tau\), compute the pure-inlet loss at \(y=y_*+d\eta^5\) using two rational recurrences. The homogeneous recurrence uses \(U=\sqrt2u,V=\sqrt2v,T=\sqrt2t\), inlet \((p,q,U,V,T)=(\sqrt{1+h^2},0,1-h,1+h,0)\), the pinned pinches, and the unnormalized block square
\[
(p,q,U,V,T)\longmapsto
((2p^2+U^2+V^2)/4,(2q^2+T^2)/4,pU,pV,qT).
\]
A side with sign \(s=1,-1\) pinches to \((ap+\eta q/2,aq+\eta p/2,cU,aV+s\eta T/2,aT+s\eta V/2)\), where \(c=1-\eta\) and \(a=1-\eta/2\). A center multiplies \(V,T\) by \(c\). At each degree the derivative \(2\) of \(V-e^yU\) with respect to \(h\) at the Bell point supplies the inlet correction. Divide the final \(U+V\) by \(2(p+q)\) to obtain the normalized score. The independent recurrence normalizes at every step and iterates the smaller eigenvalue, minus trace, imbalance and \(x=(v-u)/(v+u)\), then matches \(x=\tanh(y/2)\). Both residuals vanish modulo \(\eta^{13}\). Both recurrences give, for every candidate,
\[
\begin{aligned}
D_{\rm pure}={}&P_{10}+\frac{d^2}8\eta^{10}
+\left(\frac{908470699}{536870912}-\frac{253}{8192}d\right)\eta^{11}\\
&+\left(C_\tau-\frac{12055}{262144}d+\frac{d^2}{256}\right)\eta^{12}
+O(\eta^{13}).
\end{aligned}
\]
The rational polynomial computation treats \(d\) symbolically. Analyticity on a common neighborhood gives the uniform Taylor remainder for bounded \(d\). [Exact checker](verify_twelfth.py)

| Eleven-row suffixes \(\tau\) | \(17179869184\, C_\tau\) |
| --- | ---: |
| \(\texttt{00101010120},\texttt{01010101021},\texttt{10101010120},\texttt{11010101021}\) | 50135197385 |
| \(\texttt{20101010120},\texttt{21010101021}\) | 50135200457 |
| \(\texttt{00010101021},\texttt{01101010120},\texttt{10010101021},\texttt{11101010120}\) | 50135672521 |
| \(\texttt{20010101021},\texttt{21101010120}\) | 50135675593 |

Putting \(d=\eta H\) and applying the matched estimate yields the uniform actual-word formula in the window
\[
D=P_{11}+\eta^{12}\left(C_\tau-\frac{64009}{33554432}
+\frac{(H-253/2048)^2}{8}\right)+O(\eta^{13}).
\]
The square gives the lower estimate. Outside the window it follows from \(3>50102424777/17179869184\). The least positive suffix gap is \(3/16777216\). The archived eleven-address tail \(\texttt{00010101021}\) pays an irreducible twelfth-order gap of \(29/1048576\), even at its optimal phase.

## Native tail and count parity

From the identity prefix, the twelve chronological addresses \((0,0,0,8,8,8,8,8,8,8,1,37)\) give rows \(\texttt{000101010120}\) and \(P^{\mathsf T}BP=B\). The last eleven rows attain \(C_{\min}\). The checker follows \(P_i=G_{a_i}P_{i-1}\) and identifies the row from the projectors of \(P_i^{\mathsf T}\). The four minimum eleven-row strings have zero positive-reader products when started at identity, which makes the extra address essential for this attaching construction. Every preceding R594 construction block has identity product. [Native receipt](runs/twelfth.stdout.json)

Use the R594 count rule with the even choice \(m+Q\equiv0\pmod 2\) in \(\{\lfloor X\rfloor,\lfloor X\rfloor+1\}\). Here \(\ell=\log(a/c)\), \(\Delta=2\ell+\log c\), \(Q+\theta=\log(4/3)/\ell\) and \(X=(4+\theta)\ell/\Delta\). The total length \(n=Q-4+3m\) is even, and the nominal endpoint is still \(\Delta(m-X)\) with \(|m-X|\le1\) at every retention, including ties and resets. Keep \(m-7\) cluster centers in one or two odd clusters. The new tail uses one center and eleven sides. Thus \(2h=n-m-25-p_{\rm cl}-8N-136K\), where \(p_{\rm cl}\) counts the clusters, \(N=\lfloor5/(8\eta)\rfloor\) and \(K=\lfloor1/(68\eta)\rfloor\). Parity follows from \(p_{\rm cl}\equiv m-7\pmod2\) and \(n\) even. The reviewed scaled length and free-pair count keep their leading terms, since the tail adds one side and the parity only changes \(|m-X|\) within the reviewed bound.

Including the edge into the new tail, its nearest-neighbor signed sum is \(-4\), so the coarse sum becomes \(2h-4j+g+4+8K\). The coarse step still changes this sum by \(-1\). The reviewed \(O(\eta^4)\) mesh remainder uses only the bounded count changes within each coarse step and the common length bound. The reviewed endpoint inequalities use \(|m-X|\le1\) and the leading scaled count of \(h\), so the new \(O(1)\) summand change affects their scaled remainders by \(O(\eta)\). Use the new target \(y_{\rm opt}=y_*+(253/2048)\eta^6\). Coarse and medium again tune against \(y_{\rm opt}-\eta^4/64\). The reviewed step \(\eta^4/4+O(\eta^5)\) and total medium span \(5\eta^3/32+O(\eta^4)\) give an all-baseline fine shortfall between \(\eta^4/64\) and \((17/64)\eta^4+O(\eta^5)\). The reviewed compact-angle tracking and positive score apply because the word has length \(O(\eta^{-1})\) with the same row formulas. [Reviewed coarse and medium construction][r592]

## Finite phase precision

Call the two reviewed 136-side fine blocks \(V'\) (baseline) and \(U'\) (selected). They share their first four and last four rows. At inlet phase \(y\), the phase gain at block exit from replacing \(V'\) with \(U'\) has the expansion
\[
\delta(y)=\eta^5f(y)+\eta^6g(y)+O(\eta^7),\qquad
f(y)=64\operatorname{sech}^2 y,
\]
with \(g\) analytic on the common compact interval and a uniform remainder for all actual inlets. For pure inlets this follows from analyticity and the reviewed degree-five jet \(256w(1-w)\), with \(w=e^{2y}/(1+e^{2y})\). For a shared actual inlet, match the phase of the pure reference just after the four common first rows. The pure inlet phase moves by \(O(\eta^3)\) because the fixed-block phase derivative in masses is \(O(\eta)\) and the inlet masses are \(O(\eta^2)\). The matched mass discrepancy drops to \(O(\eta^6)\) in the four rows. It contributes \(O(\eta^7)\) to the remaining fixed-block phase. The \(O(\eta^3)\) shift in the argument of the two analytic coefficients is absorbed in \(O(\eta^7)\).

At the end of the four common last rows, the mass difference between the selected and baseline blocks is \(O(\eta^6)\). Apply the fixed-length bound above with entrance mass difference \(O(\eta^2)\) and endpoint angle difference \(O(\eta^5)\). This gives \(O(\eta^4\eta^2+\eta^2\eta^5)=O(\eta^6)\). The R594 common-suffix estimate changes the block-exit phase gain by at most \(O(\eta\|\delta\mu_{\rm exit}\|+\eta^2|\delta y_{\rm exit}|)=O(\eta^7)\) on any common suffix of length \(O(\eta^{-1})\). Consequently the same two-term expansion gives the terminal gain of a single replacement for any configuration.

Compare two adjacent slots using the common configuration \(V'V'\). If the first baseline slot starts at \(y\), the next starts at \(y+136\ell+O(\eta^3)=y+68\eta+O(\eta^2)\), by the side phase law. Subtract the terminal gains from replacing the first slot and the second slot. The latter minus the former is \(68\eta^6 f'(y)+O(\eta^7)\). The \(\eta^6g\) terms differ by \(O(\eta^7)\) since \(g'\) is bounded. This yields a smaller exchange step near \(y=0\), where \(f'(0)=0\).

Set \(M=\lfloor\eta^{-3/4}\rfloor\) and \(r=\lfloor M/2\rfloor\), and reserve the last \(M\) fine slots. For small \(\eta\), \(0<M<K\). Fix the first \(r\) of those slots as selected. Their gain is \(O(M\eta^5)=o(\eta^4)\). With the unreserved slots all baseline the phase is strictly below \(y_{\rm opt}\). With them all selected the phase is above \(y_{\rm opt}\), since the full fine span is at least \((16/51)\eta^4-O(\eta^5)\) and omitting any \(M\) selections costs only \(o(\eta^4)\). Each single selection raises the phase by a positive amount of size \(O(\eta^5)\). Make unreserved selections consecutively up to the last phase at or below target. The remaining deficit is \(O(\eta^5)\).

Keep the resulting unreserved slots fixed. Pair the leftmost \(r\) of the reserved sites with the rightmost \(r\). For all configurations the inlet at fine site \(i\) is \(-1+i/K+O(\eta)\) by nominal tracking. Each pair of ideal grid angles has separation \((M-r)/K\), and its left angle is at most \(-M/(2K)\). On the first half of the segment joining the pair, \(f'(t)\) is bounded below by a positive multiple of \(M/K\) for small \(\eta\), by \(f'(0)=0\) and \(f''(0)=-128\). Each leading gain is therefore bounded below by a positive multiple of \((M/K)^2\). Telescope the selections for each packed choice starting from the same configuration with all reserved slots at baseline. The uniform single-selection expansion gives a net gain bounded below by a positive multiple of \(M(M/K)^2\eta^5=\Theta(\eta^{19/4})\), with total uniform error \(O(M\eta^6)=O(\eta^{21/4})\). This exceeds the \(O(\eta^5)\) deficit for sufficiently small \(\eta\). A finite path of adjacent exchanges connects the two packed choices while holding the unreserved choices fixed. Every exchanged inlet satisfies \(|y|=O(M/K)=O(\eta^{1/4})\), so the exchange bound is \(O(\eta^{25/4})\). The path starts at or below target and ends above it. A crossing step or equality supplies a word with
\[
y=y_{\rm opt}+O(\eta^{25/4}),\qquad H=253/2048+O(\eta^{1/4}).
\]
All estimates use bounded floor errors and a fixed compact angle interval. In particular the count and phase switches do not require generic retentions. The eleven-row expansion for this suffix applies directly at bounded \(H\) by its matched transfer. Substituting the last displayed estimate gives the stated \(O(\eta^{25/2})\) upper remainder.

The standalone rational replay records exact inputs, command, stdout, stderr and exit. The finite precision claim follows from the analytic construction. The exploratory runs preserve an incorrect mixed-inlet expectation and a polynomial-ring substitution error. The final replay corrects both and exits zero with empty stderr. [Replay inputs and command](runs/twelfth.command.json) · [Exit](runs/twelfth.exit)

The exact replay used the SymPy workflow described by Timothy Kassis, Vinayak Agarwal, Yuhuan He, Darshil Patel and Aubrey M. Brueckner (2026), *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*. [arXiv](https://arxiv.org/abs/2609.00065)

[r593]: ../../sshx-r593-eleventh-and-certificate.j8atwwxg/eleventh-order-obstruction/PROOF.md
[lower]: ../../sshx-r594-eleventh-audit-and-native-bridge.4L8dZLHv/eleventh-order-lower-independent/REVIEW.md
[upper]: ../../sshx-r594-eleventh-audit-and-native-bridge.4L8dZLHv/eleventh-order-upper-independent/REVIEW.md
[r592]: ../../sshx-r594-eleventh-audit-and-native-bridge.4L8dZLHv/eleventh-order-upper-independent/originals/r592/REVIEW.md
