# R611 sixth phase bank review

**Approve the scoped phase construction.** Under the stated frame, slot and seam hypotheses, the sixth bank leaves a uniform deficit \(0\le y_0-y_{\rm end}\le 6c_6D_0\eta^{12}\) for all sufficiently small positive real \(\eta\) and every \(|y_0|\le C_0\eta^3\), for each of the twelve R610 attachments. The chart estimates hold across both edges of the nominal fine strip. For the loss comparison through degree 23, the same construction gives an \(O(\eta^{24})\) remainder by using the actual last 22 rows and the target \(Y_{11}\) specified below. [R611 construction](inputs/r611-padding.md) · [R610 phase construction](inputs/r610-phase.md)

## Uniform compact chart and count switches

Use the fixed seed, reader, alphabet and shared retention of R611. Assume its addressed seam counts and compatible pullbacks, the scalar slot Taylor coefficients, and the inherited coarse, medium and terminal-bank local laws. Write \(A=\log(4/3)\), \(c=1-\eta\), \(\ell=\log((1-\eta/2)/c)\) and \(\Delta=2\ell+\log c\). The identities and expansions
\[
\Delta=\log(1+\eta^2/(4c))=\eta^2/4+O(\eta^3),\qquad
\ell=\eta/2+3\eta^2/8+O(\eta^3)
\]
give a strictly positive denominator for the parity count. Put \(Q+\theta=A/\ell\) with \(0\le\theta<1\), \(X=(4+\theta)\ell/\Delta\), \(k=\lfloor X\rfloor\), \(m=k+((\tau+b_{\mathcal A}-Q-k)\bmod2)\), and \(n=Q-4+3m\). The nominal output phase equals \(\Delta(m-X)\) with \(|m-X|\le1\). At integer \(X=k\) the candidates are exactly \(k,k+1\) and one has the required parity. The cell reset uses the new \(Q\) and \(\theta=0\). The positive residual \(m-6-b_{\mathcal A}\) is odd when \(p=1\), or even when \(p=2\), in which case \(1\) and the odd remainder are positive cluster lengths. Since \(p\equiv m-b_{\mathcal A}\pmod2\), \(2h=n-m-14-\tau-p-8N-136K\) is even for the actual floors \(N=\lfloor5/(8\eta)\rfloor\), \(K=\lfloor1/(68\eta)\rfloor\). Uniformly over the cell and bounded attachment data,
\[
m\eta=2(4+\theta)+O(\eta),\quad n\eta=2A+6(4+\theta)+O(\eta),\quad
2h\eta=2A+9+4\theta+O(\eta).
\]
These give positive counts and \(n\eta<31\) for sufficiently small \(\eta\). The lag falls by one on the coarse index \(4j+3-g\), including the carry from \(g=0\) to \(g=3\) at the next \(j\). [R610 counts](inputs/r610-phase.md) · [Inherited brackets](inputs/r605-terminal-review.md)

The side ratio multiplier lies in \([1,1/c]\) from \(V>|T|\), and a center multiplier is \(c\). Starting at \(y=-A\), this puts all actual phases in \([-33,33]\) for small \(\eta\), using \(-\log c=\eta+O(\eta^2)\). On nested larger compacts the radius \(1-q-2b\) and \(V\) are bounded below at \(\mu=(b,q,T)=O(\eta^2)\), by the mass invariant and positivity. The finite pure reference blocks, phase inverses and straight coordinate segments used in comparisons lie in those larger compacts for small \(\eta\). The side increment is \(\ell+O(\eta^3)\) uniformly there, by the explicit side logarithm and \(T=O(\eta^2)\). The center increment is \(\log c\). The logarithm gives \(\partial_\mu(y'-y)=O(\eta)\), \(\partial_y(y'-y)=O(\eta^3)\). The pinched minors and their phase derivatives are \(O(\eta)\) since the pinch is the identity at \(\eta=0\). Squaring them and dividing by the square trace gives \(\partial_\mu\mu'=O(\eta)\) and \(\partial_y\mu'=O(\eta^2)\). [Row formulas](inputs/r610-lower.md)

For a common suffix of \(L=O(\eta^{-1})\) rows, put \(H=\max_i|\delta y_i|\). The mass recurrence summed forward gives
\(\sum_{i<L}\|\delta\mu_i\|\le C(\|\delta\mu_0\|+L\eta^2 H)\).
Summing the phase increment inequality and absorbing \(CL\eta^3H\) gives \(H=O(|\delta y_0|+\eta\|\delta\mu_0\|)\) and
\[
\delta y_L-\delta y_0=O(\eta\|\delta\mu_0\|+\eta^2|\delta y_0|).
\]
For a fixed common block whose exit phases match, sum backward in phase from zero exit discrepancy and forward in mass from any inlet \(i\). Taking maxima over the remaining bounded block gives \(\max|\delta y|=O(\eta\|\delta\mu_i\|)\), \(\max\|\delta\mu\|=O(\|\delta\mu_i\|)\) by absorption. Thus each row reduces the mass discrepancy by a factor \(O(\eta)\). With \(p\) common rows before a cut, the matched pure mass graph approximates the actual mass there to \(O(\eta^{p+2})\); that graph has derivative \(O(\eta^2)\) from its analytic vanishing through degree one. On a fixed tile, phase sensitivity to inlet mass is \(O(\eta)\). Iterating the corresponding scalar slot maps incurs \(O(\eta^{p+3})\) phase error when the cut hypotheses hold throughout. At the exit compare both states to their matched graphs. Their mass difference is \(O(\eta^{p+2}+\eta^2|\delta y|)\), so the long common suffix preserves the gain up to \(O(\eta^{p+3}+\eta^2|\delta y|)\).

## Brackets through the fine strip

Use the assumed size-2 to size-3 bounded substitution law. On the compact box each replacement has terminal phase cost \(O(\eta^5)\), uniformly over coarse, medium and fine settings, by the matching and suffix bound just proved. The \(O(B_0)\) padded slots with \(B_0=\lfloor\eta^{-2/3}\rfloor\) therefore cost \(O(\eta^{13/3})\) at any bracket endpoint. The inherited coarse endpoints in \(8y/\eta^2\) units have high bound \(2A+7+2/17+O(\eta)\) from below and low bound \(-2A-7+2/17+O(\eta)\) from above. Both signs persist against any target of size \(O(\eta^3)\). The coarse step magnitude is \(\eta^3/8+O(\eta^4)\), also after padding by comparing both settings. The actual medium step is \(\eta^4/4+O(\eta^5)\), using the bounded common-row medium comparison and then the same long-suffix bound. Thus its span is \(5\eta^3/32+O(\eta^4)\) with leading margin \(1/32\) over a coarse step. Use the shifted target \(y_0-\eta^4/64\) in both stages. The predecessor of the first strict upward crossing, or the exact hit, leaves a fine deficit in \([\eta^4/64,(17/64)\eta^4+O(\eta^5)]\).

After the medium stage the sum of single-slot phase variations is \(O(K\eta^5)=O(\eta^4)\). Hence every fine configuration has \(y_{\rm end}=O(\eta^3)\). Number the slots \(0,\ldots,K-1\). With \(\beta=4\) or \(6\) rows consumed at a legacy or padded cut, counting backward from the output gives
\[
x_i=y_{\rm end}-[136(K-i)-\beta+\tau]\ell-b_{\mathcal A}\log c+O(K\eta^3)
    =-1+i/K+O(\eta).
\]
The equality uses \(136K\ell=1+O(\eta)\) and holds including the first and last cut. For every fixed \(x\in(-1,0)\), the slot \(\lfloor K(1+x)\rfloor\) has inlet \(x+O(\eta)\) with all other settings arbitrary. At \(\eta=1/(68k)\), the formal six-row cut at slot zero would be
\[
x_0=-1-\left(3/4-3+\tau/2-b_{\mathcal A}\right)\eta+O(\eta^2).
\]
The coefficient in parentheses is positive, at least \(19/4\) for the actual attachment list. At the actual four-row legacy cut it is one larger. The open chart neighborhood is needed even though all reservations for the sixth bank lie strictly in the nominal strip. At the right edge, with \(r=K-i\ge1\), the cut phase is
\[
x_i=-\big(68r-\beta/2+\tau/2-b_{\mathcal A}\big)\eta+O((r+1)\eta^2).
\]
The coefficient is positive uniformly. The bounded attachment shift and floor errors are \(O(\eta)\). At the inherited sparse and consecutive terminal stencils the relevant distances are \(\Theta(B\eta)\) with \(B\to\infty\), so the signs of the inherited Taylor terms persist. In particular \(f'''(x)=1024x+O(x^3)\) there for \(f=64\operatorname{sech}^2x\), and \(f^{(4)}(0)=1024\). The inherited packing brackets use the endpoint span and the absolute step bound and can include their closest sites to the attachment. The sixth-bank reservation is separated from all those sites by \(\Theta(K)\). [Inherited terminal stages](inputs/r605-terminal-review.md)

Since \(\cosh^2(1)<3\), the grid and the legacy fine law give a total fine span at least \((16/51)\eta^4-O(\eta^5)\), before removing \(o(K)\) sites. This estimate extends to \([-1-O(\eta),O(\eta)]\) by bounded derivative. Each removed site costs \(O(\eta^5)\), so the leading margin over \((17/64)\eta^4\) is \(157/3264\). Earlier stages therefore run with the new settings fixed and leave \(O(\eta^{11})\) deficit. Their local comparisons with the new padded slots held fixed retain the same additive errors by the common-suffix estimate, so the new reservation cost is used in the initial fine bracket only. [Inherited phase deficit and stage law](inputs/r610-phase.md)

## Sixth anchor, sign and dyadic bank

For \(t=\tanh x\), the derivative rule \(P_0=1,\ P_{j+1}=((1-t^2)P_j)'\) gives \(f_3^{(j)}(x)=60(1-t^2)P_j(t)\) and
\[
P_6(t)=-272+3696t^2-8400t^4+5040t^6.
\]
Exact evaluations at \(-31/100,-3/10\) give \(126035681903/12500000000>0\) and \(-46573/12500<0\). Two disjoint negative intervals farther left also have sign changes and even parity reflects all three. These are six distinct roots of a sextic and hence simple. The two other negative roots have \(t<-39/50<\tanh(-1)\), by \(e<11/4\). The needed root \(x_6\) lies strictly in \((-1,0)\) since \(e^2>7\), and \(f_3^{(7)}(x_6)<0\). Its tanh bracket is separated from the inherited fourth and fifth brackets \((-43/100,-39/100)\), \((-68/100,-62/100)\), and from zero. [Exact sign output](replay/stdout)

To check the signed difference, set \(D_j=V_j-U_j\). The recursive difference is \(U_j(U_j+D_j)-U_j(U_j)-D_j\circ U_j\). Since \(U_j(x)=x+2^j136\ell+O_{C^r}(\eta^3)\), Taylor expansion lowers the derivative budget by two and gives \(-2^j136\ell\,D_j'\) with remainder \(O(\eta^2\|D_j\|_{C^2})\) in the corresponding norm. Starting from the stated slot coefficient, iteration yields \(V_6-U_6=2^{15}68^6\eta^{11} f_3^{(6)}+O(\eta^{12})\). The stated common-row count gives \(p\ge10\) at the guarded sixth-tile cuts, so the native transfer error is bounded by \(O(\eta^{12})\) as well. Set \(i_6=\lfloor K(1+x_6)\rfloor\). At \(i=i_6+d\), \(x_i=x_6+68d\eta+O(\eta+d\eta^2)\). For \(d\le 3B_0/2\) the gain for switching from \(V_6\) to \(U_6\) is consequently
\[
c_6d\eta^{12}+O(\eta^{12}+d\eta^{13}+d^2\eta^{13}),\qquad
c_6=-2^{15}68^7 f_3^{(7)}(x_6)>0.
\]
The error bound holds with all other settings fixed arbitrarily. [Scalar recurrence input](inputs/scalar-commutator.md)

For half-open reservations \([i_6+B,i_6+2B)\) the relation \(2\lfloor B/2\rfloor\le B\) gives disjointness even when neighboring reservations touch. The total width is at most \(2B_0=o(K)\). At size \(B\), one guard followed by \(q=\lfloor B/128\rfloor\) tiles of width 64 and an exit guard fits since \(2+64q\le B\). The tile starts satisfy \(B<d<3B/2\) and \(q\ge B/256\) for \(B\ge4096\). Increasing fixed \(D_0\ge4096\) and decreasing \(\eta_0\) makes the relative error \(O(1/d+\eta+d\eta)\) at most \(1/2\) on each tile. Each step is then positive, at most \(3c_6B\eta^{12}\), and the span is at least \(c_6 B^2\eta^{12}/512\). At \(B_0\) these scales are \(\eta^{34/3}\) for the step bound and \(\eta^{32/3}\) for the span bound. The span exceeds the uniform \(O(\eta^{11})\) input deficit. At the next size \(B'=\lfloor B/2\rfloor\ge D_0\),
\[
B'^2/512>3(2B'+1)\ge 3B.
\]
The first strict inequality has margin \(8189\) at \(4096\) and the margin increases with \(B'\). Thus the next span exceeds the largest preceding step even at an odd floor carry. At any exact hit select that word. Otherwise keep the predecessor of the first strict crossing, leaving at most one step's deficit. The final size satisfies \(D_0\le B<2D_0\), giving the asserted bound. Every argument uses the actual integer counts for the given \(\eta\), so cell resets, parity changes, cluster and coarse carries, and simultaneous floor changes require the same inequalities. The exact replay includes the true common \(K,N,B_0\) threshold \(\eta=136^{-6}\) as an arithmetic check. [Packing and count replay](replay/stdout)

## Physical loss through degree 23

The final fine slot has at least two fixed side rows \(00\) before the chosen R610 attachment, whose actual length is 20 to 22. Use the last 22 rows of \(00\) followed by that attachment, denoted \(s\). Their phases are \(O(\eta)\) since the output is \(O(\eta^3)\) and the number of rows is fixed. Let \(F_s(\eta,y)\) be the analytic pure-inlet loss matched at output phase \(y\) on the specified row suffix and compatible reader. A pure match exists from the phase inverse, whose derivative is one at \(\eta=0\). Applying the bounded equal-phase estimate row by row gives \(O(\eta^{24})\) mass discrepancy at the exit. The loss discrepancy is exactly
\[
\frac{1+e^y}{\sqrt{2(1+e^{2y})}}\,(2\delta b+\delta q),
\]
so \(D=F_s(\eta,y_{\rm end})+O(\eta^{24})\) for both loss conventions since the compatible pullback gives \(S=2(u+v)>0\) by the chart signs. The constants are uniform over all prefixes and the finite list of attachments. [Equal-phase row bounds](inputs/r610-lower.md) · [Fixed suffixes](replay/stdout)

Comparing the pure 22-row and pure 20-row references at matched phase in a fixed neighborhood of zero gives an analytic difference \(O(\eta^{22})\) by twenty common contractions. Divisibility by \(\eta^{22}\) gives that order for its derivatives in \(y\). Thus the 22-row critical phase has the same degree-eleven term \(a=1287229717/268435456\) as the inherited 20-row reference and curvature \(1/4+O(\eta)\) near its critical phase. The target \(Y_{11}=Y_{10}+a\eta^{11}=O(\eta^3)\) is within \(O(\eta^{12})\) of that phase. The construction puts \(y_{\rm end}\) within \(O(\eta^{12})\) as well, giving
\[
D=F_s(\eta,Y_{11})+O(\eta^{24})
 =\min_{y\ \mathrm{near}\ 0} F_s(\eta,y)+O(\eta^{24}).
\]
In particular one may use the Taylor polynomial of this fixed reference through degree 23 for the selected witness. With target \(Y_{10}\), the phase excess above the pure minimum already has the positive term \((a^2/8)\eta^{22}\). Also, the switch error relative to the pure value at \(Y_{10}\) is only \(O(\eta^{23})\), from its \(O(\eta^{11})\) slope times the \(O(\eta^{12})\) deficit. [R610 recentering](inputs/r610-phase.md)

The prefix effect for a shorter reference can be sharp. For \(L=20\) or \(21\), with \(S\) sides and \(C\ge1\) centers in the suffix, its leading equal-phase loss discrepancy is \(2\cdot4^{-S}2^{-C}\ell_b\,\eta^{L+2}\), where \(\ell_b=1/64\) for the preceding side and \(1/16\) for the preceding center. The first-order mass matrices from the row formulas multiply to a scalar \(4^{-S}2^{-C}\) in the \(b\) coordinate and zero on the minus block, which a center kills. At the matched inlet the physical \(b=\ell_b\eta^2+O(\eta^3)\) and the pure \(b=0\), so the coefficient is strictly positive. For example, ending \(10101010101010101021\) has predecessor center in its actual attachment and the 20-row matched discrepancy begins at \(2^{-42}\eta^{22}\). The replay gives both shorter-reference coefficients for all twelve attachments. This review concerns loss errors for these witnesses. [Leading mass transport](inputs/r610-lower.md) · [Per-attachment coefficients](replay/stdout)

## Replay

The replay uses Python standard-library rational arithmetic and retains the exact input snapshots, hashes, command, both streams and exit status. The phase and mass estimates above give the uniform conclusions. [Inputs](inputs) · [Checker](check.py) · [Invocation](replay/invocation.json) · [Stdout](replay/stdout) · [Stderr](replay/stderr) · [Exit](replay/exit)
