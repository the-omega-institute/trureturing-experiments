# Independent audit of the tenth-order lower bound for #8453

**Approve the all-depth lower bound.** In the fixed Pell laboratory there are constants \(C,\eta_0>0\) such that every finite native word, including the empty word, satisfies
\[
D(w,\eta)\ge P_9(\eta)+\frac{131665715}{134217728}\eta^{10}-C\eta^{11}
\qquad (0<\eta<\eta_0).
\]
The constants work for signed and absolute loss and are independent of depth. The reference polynomial is
\[
P_9=\frac7{32}\eta^2+\frac{19}{64}\eta^3+\frac{621}{2048}\eta^4+
\frac{2269}{8192}\eta^5+\frac{15985}{65536}\eta^6+\frac{8147}{32768}\eta^7+
\frac{1436639}{4194304}\eta^8+\frac{19062249}{33554432}\eta^9 .
\]

Shrinking \(\eta_0\) gives the uniform exact ninth-budget obstruction \(D-P_9\ge (131665715/268435456)\eta^{10}\). This reviews the lower half of the asymptotic claim. Fixed-retention attainment and the global crossing remain open. [R591 proof](originals/R591-PROOF.md#all-depth-lower-bound)

## Model, reader signs and initial localization

The checker rebuilds the 64 gates, three frame projectors and reader \(B\) from the pinned matrices at commit 33b070763fe518b562f133e8d4abe9b2ea54f734. Multiplying the prefix product \(P\) on the left by each new gate pulls the laboratory pinching frame back along the columns of \(P^{\mathsf T}\), and pulls the final reader back to \(P^{\mathsf T}BP\). The checker verifies exact closure of the three frames under each native gate. In the fixed orthonormal basis used by the checker, the seed has \(p=1,q=t=0,u=4/5,v=3/5\). The trace-one state has blocks
\[
\tfrac12
\begin{pmatrix}p+v&u\\ u&p-v\end{pmatrix}
\ \oplus\
\tfrac12\operatorname{diag}(q+t,q-t),
\qquad
p=1-q,\quad r=\sqrt{u^2+v^2}=1-q-2b .
\]
Here \(b\) is the smaller plus-block eigenvalue. For side rows \(0,1\), write \(s=+1,-1\), \(c=1-\eta\), and \(a=1-\eta/2\). The unnormalized pinched coordinates are
\[
(\widetilde p,\widetilde q,\widetilde u,\widetilde v,\widetilde t)
=\big(cp+\eta/2,cq+\eta/2,cu,av+s\eta t/2,at+s\eta v/2\big).
\]
Row \(2\) multiplies \(v,t\) by \(c\). The checker derives the square and pinches by applying the full matrix operators to a generic block. [Checker](audit_lower.py) · [Pinned inputs](replay/inputs.stdout)

These maps preserve \(u,v>0\), \(|t|\le v\) and \(p\ge q\). At each side pinch the ratio \(t/v\) is transformed by \(x\mapsto (ax+s\eta/2)/(a+s\eta x/2)\), which preserves \([-1,1]\). The square multiplies the pinched ratio by \(\widetilde q/\widetilde p\in[0,1]\). The inequality \(\widetilde p\ge\widetilde q\) and \(\widetilde v^{\,2}\ge\widetilde t^{\,2}\) gives the outgoing \(p\ge q\) by comparison of the two block traces of the square. The center preserves the same inequalities. Also, the pinch dominates \(c\) times the input. If the leading eigenvalue has mass at least \(1-2\eta^2\), its pinched value is at least \(1-\eta-2\eta^2>1/2\). The squared normalized mass outside that eigenvalue is at most \(((\eta+2\eta^2)/(1-\eta-2\eta^2))^2\le2\eta^2\) for \(0<\eta\le1/20\). The leading eigenvalue lies in the plus block since \(\widetilde q\le1/2\), so \(b+q\le2\eta^2\) and \(|t|\le q\) at every depth by induction from the seed. These bounds also apply to pure references in the positive quadrant.

The full native reader orbit has 72 matrices. For each reader other than \(\pm B\), the checker bounds the plus-block score in absolute value by \(2\), using the quarter disk \(u,v\ge0,\ u^2+v^2\le p^2\). The minor score is bounded by \(2\sqrt2\,q\) by the operator norm. Thus any loss tending uniformly to zero uses \(+B\) for signed loss and either sign for absolute loss. The squared norms of the three frame projections of \(B\) are \(4,4,8\). If \(P^{\mathsf T}BP=\pm B\), the norm of the projection of \(B\) onto the final pulled-back frame equals its norm on the laboratory frame by orthogonal covariance. The last row of a nonempty word in the small-loss window is therefore a side. The winning loss for either convention is
\[
D=1-rF(y),\qquad
y=\log(v/u),\qquad F(y)=\frac{1+e^y}{\sqrt{2(1+e^{2y})}} .
\]
The side increment of \(y\) is in \([0,-\log c]\) by \(|t|\le v\). The center increment is \(\log c\). Since \(D\ge1-F(y)\) and \(1-F(y)=y^2/8+O(y^4)\) with a unique zero at \(y=0\), the window \(D\le P_9+2\eta^{10}\) gives \(y=O(\eta)\). The seed angle is \(-\log(4/3)\), so attaining this window requires depth \(\Omega(\eta^{-1})\). In particular nine rows exist and backtracking puts every inlet in this suffix at \(y=O(\eta)\) uniformly. [Exact geometry](replay/independent.stdout)

## Terminal matching and contraction of the prefix error

For any fixed suffix of length \(s\le9\), prescribe the actual terminal angle for a pure reference with inlet \(b=q=t=0\). At \(\eta=0\) the pure angle map is the identity, so its analytic local inverse gives a pure inlet near zero. For terminal angle \(O(\eta)\) it gives inlet and intermediate angles \(O(\eta)\), and the pure and actual masses are \(O(\eta^2)\). A common convex box contains the two trajectories. All denominators, \(v\), and the pinched plus radius are bounded below on the box for small \(\eta\).

For \(\mu=(b,q,t)\), the outgoing mass is
\[
\mu'=\big(\widetilde b^2,(\widetilde q^2+\widetilde t^2)/2,\widetilde q\widetilde t\big)/Z
\]
where \(Z\) is the trace of the square and \(\widetilde b=(\widetilde p-\sqrt{\widetilde u^2+\widetilde v^2})/2\). The pinched minors are \(O(\eta)\). Their mass derivatives are bounded and their angle derivatives are \(O(\eta)\) since at \(\eta=0\) they equal the inlet masses. The outgoing mass derivatives are consequently \(O(\eta)\) in \(\mu\) and \(O(\eta^2)\) in \(y\). The side angle increment is
\(\log(a/c)+\log(1+s\eta t/(2av))\).
Its derivatives in \(\mu\) and \(y\) are \(O(\eta)\) and \(O(\eta^3)\), respectively, by \(|t|=O(\eta^2)\) and \(v\) bounded below. The center increment is independent of the state.

Let \(M_i,Y_i\) be the maximum mass and angle differences at or after \(i\). Summing differences of the angle increments backwards from the common terminal angle gives \(Y_i\le C_0\eta M_i+C_0\eta^3Y_i\). The one-step mass estimate gives \(M_i\le\|\delta\mu_i\|+C_0\eta M_i+C_0\eta^2Y_i\). The constants are uniform since at most nine steps are involved. Absorption yields \(M_i=O(\|\delta\mu_i\|)\), \(Y_i=O(\eta\|\delta\mu_i\|)\). Applying the one-step estimate again gives \(\|\delta\mu_{i+1}\|\le C_1\eta\|\delta\mu_i\|\), hence \(\delta\mu_s=O(\eta^{s+2})\). Equal terminal angles give \(\delta D=F(y)(\delta q_s+2\delta b_s)\). The nine-row transfer costs \(O(\eta^{11})\). The checker also confirms the exact mixed-inlet control \((b,q,\sqrt2\,t)=\eta^2(1/5,1/7,1/11)\) at common terminal angle. The mixed-minus-pure loss is \(+\eta^{10}/81920\) through degree ten on \(\mathtt{00101021}\), and zero through degree ten on \(\mathtt{000101021}\). [Exact prefix controls](replay/independent.stdout)

## Localization by coefficient gaps

At a pure terminal angle near zero, the side radial loss starts with
\[
\eta^2\left(\frac{7}{32}+\frac{(\sin^2\phi-1/2)^2}{8}\right),
\qquad \phi=\arctan(e^y).
\]
Indeed the entering pure angle differs by \(O(\eta)\) and the first-order pinched minors are \(\eta(u^2/4,1/2,sv/2)\) on the pure side with \(u^2+v^2=1\). Squaring gives this coefficient. Stationarity at \(y=0\) and joint analyticity give the radial variation bound \(O(\eta^2 y^2+\eta^3|y|)\) about terminal angle zero. With \(y=O(\eta)\), the two-row comparisons through degree three exclude side–side endings using the cubic gap \(1/128\). On the surviving center–side endings, the cubic comparison gives \(1-r=P_3+O(\eta^4)\), so \(r(1-F(y))=O(\eta^4)\) in the tenth-order window and \(y=O(\eta^2)\). Three-row comparisons, now with variation \(O(\eta^5)\), exclude center–center–side by the quartic gap \(24/2048\). Four-row comparisons with \(y=O(\eta^2)\) give
\[
D=P_4+\gamma_\sigma\eta^5+y^2/8+O(\eta^6+\eta^3|y|)
\]
with smallest \(\gamma_\sigma=2269/8192\) and positive gap at least \(24/8192\). Absorbing the term \(O(\eta^3|y|)\) into \(y^2/16+O(\eta^6)\) gives \(y=O(\eta^3)\) and last four rows \(\mathtt{0021,0120,1021,1120}\). This independently recovers the inherited quintic localization required by R591. [Exact initial coefficient tables](replay/independent.stdout)

Write \(y=x\eta^3\) and \(x_0=3/16\). The 12 five-row comparisons at bounded \(x\) have sixth term given by a suffix constant plus \((x-x_0)^2/8\). The minimum is \(15985/65536\) with gap at least \(48/65536\), so the tenth-order window selects the four sextic-minimal tails. Their 12 six-row extensions give
\[
D=P_7+\eta^7g_\sigma+\frac{\eta^6}{8}(x-x_0-\beta\eta)^2+O(\eta^8),
\qquad \beta=\frac{15}{64},
\]
with \(32768g_\sigma\in\{0,6,64,70\}\), and exactly the tails \(\mathtt{001021,010120,101021,110120}\) at zero gap. The tenth-order window lies inside \(D\le P_7+\eta^8\) since \(1436639/4194304<1\). This forces one of the four six-row tails and \(x=x_0+O(\eta)\).

Among the 36 eight-row extensions put \(y=x_0\eta^3+\lambda\eta^4\), where \(\lambda\) is bounded. The exact coefficients agree throughout the archived R589 and R590 tables. With \(\alpha=-301/8192\), the loss is
\[
P_7+A_\sigma\eta^8+N_\sigma\eta^9+
\frac{\eta^8}{8}(\lambda-\beta+4\alpha\eta)^2+O(\eta^{10}).
\]
Here \(N_\sigma\) is the ninth coefficient evaluated at \(\lambda=\beta\). The eighth gap is at least \(192/4194304\), and within the eighth-minimal class the ninth gap is at least \(384/33554432\). In the tenth-order window the nonnegative square and bounded remainders first force the minimum eighth coefficient, then the minimum ninth coefficient. This gives \(\mathtt{00101021,01010120,10101021,11010120}\). The square is then \(O(\eta^{10})\), forcing \(y=x_0\eta^3+\beta\eta^4+z\eta^5\) for bounded \(z\). [Original ninth-order reviews](originals/R589-PROOF.md) · [R590 lower review](originals/R590-LOWER-REVIEW.md) · [Complete table comparison](replay/tables.stdout)

## Tenth-order coefficient and error sign

The independent series calculation uses the scaled block variables \(U=\sqrt2\,u,\ V=\sqrt2\,v,\ T=\sqrt2\,t\). It solves \(V-e^yU=0\) at the terminal point for the coefficients of the inlet ratio by residual correction. The first derivative is \(1\) at the pure Bell inlet when \(U=1\); exact evaluation checks the residual vanishes through the requested order. The projectors and square come from the pinned matrices. Homogeneity permits division by trace at the endpoint, where the winning loss is \(1-(U+V)/(2(p+q))\) with unnormalized coordinates. At every suffix, the analytic inverse and analytic loss give a uniform Taylor remainder on the compact bounded phase interval. The finite suffix set and the matched-prefix estimate yield the same uniform bound over arbitrary earlier prefixes.

Every nine-row extension of a ninth-minimal suffix has
\[
D=P_9+\eta^{10}\left(A_\sigma^{(10)}+\tfrac18(z-301/2048)^2\right)+O(\eta^{11}).
\]
The independent polynomials agree with all twelve archived R591 entries.

| Nine-row suffixes | \(134217728\,A_\sigma^{(10)}\) |
| --- | ---: |
| 001010120, 010101021, 101010120, 110101021 | 131665715 |
| 201010120, 210101021 | 131666099 |
| 000101021, 011010120, 100101021, 111010120 | 131692339 |
| 200101021, 211010120 | 131692723 |

Dropping the square proves the claimed lower bound inside the window. Outside the window \(D>P_9+2\eta^{10}\), which gives the bound directly since \(0<A<2\) for \(A=131665715/134217728\). These two cases include the empty word. [Exact tenth-order output](replay/independent.stdout) · [Archived R591 output](originals/R591-tenth.stdout)

## Original inputs and receipts

The independent checker and both original replays exited zero. The R589 and R591 stdout, stderr and exit bytes match the archived receipts. The input index records original paths and SHA-256 digests, and checks both pinned Git model blobs against the retained bytes. Each command receipt gives its working directory, arguments, stdout, stderr and exit. Book verification uses hosted CI and Root owns publication. [Inputs](replay/inputs.stdout) · [R589 replay](replay/r589-original.stdout) · [R591 replay](replay/r591-original.stdout) · [Comparison](replay/tables.stdout)

The corrected R591 lower proof has no mathematical mismatch in this audit. R591's first exact run had asserted that the old native tail \(\mathtt{000101021}\) was tenth-minimal. Its precise positive gap is \(13/65536\). The original failed assertion and input are retained. The first independent checker run also stopped before the coefficient checks because the SymPy polynomial ring rejects \(0^0\) at the zero target angle. Writing the constant term of the exponential separately fixed the checker, and the original failure is retained with its exit. [R591 original assertion](originals/R591-first-assumption-tenth.stderr) · [Independent first checker failure](first-checker-attempt/independent.stderr)

From this target, the independent calculation can be reproduced with the same Python and SymPy runtime. The original replays and byte comparisons have their exact argument and working-directory records under replay.

~~~bash
env PYTHONPATH=/tmp/tt-fourth-sympy /usr/bin/python3 -B audit_lower.py
/usr/bin/python3 -B compare.py
~~~
