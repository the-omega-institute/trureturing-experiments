# Independent review of the thirteenth-order lower bound for #8453

**Approve the uniform lower bound.** For both signed and absolute normalized loss there are \(C,\eta_0>0\) such that every finite word, including the empty word, satisfies
\[
D(w,\eta)\ge P_{12}(\eta)+\frac{173804898101}{34359738368}\eta^{13}-C\eta^{14},
\qquad 0<\eta<\eta_0.
\]
The model uses the seed \(ww^{\mathsf T}/10\) with \(w=(2,1,1,-2)^{\mathsf T}\), reader \(B=E_{02}+E_{21}+E_{20}-E_{12}\), the 64 chronological gates pinned at \(33b070763fe518b562f133e8d4abe9b2ea54f734\), and common retention \(c=1-\eta\) for every row. The review inherits the R592 native row and reader geometry and eight-row localization. The exact recurrence independently rebuilds all subsequent coefficient comparisons. The upper witness has a separate review. The fixed-retention crossing and finite attainment remain open. [Root claim](inputs/root-proof.md) · [R592 geometry](inputs/r592-lower.md) · [R596 audit](inputs/r596-review.md)

## Window and forced eleven-row endings

Let \(A=173804898101/34359738368\), \(P_{13}=P_{12}+A\eta^{13}\), and take the window \(D\le P_{13}+\eta^{13}\). The rebuilt coefficient \(P_{12}-P_{11}=(50102424777/17179869184)\eta^{12}\) is strictly below \(3\eta^{12}\), so this window lies inside \(D\le P_{11}+3\eta^{12}\) for sufficiently small \(\eta\). R596's localization gives bounded
\[
H=(y-y_*)/\eta^6,\qquad
y=\log(v/u),\qquad
y_*=\frac3{16}\eta^3+\frac{15}{64}\eta^4+\frac{301}{2048}\eta^5,
\]
and one of four ten-row endings. The rebuilt nine- and ten-row strict gaps are \(3/1048576\) and \(3/4194304\). In this window the pulled-back reader is \(+B\) for signed loss and \(\pm B\) for absolute loss. In either case \(D=1-(1-q-2b)F(y)\), where \(F(y)=(1+e^y)/\sqrt{2(1+e^{2y})}\), \(q\) is the minus trace, and \(b\) is the smaller plus-block eigenvalue. The seed angle is \(-\log(4/3)\), and the absolute increment of \(y\) at any row is at most \(-\log c=O(\eta)\) by the inherited positivity bounds. Since the terminal angle is \(O(\eta)\), the length is \(\Omega(\eta^{-1})\) and each of the last twelve inlets has angle \(O(\eta)\).

Write \(H_*=253/2048\). For the twelve eleven-row extensions of the forced ten-row endings, the exact degree-12 coefficient is the optimized suffix constant plus \((H-H_*)^2/8\). Its minimum constant is \(50102424777/17179869184\) and the strict gap is \(3/16777216\). The eleven-row transfer and the uniform Taylor remainder together cost \(O(\eta^{13})\). The thirteenth-order window therefore forces one of \(\mathtt{00101010120},\mathtt{01010101021},\mathtt{10101010120},\mathtt{11010101021}\) and gives \(H-H_*=O(\eta^{1/2})\). The lower-bound comparison can include all three possible earlier rows for each ending.

## Matched transfer through twelve rows

For the trace-one incoming state put \(\mu=(b,q,t)\), where \(t\) is the minus imbalance. The pinched state dominates \(c\) times the incoming state. If \(b+q\le 2\eta^2\), the leading eigenvalue of the pinched plus block is at least \(c(1-2\eta^2)\ge 1-\eta-2\eta^2>1/2\). The sum of the remaining eigenvalues is at most \(\eta+2\eta^2\). Their squared normalized mass is at most \([(\eta+2\eta^2)/(1-\eta-2\eta^2)]^2\le 2\eta^2\) for \(0<\eta\le1/20\). Starting from the seed this proves \(b+q\le2\eta^2\) at every depth. Positivity gives \(|t|\le q\). The same bounds hold from a pure reference inlet.

For any one of the fixed suffixes, the terminal angle map of a pure inlet is analytic near \((\eta,y_{\rm in})=(0,0)\). It is the identity at \(\eta=0\). The analytic inverse gives a pure inlet with exactly the actual terminal angle. The actual and reference trajectories lie in a common convex box with \(\mu=O(\eta^2)\) and \(y=O(\eta)\), where \(v\), the pinched plus radius and the square trace \(Z\) are bounded below by positive constants. Writing a tilde for pinched coordinates, the outgoing mass is
\[
\mu'=\big(\widetilde b^2,(\widetilde q^2+\widetilde t^2)/2,\widetilde q\,\widetilde t\big)/Z .
\]
The pinched minors are \(O(\eta)\) with bounded mass derivatives and \(O(\eta)\) angle derivatives, since at \(\eta=0\) they are the inlet minors \(\mu\). The outgoing mass derivatives in \((\mu,y)\) are thus \((O(\eta),O(\eta^2))\), including the derivative of \(Z^{-1}\). The side increment is \(\log(a/c)+\log(1+s\eta t/(2av))\) with \(a=1-\eta/2\) and \(s=\pm1\). Its derivatives in \((\mu,y)\) are \((O(\eta),O(\eta^3))\) by the bound on \(t\). The center increment is the constant \(\log c\).

Let \(m_i=\|\delta\mu_i\|\) and \(M_i,Y_i\) be the maximum mass and angle differences from \(i\) through the endpoint. The backward sum of the angle increment differences starts at zero terminal angle discrepancy. The one-step mass bound applies to each later mass. With a common constant \(K\) for the fixed suffix lengths these give
\[
Y_i\le K\eta M_i+K\eta^3Y_i,\qquad
M_i\le m_i+K\eta M_i+K\eta^2Y_i .
\]
Absorption gives \(M_i=O(m_i)\), \(Y_i=O(\eta m_i)\), and hence \(m_{i+1}\le K'\eta m_i\). Starting with \(m_0=O(\eta^2)\), twelve rows give \(m_{12}=O(\eta^{14})\). Since the angle agrees exactly, the loss difference is \(F(y)(\delta q+2\delta b)=O(\eta^{14})\). The constants involve a fixed number of rows and a common coordinate box, so they are independent of prefix length and of the terminal angle within the window.

As a check, use the mixed trace-one inlet \((b,q,\sqrt2\,t)=\eta^2(1/5,1/7,1/11)\) at the same terminal \(H_*\). The mixed-minus-pure loss is \(+\eta^{13}/5242880\) through degree 13 for \(\mathtt{01010101021}\). For \(\mathtt{001010101021}\) it vanishes through degree 13. [Exact output](runs/independent/stdout.json)

## Independent rational jets

Use trace-one scaled coordinates \(U=\sqrt2u,V=\sqrt2v,T=\sqrt2t\). At a pure inlet the rational circle chart is
\[
(U,V)=\frac{(1-k^2-2k,\ 1-k^2+2k)}{1+k^2},\qquad p=1,\quad q=T=0 .
\]
The side pinches are \((cp+\eta/2,cq+\eta/2,cU,aV+s\eta T/2,aT+s\eta V/2)\) in \((p,q,U,V,T)\), and the center multiplies \(V,T\) by \(c\). Squaring in the two blocks gives traces \(Z_+=\widetilde p^2/2+(\widetilde U^2+\widetilde V^2)/4\) and \(Z_-=\widetilde q^2/2+\widetilde T^2/4\). The new \(q,U,V,T\) are \((Z_-,\widetilde p\,\widetilde U,\widetilde p\,\widetilde V,\widetilde q\,\widetilde T)/(Z_++Z_-)\). The loss is \(1-(U+V)/2\).

The checker fixes the terminal residual \(V-e^y U\) coefficient by coefficient in \(k\). At zero defect each pure row is the identity on the circle and the residual derivative at \(k=0,y=0\) is \(4\). Each correction therefore divides the current residual coefficient by \(4\). The checker requires the entire residual to vanish in the truncated ring. Analyticity implies that if a parameter enters \(y\) multiplied by \(\eta^m\), its degree in the \(\eta^j\) coefficient is at most \(\lfloor j/m\rfloor\). Here \(m=6\) through degree 13, so three exact rational evaluations at \(H=-1,0,1\) recover all coefficients. The earlier ninth- and tenth-order suffix comparisons use \(m=5\) through degrees 10 and 11. The computation uses Python rational arithmetic and the inherited row laws. It uses the root coefficient table only for the final comparison. [Checker](audit.py) · [Exact output](runs/independent/stdout.json)

The twelve-row expansion through degree 13 for an actual word is
\[
D=P_{12}+\frac{(H-H_*)^2}{8}\eta^{12}
  +\left[B_\sigma(H_*)-\frac{12055}{262144}(H-H_*)\right]\eta^{13}+O(\eta^{14}) .
\]
The Taylor remainder for a pure reference is uniform by joint analyticity in \((\eta,y)\), bounded \(H\), and the finite suffix set. The matched transfer makes the same statement uniform over actual words.

| Twelve-row suffixes \(\sigma\) | \(34359738368\,B_\sigma(H_*)\) |
| --- | ---: |
| 001010101021, 010101010120, 101010101021, 110101010120 | 173804898101 |
| 201010101021, 210101010120 | 173804899637 |
| 000101010120, 011010101021, 100101010120, 111010101021 | 173805201205 |
| 200101010120, 211010101021 | 173805202741 |

## Uniform square completion

All twelve degree-13 phase polynomials have the same slope \(\beta=-12055/262144\), so \(L=|\beta|\) is a shared Lipschitz constant. Set \(x=H-H_*\) and \(g_\sigma=B_\sigma(H_*)-A\ge0\). The expansion gives
\[
D-P_{13}=g_\sigma\eta^{13}
+\frac{\eta^{12}}8(x+4\beta\eta)^2
-2\beta^2\eta^{14}+O(\eta^{14}),\qquad
2\beta^2=\frac{145323025}{34359738368}.
\]
The nonnegative terms give the lower bound throughout the window. Its complement already has \(D>P_{13}+\eta^{13}\). One choice of \(C,\eta_0\) covers both conventions and every finite word.

The twelve-row gap is \(3/67108864\). For any fixed \(0\le\epsilon<3/67108864\), a word satisfying \(D\le P_{13}+\epsilon\eta^{13}\) must have one of the four minimizing twelve-row endings for sufficiently small \(\eta\). The same conclusion applies along any family with \(D\le P_{13}+o(\eta^{13})\). Along a family with \(D\le P_{13}+O(\eta^{14})\) the square also gives \(H-H_*=O(\eta)\).

## Replay evidence

The independent run exited zero with empty stderr. The input manifest retains source paths and SHA-256 digests for exact snapshots. The run receipt records the Python executable, argument vector, working directory, input hashes, exact stdout and stderr, and exit status. [Source manifest](inputs/index.json) · [Command](runs/independent/command.json) · [Script snapshot](runs/independent/audit.input.py) · [Stdout](runs/independent/stdout.json) · [Stderr](runs/independent/stderr) · [Exit](runs/independent/exit)
