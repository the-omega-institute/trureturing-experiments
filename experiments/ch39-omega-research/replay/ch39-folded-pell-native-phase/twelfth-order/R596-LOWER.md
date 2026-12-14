# R596 independent review of the R595 twelfth-order lower bound

**Approve the lower bound.** In the fixed Pell laboratory there are \(C,\eta_0>0\) such that for every \(0<\eta<\eta_0\), every finite native word \(w\), and either loss convention,
\[
D(w,\eta)\ \ge\ P_{11}(\eta)+\frac{50102424777}{17179869184}\eta^{12}-C\eta^{13}.
\]
The quantifier over words includes the empty word and words whose length depends arbitrarily on \(\eta\). The model uses the seed \(ww^{\mathsf T}/10\) with seed vector \((2,1,1,-2)^{\mathsf T}\), reader \(E_{02}+E_{21}+E_{20}-E_{12}\), the 64 gates pinned at \(33b070763fe518b562f133e8d4abe9b2ea54f734\), and common retention \(c=1-\eta\). The audit inherits the reviewed native row and reader geometry and the eight-row localization. It recomputes the subsequent coefficient comparisons and verifies their transfer to native words. The upper construction is under separate review. The fixed-strength global crossing remains open. [R595 claim](inputs/r595-proof.md) · [R594 lower review](inputs/r594-review.md) · [R592 lower review](inputs/r592-lower.md)

## Uniform transfer from an arbitrary prefix

Use the reviewed pulled-back block coordinates \((p,q,u,v,t)\), with \(p=1-q\), \(u,v>0\), \(p\ge q\), and \(|t|\le v\). Write \(y=\log(v/u)\) and \(\mu=(b,q,t)\), with \(b\) the smaller plus-block eigenvalue. The seed has \(\mu=0\) and \(y=-\log(4/3)\). The pinch has the form \(\widetilde X=cX+\eta\mathcal D(X)\), where \(\mathcal D\) is the relevant frame dephasing. If \(b+q\le2\eta^2\), the leading eigenvalue of the pinched plus block is at least \(c(1-2\eta^2)\ge1-\eta-2\eta^2>1/2\). This follows by evaluating the pinched state on the incoming leading plus eigenvector. The remaining pinched eigenvalues have total mass at most \(\eta+2\eta^2\). Their normalized squared mass is bounded by
\[
\left(\frac{\eta+2\eta^2}{1-\eta-2\eta^2}\right)^2\le2\eta^2
\qquad(0<\eta\le1/20).
\]
Thus \(b+q\le2\eta^2\) holds by induction and \(|t|\le q\) by positivity. The bound applies at every inlet, including those reached by arbitrarily long words.

The reviewed reader gap and terminal loss formula apply in the window \(D\le P_9+2\eta^{10}\). Signed loss requires the pulled-back reader \(+B\), and absolute loss admits either sign. Both use \(D=1-(1-q-2b)F(y)\) with \(F(y)=(1+e^y)/\sqrt{2(1+e^{2y})}\). Since \(D\ge1-F(y)\) and \(1-F\) has a unique zero and curvature \(1/4\) there, \(|y|=O(\eta)\) in the window. Side and center increments have absolute value at most \(-\log c=O(\eta)\) by the reviewed row law. A word in this window therefore has length at least a constant times \(\eta^{-1}\). In particular, all eleven rows are present for a common sufficiently small \(\eta\), and all eleven suffix inlets have phase \(O(\eta)\).

For a fixed suffix of length \(s\le 11\), match the pure-inlet reference to the actual terminal phase. At \(\eta=0\) the pure terminal angle map is the identity. Its analytic inverse yields a reference with inlet and intermediate phases \(O(\eta)\) and masses \(O(\eta^2)\). Take a common convex box with those bounds that contains the actual and reference trajectories. The trace normalizer, pinched plus radius and \(v\) are bounded away from zero on the box. At \(\eta=0\) the pinched minor coordinates equal the inlet masses. Analyticity then gives pinched minors of size \(O(\eta)\), mass derivatives \(O(1)\), and angle derivatives \(O(\eta)\). The outgoing mass coordinates are the degree-two expressions \((\widetilde b^2,(\widetilde q^2+\widetilde t^2)/2,\widetilde q\widetilde t)/Z\), where \(Z\) is the square trace. Hence the mass update has derivatives \(O(\eta)\) in \(\mu\) and \(O(\eta^2)\) in \(y\). A side phase increment is
\[
\log(a/c)+\log(1+\sigma\eta t/(2av)),\qquad a=1-\eta/2,\quad \sigma\in\{1,-1\}.
\]
Its derivatives are \(O(\eta)\) in \(\mu\) and \(O(\eta^3)\) in \(y\), because \(t=O(\eta^2)\). The center increment is \(\log c\).

Let \(m_i=\|\delta\mu_i\|\), and let \(M_i,Y_i\) be the greatest mass and phase differences from index \(i\) through the endpoint. Backward summation of phase increments from the exactly matched endpoint gives \(Y_i\le K\eta M_i+K\eta^3Y_i\). Forward summation of mass increments gives \(M_i\le m_i+K\eta M_i+K\eta^2Y_i\). One \(K\) works for these sums because they have at most eleven terms. Absorbing yields \(M_i=O(m_i)\) and \(Y_i=O(\eta m_i)\), so the one-step mass bound gives \(m_{i+1}\le K'\eta m_i\). The initial mass difference is \(O(\eta^2)\). Equal terminal phases imply \(\delta D=F(y)(\delta q+2\delta b)\), giving a uniform \(O(\eta^{s+2})\) loss error. The proof uses the invariant at the first suffix inlet and propagates differences over the fixed suffix. This is the step that removes dependence on total depth.

## Exact phase comparisons and forced suffixes

The checker uses a projective section in scaled variables \((p,q,U,V,T)\), where \(U=\sqrt2u\), \(V=\sqrt2v\), and \(T=\sqrt2t\) before rescaling. At every step it divides all five coordinates by the outgoing \(U\), so only \((p,q,1,V,T)\) are needed. A pure inlet has \(p=\sqrt{(1+V^2)/2}\) and \(q=T=0\). The row pinches follow from the reviewed projections. Following the pinch, write \((\widetilde p,\widetilde q,\widetilde U,\widetilde V,\widetilde T)\) for the homogeneous coordinates and \(L=\widetilde p\widetilde U\). The outgoing projective coordinates satisfy
\[
p'=\frac{2\widetilde p^2+\widetilde U^2+\widetilde V^2}{4L},
\quad
q'=\frac{2\widetilde q^2+\widetilde T^2}{4L},
\quad
V'=\frac{\widetilde V}{\widetilde U},
\quad
T'=\frac{\widetilde q\widetilde T}{L}.
\]
The checker sets the final \(V\) to \(\exp(y)\) by exact coefficientwise reversion in the inlet ratio. The derivative of the terminal ratio with respect to the inlet ratio at the pure zero-defect Bell point is one. The exact terminal residual vanishes through the requested degree before the checker evaluates \(D=1-(1+V)/(2(p+q))\). Phase variables are symbolic over the rationals. The checker derives the minimizing suffix sets from each table before comparing them and the coefficients to the receipts. [Checker](audit.py) · [Exact output](runs/independent/stdout.json)

In the twelfth-order window \(D\le P_{11}+3\eta^{12}\), the reviewed \(P_9+2\eta^{10}\) window applies because the tenth coefficient is \(131665715/134217728<2\). R592 gives the eight-row endings and bounded \(z\) with \(y=3\eta^3/16+15\eta^4/64+z\eta^5\). For the twelve nine-row extensions the checker obtains
\[
D=P_9+\eta^{10}\left[A_\sigma+\frac{(z-301/2048)^2}{8}\right]+O(\eta^{11}).
\]
The gap \(3/1048576\) is strictly positive. As the twelfth-order window has upper threshold \(P_9+(\min A_\sigma)\eta^{10}+O(\eta^{11})\), the actual nine-row ending is in \(\{\mathtt{001010120},\mathtt{010101021},\mathtt{101010120},\mathtt{110101021}\}\) for sufficiently small \(\eta\).

Put \(y_*=3\eta^3/16+15\eta^4/64+301\eta^5/2048\) and \(d=(y-y_*)/\eta^5\). For the twelve ten-row extensions the checker obtains
\[
D=P_{10}+\frac{\eta^{10}}{8}\left(d-\frac{253}{2048}\eta\right)^2
  +A_\tau^{(11)}\eta^{11}+O(\eta^{12}).
\]
The square completion absorbs a common degree-twelve term into the remainder. The minimum is \(908470699/536870912\) and the strict gap is \(3/4194304\). Subtract \(P_{11}\) and use the window inequality. Both the square and the suffix excess are nonnegative with sum bounded by a uniform constant times \(\eta^{12}\). This forces a ten-row ending in \(\{\mathtt{0010101021},\mathtt{0101010120},\mathtt{1010101021},\mathtt{1101010120}\}\) and \(d=O(\eta)\). In particular \(H=d/\eta\) is uniformly bounded *before* expanding at degree twelve.

On each of the twelve eleven-row extensions \(\rho\), the checker evaluates directly at \(y=y_*+H\eta^6\) and also substitutes \(d=\eta H\) into the expansion obtained at \(y_*+d\eta^5\). The results agree. With the matched transfer for \(s=11\),
\[
D=P_{11}+\eta^{12}\left[C_\rho-\frac{64009}{33554432}
            +\frac{(H-253/2048)^2}{8}\right]+O(\eta^{13}).
\]
Analyticity on the bounded \(H\) interval and the finite set of suffixes gives a common Taylor constant. The table lists the centered constants.

| Eleven-row endings \(\rho\) | \(17179869184\,C_\rho\) |
| --- | ---: |
| 00101010120, 01010101021, 10101010120, 11010101021 | 50135197385 |
| 20101010120, 21010101021 | 50135200457 |
| 00010101021, 01101010120, 10010101021, 11101010120 | 50135672521 |
| 20010101021, 21101010120 | 50135675593 |

The minimum after phase optimization subtracts \(64009/33554432=32772608/17179869184\), giving \(50102424777/17179869184\). The smallest positive eleven-row gap is \(3/16777216\). The archived ending \(\mathtt{00010101021}\) pays \(29/1048576\) even after optimizing its phase. The mixed inlet \((b,q,\sqrt2t)=\eta^2(1/5,1/7,1/11)\) changes the matched ten-row loss for \(\mathtt{0010101021}\) by \(+\eta^{12}/1310720+O(\eta^{13})\). Prepending row \(\mathtt{0}\) makes the same difference \(O(\eta^{13})\). This exact control exhibits degree-twelve inlet dependence for ten rows. The uniform eleven-row estimate follows from the derivative bounds for every admissible inlet.

## Quantifiers

Drop the nonnegative square in the localized window. Outside that window, \(D>P_{11}+3\eta^{12}\), and \(3\) exceeds the optimized coefficient. Taking one sufficiently small \(\eta_0\) and one \(C\) for the two loss conventions proves the bound. All comparisons are pointwise for \(0<\eta<\eta_0\). Taking an infimum uses this same inequality and requires no minimizing word, convergence of individual words, or bound on their lengths. The proof compares with an enlargement that includes every three-symbol extension of a forced suffix. Native realizability of the limiting phase and suffix would be needed for an upper bound.

The eleven-row gap also forces one of the four eleven-row minimizers along any family with \(D\le P_{11}+(50102424777/17179869184+o(1))\eta^{12}\). On that family \(H\to253/2048\) by the square. The wider \(P_{11}+3\eta^{12}\) window guarantees the four ten-row endings and bounded \(H\), and uses all twelve eleven-row comparisons.

## Replay evidence

The independent replay exited zero with empty stderr. Its command and input hashes, exact script snapshot, output bytes and exit receipt are preserved in the target. Source snapshots preserve the prior receipts as read. [Input index](inputs/index.json) · [Command](runs/independent/command.json) · [Script snapshot](runs/independent/audit.input.py) · [Stdout](runs/independent/stdout.json) · [Stderr](runs/independent/stderr) · [Exit](runs/independent/exit)

The exact replay used the SymPy workflow described by Timothy Kassis, Vinayak Agarwal, Yuhuan He, Darshil Patel and Aubrey M. Brueckner (2026), *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*. [arXiv](https://arxiv.org/abs/2609.00065)
