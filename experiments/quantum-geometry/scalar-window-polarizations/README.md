# Plane-wave polarizations from scalar clock windows

Run `python3 ch39-scalar-window-polarizations.py` from this directory with the sibling world-operator-holonomy-markings directory present. The replay uses exact fractions. It checks two calibrated clocks and offsets, all three possible ranks, a full-window collision, and a two-landmark noise fixture. [Experiment #1130](https://github.com/the-omega-institute/trureturing-experiments/issues/1130)

## Scalar readout and exact inverse

Use the marked vacuum Brinkmann plane wave with \(H(u,X)=X^{\mathsf T}K(u)X\) and
\[
K(u)=\begin{pmatrix}a(u)&b(u)\\b(u)&-a(u)\end{pmatrix},
\qquad F(u)=\int_0^u (a(s),b(s))\,ds.
\]
Use the supplied Brinkmann timing, flat-screen coordinate convention, and fixed nonzero transverse displacement \(d\) from the returning to the forward leg. The integrated null transport of the fixed-offset rectangle spanning \([u,v]\) has transverse shift \(s=(\int_u^v K)d\) in the adapted null frame. The two infinitesimal null-rotation generators commute, and the other rectangle legs have \(du=0\). This fixes the normalization of the shift and extends the constant-profile example. [Rational loop #920](https://github.com/the-omega-institute/trureturing-experiments/pull/920) · [Integrated window formula #959](https://github.com/the-omega-institute/trureturing-experiments/pull/959)

Write the base clock as a future unit timelike vector \(T\), with known \(\alpha=-g(T,k)>0\) along the parallel null leg \(k\). The holonomy \(N_s\) sends \((t_u,t_v,t_\perp)\) to \((t_u,t_v+s\cdot t_\perp+|s|^2t_u/2,t_\perp+t_us)\). In the pairing \(g(T,N_sT)\) the mixed term cancels, and \(-2(g(T,N_sT)+1)=\alpha^2|s|^2\). Since the square of the integrated \(K\) is \(\|F(v)-F(u)\|^2 I\), the normalized scalar reading is
\[
D(u,v)=\frac{-2(g(T,N_sT)+1)}{\alpha^2\|d\|^2}=\|F(v)-F(u)\|^2.
\]
Each reading uses the clock and null leg in its base frame. The comparison of windows uses the same Brinkmann coordinate calibration even when their base times differ. The scalar is symmetric under reversing the window. [Clock magnitude #932](https://github.com/the-omega-institute/trureturing-experiments/pull/932)

Since \(F(0)=0\), the reads \(D(0,u),D(0,v),D(u,v)\) give the Gram kernel
\[
 g(u,v)=F(u)\cdot F(v)=\tfrac12[D(0,u)+D(0,v)-D(u,v)].
\]
If two profiles have the same reads, the linear map sending each \(F(u)\) to its counterpart is well defined on the span. Each finite linear combination has the same squared norm on either side. The map is an isometry and extends to an orthogonal transformation of the plane. At rank zero every integrated polarization vanishes. At rank one a nonzero anchor determines the scalar coefficient of every \(F(u)\) by a Gram ratio. At rank two two independent anchors determine the coordinates by a \(2\times2\) Gram solve. This argument works for finite sets of sample times as well as the whole interval. When the profile is continuous, differentiating the exact whole-interval reconstruction recovers \(K\) up to the same orthogonal transformation on \((a,b)\). An actual rotation of the transverse screen acts on \((a,b)\) by double its angle, and a screen reflection changes the sign of \(b\) in a suitable frame. These generate the entire orthogonal ambiguity on the polarization plane.

Full-span recovery needs overlapping windows. For example \(F_0(u)=(u,0)\) and \(F_1(u)=(u,u(1-u))\) on \([0,1]\) have identical full-window transports for every offset because \(F_0(1)=F_1(1)\). Their ranks differ, and the reads on \([0,1/2]\) differ by \(1/16\). The metric, clock normalization and rectangle geometry are supplied here.

## Error from two landmarks

For landmark times \(u_1,u_2\), let \(A\) have columns \(F(u_1),F(u_2)\), \(G=A^{\mathsf T}A\), and \(\lambda=\lambda_{\min}(G)>0\). Let \(b(t)=A^{\mathsf T}F(t)\), obtained from the Gram kernel. In coordinates rotated by the orthogonal polar factor of \(A\), the exact profile is \(f(t)=G^{-1/2}b(t)\). Apply the same Gram formulas to squared readings with uniform absolute errors at most \(\epsilon\), using zero for readings of zero-length windows. This gives \(\widehat G,\widehat b(t)\) and the estimator \(\widehat f(t)=\widehat G^{-1/2}\widehat b(t)\). It takes three distinct windows involving only the origin and the landmarks, then at most three windows per additional time.

The diagonal Gram errors are at most \(\epsilon\) and each off-diagonal or vector-coordinate error is at most \(3\epsilon/2\). Thus \(\|\widehat G-G\|_F\le3\epsilon\) and \(\|\widehat b-b\|\le3\epsilon/\sqrt2\). If \(\epsilon\le\lambda/6\), then \(\widehat G\) is positive definite with minimum eigenvalue at least \(\lambda/2\). With \(P=\widehat G^{1/2}, Q=G^{1/2}\), the equation
\[
P(P-Q)+(P-Q)Q=\widehat G-G
\]
implies \(\|P-Q\|_F\le3\epsilon/(\sqrt{\lambda/2}+\sqrt\lambda)\), by diagonalizing \(P\) on the left and \(Q\) on the right. Decompose the error using \(\widehat f-f=P^{-1}(\widehat b-b)+P^{-1}(Q-P)f\). This gives the pointwise bound
\[
 \|\widehat f(t)-f(t)\|\le
 \frac{3\epsilon}{\sqrt\lambda}+\frac{3\epsilon}{\lambda}\,\|F(t)\|.
\]
The choice of reference orientation is the same for every time. The estimate controls the integrated polarizations. Derivative stability for noisy data requires additional regularity and a differentiation procedure. For example an added term \(\sin(2\pi m u)/(2\pi m)\) tends uniformly to zero while its derivative has constant supremum norm. Perturbation of squared-distance reconstruction is standard in Euclidean trilateration. The bound above uses the three specific clock windows and the calibrated plane-wave dictionary. [Arias-Castro, Javanmard and Pelletier](https://arxiv.org/abs/1810.09569)
