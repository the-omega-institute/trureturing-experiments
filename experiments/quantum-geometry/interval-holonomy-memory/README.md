# Interval holonomy readings for plane-wave exit velocity

Run `python3 ch39-interval-holonomy-memory.py` from this directory. The standard-library replay uses exact fractions. It checks the upper-bound primitive factor and an adaptive collision between two smooth profiles.

## Model and rate

Use a marked Brinkmann coordinate \(u\in[0,1]\), with the vacuum plus polarization \(H(u,x,y)=K(u)(x^2-y^2)\). A rectangle with constant transverse offsets differing in the marked \(x\)-direction by \(d\ne0\) has a signed transverse transport shift of \(d\int_a^b K(u)\,du\), using the forward-minus-return offset and the corresponding loop orientation. Thus the shift gives an exact interval integral for known \(d\). The reconstruction target is \(V(K)=X_K'(1)\) for \(X_K''=K X_K\), with \(X_K(0)=1,\ X_K'(0)=0\). Let \(K\in C_c^\infty(0,1)\), \(\|K\|_\infty\le M\), and \(\operatorname{Lip}(K)\le L\), where \(0<M\le1\) and \(L>0\). These are the same profile and curvature-coordinate assumptions as for point readings. Here the algorithm may adaptively request up to \(n\) intervals. [Full-window transport #959](https://github.com/the-omega-institute/trureturing-experiments/pull/959) · [Marked transport readouts #932](https://github.com/the-omega-institute/trureturing-experiments/pull/932) · [Point-readout rate #1065](https://github.com/the-omega-institute/trureturing-experiments/pull/1065)

The optimal deterministic worst-case absolute error has order \(n^{-2}\) for fixed \(L,M>0\). The point oracle has order \(n^{-1}\) on the same class. A full-window reading gives the linearized exit velocity at flat \(K=0\), since its derivative there is \(k\mapsto\int_0^1 k\). The lower bound below keeps all queried interval integrals equal and uses a nonzero earlier profile.

## Reconstruction from cell averages

Write \(g=1-M/2>0\). Let \(Y_Q''=QY_Q\), \(Y_Q(1)=1\), and \(Y_Q'(1)=0\), where \(Q\) is the piecewise constant reconstruction. Differentiating \(Y_QX_K'-Y_Q'X_K\) gives \((K-Q)Y_QX_K\). Subtracting the identity with \(X_Q\) gives
\[
V(K)-V(Q)=\int_0^1 Y_Q(u)X_K(u)(K(u)-Q(u))\,du.
\]
The initial data of \(X_K,X_Q\) coincide and the terminal data of \(Y_Q\) select their outgoing velocity difference. Volterra integration as in the point result gives \(\|X_K\|_\infty,\|Y_Q\|_\infty\le 1/g\) and \(\|X_K'\|_\infty,\|Y_Q'\|_\infty\le M/g\). In particular, \(\|(Y_Q X_K)'\|_\infty\le 2M/g^2\).

Use \(n\) equal cells and one interval reading per cell to set \(Q\) to its mean. On a cell \([a,b]\) of width \(h\), write \(P(u)=\int_a^u(K(s)-Q)\,ds\). It vanishes at both endpoints, and
\[
P(u)=\frac1h\int_a^u\int_u^b[K(s)-K(t)]\,dt\,ds,\qquad
|P(u)|\le \frac L2(u-a)(b-u).
\]
The last inequality integrates \(|K(s)-K(t)|\le L(t-s)\). Integration by parts on each cell removes the boundary term. The integrated primitive bound is \(Lh^3/12\), so the error satisfies
\[
|V(K)-V(Q)|\le \frac{ML}{6g^2n^2}.
\]

## Adaptive lower bound on the same class

Choose a nonnegative, nonzero, smooth baseline \(B\) supported strictly before \(I=(1/2,3/4)\) and below both caps. Its exiting velocity \(v=V(B)\) is positive because \(X_B\ge1\) by the positive Volterra series. On \(I\) the unperturbed forward derivative is \(v\) and the terminal solution \(Y_B=1\). Run the algorithm on \(B\), and split \(I\) at the at most \(2n\) query endpoints that lie in it. The resulting gaps \((a_j,b_j)\) have lengths \(h_j\) with sum \(|I|\).

Choose a fixed nonnegative \(\psi\in C_c^\infty(0,1)\) with \(c_\psi=\int\psi>0\) and \(\|\psi'\|_\infty,\|\psi''\|_\infty\le1\). Set
\[
 P(u)=\alpha\sum_j h_j^2\psi\!\left(\frac{u-a_j}{h_j}\right),\qquad
 K=B+P',\qquad
 0<\alpha\le\min(M,L,vg/2).
\]
Extend the summands by zero. The perturbation stays inside the caps and is supported after \(B\). Its integral over \([a,b]\) is \(P(b)-P(a)\), which is exactly zero when \(a,b\) are baseline query endpoints. Induction over the adaptive choices gives the same transcript and output on \(K\) and \(B\).

On \(I\), \(X_K'\) stays at least \(v/2\). Indeed, both forward solutions agree before the perturbation, and the accumulated change in the derivative there is bounded by \(\|X_K\|_\infty\|P'\|_1\le\alpha/g\). Use the Wronskian identity with \(Q=B\) and then integrate by parts to obtain
\[
V(B)-V(K)=\int_I X_K' P
 \ge \frac{v\alpha c_\psi}{2}\sum_j h_j^3
 \ge \frac{v\alpha c_\psi |I|^3}{2(2n+1)^2}.
\]
The last step is convexity of the cube on nonnegative lengths. One of the two input errors must be at least half this separation. This proves the lower bound \(v\alpha c_\psi |I|^3/[4(2n+1)^2]\) for every deterministic rule.

The replay uses the rational precursor \(\psi_0(t)=t^3(1-t)^3/2\) on \([0,1]\), extended by zero. It is \(C^2\) with \(\|\psi_0\|_\infty=1/128\), \(\|\psi_0'\|_\infty\le3/32\), \(\|\psi_0''\|_\infty\le15/16\), and integral \(1/280\). The baseline uses a copy of height factor \(1/4\) and width \(1/4\). The gap primitives use copies on contracted supports and the corresponding squared widths. Convolution with a nonnegative smooth unit-mass kernel of support radius \(1/1000\) preserves the integrals and derivative caps and keeps the supports away from the queried endpoints. The script checks the exact readings and a positive velocity separation for every such smoothing kernel. It also checks the upper-bound primitive mass on the affine control, which is an auxiliary example for the cell estimate.
