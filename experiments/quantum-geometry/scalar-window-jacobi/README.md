# Recovering the Jacobi transfer from scalar clock windows

Run `python3 ch39-scalar-window-jacobi.py` from this directory. The exact replay checks scalar reconstruction on the grid for all three ranks and certifies separation of two smooth profiles with the same adaptive readings. The plane-wave timing, fixed transverse offset, and normalization of the clock comparison are supplied. [Experiment #1135](https://github.com/the-omega-institute/trureturing-experiments/issues/1135) · [Scalar window law #1132](https://github.com/the-omega-institute/trureturing-experiments/pull/1132) · [Signed interval rate #1073](https://github.com/the-omega-institute/trureturing-experiments/pull/1073)

## Data and target

On \(0\le u\le1\), use the Brinkmann vacuum plane wave \(H(u,x)=x^{\mathsf T}K(u)x\), with \(K(u)=\begin{psmallmatrix}a(u)&b(u)\\ b(u)&-a(u)\end{psmallmatrix}\) smooth and compactly supported in the interior. Fix \(\|K\|_\infty\le M\le1\) and \(\operatorname{Lip}(K)\le L\) in operator norm, with \(M,L>0\). One measurement returns the scalar squared distance \(D(v,w)=\|F(w)-F(v)\|^2\), where \(F(u)=\int_0^u(a,b)\), by the calibrated rectangle law of #1132. The estimator receives at most \(n\) intervals, potentially selected adaptively, with exact answers. The target is the full \(4\times4\) transfer \(T_K\) of \(x''=Kx\) acting on \((x,x')\). Use the error
\[
 d(T_1,T_2)=\min_{R\in O(2)}\|T_1-\operatorname{diag}(R,R)T_2\operatorname{diag}(R,R)^{\mathsf T}\|_{\mathrm{op}},
\]
with the Euclidean matrix operator norm on \((x,x')\) in the supplied coordinate scale. This loss is a metric on the orbits because the conjugating group is compact and acts isometrically. Let \(e_n\) be the deterministic minimax error. For fixed \(M,L\), \(e_n=\Theta(n^{-2})\).

## Upper bound

Use the \(m+1\) endpoints of \(m=\lfloor n/3\rfloor\) equal cells for \(n\ge3\). The first at most \(m\) distances from the origin \(F(0)=0\) determine all grid norms. If one norm is nonzero, use its node as the first landmark and read its distances to each other node. The first row of Gram products and the norms decide whether another node has positive squared distance from the first landmark line. If there is such a node, the distances from that second landmark determine all remaining Gram coordinates. The algorithm uses at most \(3m\) scalar reads and handles rank zero, one, and two. Consequently the grid vectors, their increments, and the resulting piecewise-constant mean curvature \(Q\) are recovered up to a common orthogonal action on the polarization plane. Under a transverse screen rotation by angle \(\phi\), \(K\mapsto RKR^{\mathsf T}\) rotates \((a,b)\) by \(2\phi\). A screen reflection induces a polarization reflection. These transformations realize every orthogonal action on the polarization plane. The corresponding \(T_Q\) changes by conjugacy by \(\operatorname{diag}(R,R)\).

For the error analysis take \(Q\) in the actual frame. Write \(A_K=\begin{psmallmatrix}0&I\\K&0\end{psmallmatrix}\), let \(\Phi_K(t,s)\) be its evolution, and use \(B(P)=\begin{psmallmatrix}0&0\\P&0\end{psmallmatrix}\). Duhamel's identity reads
\[
 T_K-T_Q=\int_0^1 \Phi_Q(1,t)B(K-Q)\Phi_K(t,0)\,dt .
\]
On a cell \([a,b]\), \(P(t)=\int_a^t(K-Q)\) vanishes at both endpoints. The two-variable averaging argument of #1073 gives \(\|P(t)\|\le L(t-a)(b-t)/2\), so \(\int_a^b\|P(t)\|\,dt\le L(b-a)^3/12\). Integration by parts on the cell replaces \(B(K-Q)\) by \(B(P)\), with the derivative landing on either propagator. Both generators have norm at most one and \(\|\Phi_Q(1,t)\|\|\Phi_K(t,0)\|\le e\). Hence
\[
d(T_K,T_Q)\le \frac{eL}{6m^2}.
\]
The output can be computed from the ordered matrix exponentials of the constant generators on the cells.

## Adaptive lower bound in the quotient

Fix a nonnegative scalar baseline \(B\) smooth and supported before \(I=(1/2,3/4)\), with positive mass, below both caps. Run the rule on \(K_B=\operatorname{diag}(B,-B)\). In \(I\), its at most \(2n\) queried endpoints leave gaps of lengths \(h_j\) totaling \(|I|\). Let \(P\ge0\) be the sum of smoothly supported copies of a fixed nonnegative bump \(\psi\) in these gaps, with height factor \(\alpha h_j^2\). Choose \(\psi\) so that its integral \(c_\psi>0\) and its first two derivative bounds are at most one. Then \(\|P'\|_\infty,\operatorname{Lip}(P')\le\alpha\). Use \(K=\operatorname{diag}(B+P',-B-P')\). Every queried interval has exactly the same integrated curvature on both profiles because \(P\) vanishes at each queried endpoint. Thus the entire scalar transcript is identical, including adaptive choices. Also
\[
 \int_I P=\alpha c_\psi\sum_j h_j^3
 \ge \alpha c_\psi |I|^3/(2n+1)^2 .
\]

For sign \(s\in\{+1,-1\}\), let \(v_s\) be the exiting derivative of \(X''=sBX\) with \(X(0)=1,\ X'(0)=0\). The positive Volterra series gives \(v_+\ge\int B>0\). For the minus branch let \(g=1-M/2\). Until a possible first zero, \(0<X\le1\) by concavity and the Volterra equation gives \(X\ge g\), excluding a zero. Hence \(v_-\le-g\int B<0\). Inside \(I\) these unperturbed slopes are constant. Choose a fixed \(0<\alpha\le\min(M,L,g\min(v_+,-v_-)/2)\). The curvature supports of baseline and perturbation are disjoint. Along \(I\), the perturbed slopes differ from the unperturbed ones by at most \(\|P'\|_1/g\le\alpha/g\), since the forward Volterra equation bounds the perturbed \(X\) by \(1/g\). The slopes therefore retain signs and at least half their magnitudes.

In the Wronskian identity from #1073 choose the unperturbed backward solution for each sign, with terminal data \(Y(1)=1, Y'(1)=0\). It is identically one after the baseline support and throughout \(I\). If \(X_s\) denotes the perturbed forward solution, the change in exit velocity for the sign \(s\) is
\[
 \int_I sX_s P'=-s\int_I X_s'P .
\]
Both changes are negative. The lower-left block of \(T_K\) takes initial separation to outgoing velocity when the initial relative velocity is zero. Its trace falls relative to the baseline by at least \((v_+-v_-)\int_I P/2\), and that trace is invariant under common screen conjugacy. For a \(2\times2\) block the magnitude of its trace is at most twice the full matrix operator norm. The orbit separation is therefore at least half the trace gap, and one of the two errors of the common estimate is at least half that orbit separation. Thus
\[
 e_n\ge (v_+-v_-)\alpha c_\psi |I|^3/[8(2n+1)^2].
\]
The rational lower fixture reuses the early positive baseline and support contraction of #1073. It computes the identical three-query scalar transcript and certifies a trace gap of at least \(1511991/40140800000000000000\) for the smooth class. The upper fixture checks the grid coordinates in an exact landmark basis and replays the screen action using real rational matrices.
