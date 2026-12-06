# Noisy scalar clock windows and Jacobi transfer

Run `python3 ch39-noisy-scalar-window-jacobi.py` from this directory. The rational replay applies bounded errors to squared-distance readings and recovers grid primitives in the near-zero, rank-one, near-rank-one, and rank-two cases. It also certifies a smooth profile with an outgoing velocity gap of at least \(1/100\) whose squared-distance readings can all be hidden by a noise budget of \(1/10000\). [Experiment #1140](https://github.com/the-omega-institute/trureturing-experiments/issues/1140)

## Measurement and error

On \(0\le u\le1\), work with the vacuum Brinkmann profile
\[
K(u)=\mathcal Q(f(u)),\qquad
\mathcal Q(a,b)=\begin{pmatrix}a&b\\b&-a\end{pmatrix},
\qquad F(u)=\int_0^u f(s)\,ds .
\]
The profile is smooth and compactly supported in \((0,1)\), with fixed caps \(\|K\|_\infty\le M\le1\) and \(\operatorname{Lip}(K)\le L\), where \(M,L>0\). The timing, transverse offset, and comparison normalization from the scalar clock law are supplied. One read of \((a,b)\) is a number \(\widehat D_{ab}\) with \(|\widehat D_{ab}-\|F(a)-F(b)\|^2|\le\varepsilon\). Allow at most \(n\) deterministic queries, with each interval allowed to depend on all previous readings. [Scalar window calibration #1132](https://github.com/the-omega-institute/trureturing-experiments/pull/1132) · [Exact recovery #1136](https://github.com/the-omega-institute/trureturing-experiments/pull/1136)

The target \(T_K\) carries \((x,x')\) from 0 to 1 for \(x''=Kx\). Measure error by
\[
d(T,S)=\min_{R\in O(2)}\|T-\operatorname{diag}(R,R)S\operatorname{diag}(R,R)^{\mathsf T}\|_{\mathrm{op}}.
\]
For fixed \(M,L\), the deterministic minimax error is \(\Theta(n^{-2}+\sqrt{\varepsilon})\) for \(n\ge3\) and sufficiently small \(\varepsilon\ge0\). The constants can depend on the caps. The norm and the noise budget are in the supplied coordinate and clock calibration.

## Grid reconstruction with bounded noise

Use \(m+1\) equally spaced nodes, with
\[
m=\min\{\lfloor n/3\rfloor,\lfloor\varepsilon^{-1/4}\rfloor\}
\]
for \(0<\varepsilon\le 1\), and \(m=\lfloor n/3\rfloor\) for \(\varepsilon=0\). Write \(F_j=F(j/m)\) and \(D_{ij}=\|F_i-F_j\|^2\). Start with the \(m\) origin reads. Cache one reading per unordered pair and use exact zero for self-distances. Each additional anchor row costs at most \(m-1\) reads since its distance to the origin is cached and its self-distance is known. The procedure uses at most \(3m\) reads, including when an anchor repeats. Choose the first maximizer in each selection so the rule is deterministic.

1. Choose \(A\) maximizing \(\widehat D_{0A}\). If \(\widehat D_{0A}\le4\varepsilon\), return all zero vectors. Since \(F_0=0\), every \(\|F_j\|\le\sqrt{5\varepsilon}\).
2. Otherwise read the row from \(A\). Let \(a=\|F_A\|\), \(\hat a=\sqrt{\widehat D_{0A}}\), and take the true horizontal axis along \(F_A\). Write \(x_j\) for each true horizontal coordinate. By maximality, \(a^2>3\varepsilon\), \(\|F_j\|\le2a\), and \(\hat a\ge\sqrt{3/4}\,a\). Set
   \[
   \hat x_j=\hat g_{Aj}/\hat a,\qquad
   \hat g_{ij}=(\widehat D_{0i}+\widehat D_{0j}-\widehat D_{ij})/2 .
   \]
   Each available Gram entry has error at most \(3\varepsilon/2\). Using \(|\hat a-a|\le\varepsilon/a\) and \(|x_j|\le2a\) gives \(|\hat x_j-x_j|\le5\varepsilon/a\).
3. Form \(\hat r_{jj}=\widehat D_{0j}-\hat x_j^2\) and choose \(B\) maximizing it. The true residual Gram is \(r_{ij}=y_i y_j\), where \(y_j\) is the vertical coordinate. Every computed entry \(\hat r_{ij}=\hat g_{ij}-\hat x_i\hat x_j\) has error at most \(32\varepsilon\), since the product error is bounded by \(20\varepsilon+25\varepsilon^2/a^2\). If \(\hat r_{BB}\le64\varepsilon\), return \((\hat x_j,0)\). Every true vertical coordinate satisfies \(|y_j|\le\sqrt{96\varepsilon}\).
4. Otherwise read the row from \(B\), choose the vertical axis so \(b=y_B>0\), let \(\hat b=\sqrt{\hat r_{BB}}\), and return \((\hat x_j,\hat y_j)\) with \(\hat y_j=\hat r_{Bj}/\hat b\). Here \(b^2>32\varepsilon\), \(|y_j|\le2b\), and \(\hat b\ge\sqrt{2/3}\,b\) by maximality and the residual error bound. With \(|\hat b-b|\le32\varepsilon/b\) this gives \(|\hat y_j-y_j|\le120\varepsilon/b\).

Combining coordinate errors gives \(\|\hat F_j-F_j\|\le32\sqrt{\varepsilon}\) in the aligned axes in all branches. The origin remains exactly zero. A screen rotation by \(\phi\) acts on \(f\) by a rotation through \(2\phi\), and a screen reflection induces a reflection on \(f\). Thus any polarization alignment comes from a common screen transformation and the corresponding transfer conjugation in the loss. The proof covers arbitrary real readings. The replay selects fixtures with rational anchor lengths so that all its computations use exact fractions. [Screen action and exact landmarks #1136](https://github.com/the-omega-institute/trureturing-experiments/pull/1136) · [Related results on perturbed distances and alignment](https://www.jmlr.org/papers/v21/18-720.html)

## From grid primitives to the transfer

Linearly interpolate \(\hat F_j\) and set \(Q=\mathcal Q(\hat F')\) on the cells. Work in the aligned axes. The interpolation of exact \(F_j\) differs from \(F\) by at most \(L/(8m^2)\). Indeed the interpolation error on \([a,b]\) at \(t\) is a weighted difference of the averages of \(f\) on \([a,t]\) and \([t,b]\). The difference of averages has norm at most \(L(b-a)/2\) by pairing points in the two intervals and integrating their distances. Multiplying by \((t-a)(b-t)/(b-a)\) gives the bound. Therefore
\[
E:=\|F-\hat F\|_\infty\le L/(8m^2)+32\sqrt\varepsilon,\qquad
\|Q\|_\infty\le M+64m\sqrt\varepsilon\le M+64 .
\]
Use \(T_Q\), computed by the ordered exponentials of the constant generators on the cells.

For \(P=K,Q\) let \(\Phi_P(t,s)\) propagate the first-order generator \(A_P=\begin{psmallmatrix}0&I\\P&0\end{psmallmatrix}\). The two generators have norms at most \(C=\max\{1,M+64\}\), and the product \(\|\Phi_Q(1,t)\|\|\Phi_K(t,0)\|\) is bounded by \(e^C\). Set \(G(t)=\begin{psmallmatrix}0&0\\\mathcal Q(F-\hat F)(t)&0\end{psmallmatrix}\), so \(G'=A_K-A_Q\) almost everywhere and \(\|G\|_\infty\le E\). Duhamel followed by integration by parts gives
\[
T_K-T_Q=\left[\Phi_Q(1,t)G(t)\Phi_K(t,0)\right]_0^1
-\int_0^1\left[
(\partial_t\Phi_Q(1,t))G(t)\Phi_K(t,0)
+\Phi_Q(1,t)G(t)\partial_t\Phi_K(t,0)
\right]dt.
\]
The starting boundary term vanishes by \(G(0)=0\). The terminal term is at most \(e^C E\), and the integral is at most \(2Ce^C E\). These estimates also apply across the grid breakpoints since the primitive and propagators are absolutely continuous. The error is at most \(e^C(1+2C)E=O(n^{-2}+\sqrt{\varepsilon})\).

## Lower bounds with adaptive intervals

With zero noise the equal-transcript profiles of #1136 already force error \(\Omega(n^{-2})\) under screen conjugation. For a second lower bound choose any nonnegative, smooth, compactly supported scalar bump \(h\) of mass one and set \(K_\lambda=\lambda h\,\operatorname{diag}(1,-1)\) with \(\lambda=\sqrt{\varepsilon}\). It satisfies both caps for sufficiently small \(\varepsilon\). For every possible interval its exact scalar read is \(\lambda^2|\int_a^b h|^2\le\varepsilon\). All-zero responses are therefore admissible for both \(K_\lambda\) and the flat profile, even for adaptive choices. [Exact-data lower bound #1136](https://github.com/the-omega-institute/trureturing-experiments/pull/1136)

The scalar solution on the positive axis from \(x(0)=1,\ x'(0)=0\) has \(x\ge1\) by the positive Volterra series. Its outgoing velocity is \(\lambda\int_0^1 h x\ge\lambda\), whereas zero initial relative velocity gives zero outgoing relative velocity in the flat case. The flat transfer is invariant under screen conjugation, so the lower-left block difference yields \(d(T_{K_\lambda},T_0)\ge\lambda\). By the triangle inequality for the orbit metric, the common estimate incurs error at least \(\lambda/2\) on one profile. Taking the larger of the two lower bounds yields \(\Omega(n^{-2}+\sqrt\varepsilon)\). [Jacobi propagators in plane-wave persistent observables](https://arxiv.org/abs/1912.13449)

For the rational noise fixture, smooth the symmetric tent of height 4 on \([1/4,3/4]\) by any symmetric nonnegative unit-mass smooth mollifier of support radius \(1/16\). The resulting bump stays inside \((0,1)\), keeps mass one, and has sup norm at most 4 and Lipschitz constant at most 16. At \(\lambda=1/100\) it satisfies \(M=L=1\). The replay certifies the cap and velocity bounds and checks exact readings for outside, half-support, and full-support windows using mass and symmetry.
