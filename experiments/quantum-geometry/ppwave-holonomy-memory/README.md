# Full-window rectangle holonomy and transverse plane-wave memory

Run `python3 ch39-ppwave-holonomy-memory.py` from this directory. The Python standard-library replay checks exact rational impulse transfers and a sufficient error bound for smooth profiles. It extends the fixed rectangle and oriented screen readings in [#920](https://github.com/the-omega-institute/trureturing-experiments/pull/920) and [#932](https://github.com/the-omega-institute/trureturing-experiments/pull/932). The transverse equation and impulsive velocity change are discussed in [The Memory Effect for Plane Gravitational Waves](https://arxiv.org/abs/1704.05997) and [Memory Effect for Impulsive Gravitational Waves](https://arxiv.org/abs/1709.02299).

## Fixed rectangles measure the integrated profile

Use the vacuum Brinkmann metric \(ds^2=-2\,du\,dv+dX^{\mathsf T}dX+H\,du^2\) with \(H(u,X)=X^{\mathsf T}K(u)X\), where \(K(u)\) is a real symmetric trace-free \(2\times2\) matrix. Fix the same oriented screen in the two flat regions. Here \(K\) is half the transverse Hessian of \(H\). In the null frame \(L=\partial_u+(H/2)\partial_v,\ k=\partial_v,\ E_i=\partial_{X_i}\), let \(N_iL=E_i\), \(N_iE_j=\delta_{ij}k\), and \(N_i k=0\). The Levi–Civita connection matrix in this frame is \(-\sum_i(K(u)X)_iN_i\,du\). For example, \(\nabla_{\partial_u}L=-\sum_i(K(u)X)_iE_i\) and \(\nabla_{\partial_u}E_i=-(K(u)X)_i k\). The frame derivatives along the other coordinate directions vanish.

The \(N_i\) commute and all products of three vanish. On a rectangle with fixed coordinate \(v\), let the forward \(u\)-leg have constant offset \(p\) and the returning \(u\)-leg have offset \(q\). The transverse legs have \(du=0\). The full-window holonomy is
\[
\exp\Big(\sum_i s_iN_i\Big),\qquad
s=\Big(\int_{u_0}^{u_1}K(u)\,du\Big)(p-q).
\]
The marked readings of [#932](https://github.com/the-omega-institute/trureturing-experiments/pull/932) recover the signed components of \(s\). Collecting every fixed offset pair over the same window determines precisely the integrated \(K\) in that frame. If the time legs move transversely, the integrand contains their varying separation. Subwindow rectangles can also resolve time dependence that the full-window integral discards. The replay includes a subwindow that distinguishes the reversed profiles below.

## Free probes retain the order of the pulses

Take \(u\) as affine parameter and write \(w=dX/du\). Geodesic separation from the central \(X=0\) trajectory obeys \(X''=K(u)X\). A kick of integral \(M\) maps \((X,w)\) to \((X,w+MX)\). A flat interval of length \(d\) maps it to \((X+dw,w)\). For an initially comoving pair separated by \(x\), two kicks \(A,B\) spaced by \(d\) therefore give outgoing relative velocity \((A+B+dBA)x\). Exchanging the kicks changes that velocity by \(d(BA-AB)x\).

Use \(x=(1,0)\), kicks at \(u=1,2\) and read out at \(u=5/2\). Take \(A=\operatorname{diag}(1,-1)\) and \(B=\begin{pmatrix}0&2\\2&0\end{pmatrix}\). The flat profile and the \(A,-A\) profile have zero integrated \(K\). Their outgoing velocities are \((0,0)\) and \((-1,0)\), and their outgoing separations are \((1,0)\) and \((3/2,0)\). The orders \(A,B\) and \(B,A\) each integrate to \(A+B\). Their velocities are \((1,4)\) and \((1,0)\), and their separations are \((5/2,2)\) and \((3/2,2)\). The comparisons use common initial separation, zero initial relative velocity and the same marked output frame. At the fixed kick times the profiles have different spectra, so a constant screen rotation or reflection cannot exchange them.

## Compactly supported smooth pulses preserve the collision

Replace each kick \(M\) by \(K_\ell(u)=M\phi_\ell(u)\) where \(\phi_\ell\) is a nonnegative smooth bump of integral one, centered at the kick, with support of width \(\ell\). The bumps are disjoint. Their integrated matrices, and hence all full-window rectangle data above, agree exactly within each pair of profiles for every such \(\ell\).

For a single pulse starting at \(a\), let \(Z=\sup_{[a,a+\ell]}\|X(u)\|_\infty\) and \(m=\|M\|_\infty\), the induced matrix norm. Integrating \(X''=M\phi_\ell X\) twice gives
\[
Z\le \|X(a)\|_\infty+\ell\|w(a)\|_\infty+\ell m Z .
\]
The change in position is bounded by \(D=\ell(\|w(a)\|_\infty+mZ)\), and the error in the kick prediction for the outgoing velocity is bounded by \(mD\). For \(m\le2\), \(\ell\le1/8\), and unit input in the max norm on \((X,w)\), these inequalities give \(Z\le3/2\), \(D\le4\ell\), and \(mD\le8\ell\). The pulse map therefore differs from the kick by at most \(8\ell\) in operator norm. The three remaining free intervals differ from their impulsive lengths by a total \(2\ell\). In the ordered product of five maps, each factor has norm at most \(4\). Telescoping then bounds the outgoing state error by \(4^4(2\cdot8\ell+2\ell)=4608\ell\) for unit input. At \(\ell=1/20000\) the error is at most \(144/625\) per profile. Even the smaller outgoing velocity gap of \(1\) remains positive if both profiles incur the full error allowance. The argument gives exact integrated-readout collisions with different memory for smooth vacuum sandwich waves.
