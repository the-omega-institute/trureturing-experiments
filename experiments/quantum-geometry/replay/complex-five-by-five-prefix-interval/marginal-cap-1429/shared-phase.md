# Hermitian dilation for the two marginal traces

The [physical marginal comparison](README.md) at trial \(1429/100\) uses two estimates on squared norms. The Hermitian dilation retains more information from their common complex phase. For the same closed box, the directed gap exceeds \(13/1000\) at \(h=1/125\). At \(h=7/500\), a finer cover gives a gap above \(44/100000\) using the scalar Haar bound alone for the lower trace comparison.

## Phase bound

Keep the pencil and the matching singular frames of the [physical marginal comparison](README.md). Write \(D=P(w)=\operatorname{diag}(d_j)\), \(x_j=d_j^2\), and let \(A_\alpha=P(v_\alpha)\) for the four orthonormal transverse directions. For a squared radius \(h>0\), set \(k=\sqrt{1+h}\). On two copies of the singular frame define
\[
K=\begin{pmatrix}kI&-D\\-D&kI\end{pmatrix},
\qquad
S_\alpha(\zeta)=\begin{pmatrix}0&\zeta A_\alpha\\\bar\zeta A_\alpha^*&0\end{pmatrix}
\]
for \(|\zeta|=1\). The norm cap at \(w\pm\sqrt h\,\zeta v_\alpha\) gives \(K\mp\sqrt h\,S_\alpha(\zeta)\succeq0\). The eigenvalues of \(K\) are \(k\pm d_j>0\).

For \(g_i=(e_i,e_i)/\sqrt2\), evaluate the two positive forms at \(g_i\pm\sqrt h\,y\) respectively. Their average is
\[
k-d_i+h\big(y^*Ky-2\Re(y^*S_\alpha(\zeta)g_i)\big).
\]
Take \(y=K^{-1}S_\alpha(\zeta)g_i\), and multiply the result by \((k+d_i)/h\). The inverse on the copies of coordinate \(j\) has diagonal \(k/(k^2-x_j)\) and off-diagonal \(d_j/(k^2-x_j)\). Therefore, with \(A=A_\alpha\),
\[
\sum_j\left[
\frac{k(k+d_i)}{2(k^2-x_j)}(|A_{ji}|^2+|A_{ij}|^2)
+\frac{(k+d_i)d_j}{k^2-x_j}\Re(\zeta^2 A_{ji}A_{ij})\right]
\le 1+\frac{1-x_i}{h}.
\]
The complex second-harmonic term also follows by specializing the [frozen Lean phase-square theorem](https://github.com/the-omega-institute/trureturing/blob/86a2a5ae07bb250466e3899af33b0207e931c6cb/D5/S3/Quantum/BlockNorm/OptimizedPhaseSquare.lean#L121) to this dilation. All denominators stay positive on ties and saturated singular squares.

Sum both leading indices and all four directions with the same unit phase. Choosing \(\zeta\) to maximize the resulting real second harmonic gives
\[
\sum_{i\le2,j}\widetilde c_{ij}(b_{ij}+b_{ji})+|C|\le H,\qquad
\widetilde c_{ij}=\frac{k(k+d_i)}{2(k^2-x_j)},\qquad H=8+4(2-q)/h,
\]
where \(C=\sum_{i\le2,j,\alpha}(k+d_i)d_j(A_\alpha)_{ji}(A_\alpha)_{ij}/(k^2-x_j)\).
The new coefficient exceeds the earlier \(c_{ij}=(1+h+x_i)/(2(1+h-x_j))\) by \(d_i(k-d_i)/(2(k^2-x_j))\). The diagonal leading coefficients \(2\widetilde c_{ii}=k/(k-d_i)\) and the pair coefficient \(\widetilde c_{12}+\widetilde c_{21}\) are at least one.

## Closed cells

The closed box has \(y\in[59/200,61/200]\), \(z\in[11/200,13/200]\), \(x_2\ge r=9999/10000\), and \(x_4,x_5\in[3/25,137/1000]\). Use the directed tail endpoints \(\ell_j,u_j\) from the base certificate. Let \(k_-\le\sqrt{1+h}\) and \(d_-\le\sqrt r\) be the directed lower radicals from the replay. Set \(N=\max(1+h+r,1+h+k_-d_-)\). The pair masses \(n_{12},N_3,N_4,N_5\) have respective coefficients bounded below by \(N/(1+h-r)\) and \(N/(2(1+h-\ell_j))\). Their caps are \(4(1-r)\) and \(2K(r,\ell_j)\), with \(K(a,b)\) the rectangle cap in the base proof. Dropping the nonnegative diagonal and harmonic terms leaves one budget \(H_h=8(1+(1-r)/h)\) for these four masses.

For a nonnegative objective coefficient \(g_j\), a positive cost \(c_j\), and a mass cap \(U_j\), the maximum under this budget is bounded above by
\[
\min_{p\in\{0,g_j/c_j\}}\left(pH_h+\sum_j(g_j-pc_j)_+U_j\right),
\]
since each \(p\ge0\) gives an upper bound and the displayed ratios are all the breakpoints. For the upper marginal trace use the objective \((1,1/2,1/2,1/2)\) and add two for the leading diagonal total. For the exterior derivative floor use the objective \((\omega-w_{12},\omega-w_3,\omega-w_4,\omega-w_5)\) to bound the savings in the base derivative calculation. The fine cover at \(h=7/500\) uses zero derivative floor in the final lower marginal comparison.

The replay also checks a capped pencil whose two separately optimized squared defects have opposite second harmonics. Take \(D=\operatorname{diag}(1/2,3/8,1/4,1/4,1/4)\) and \(A=(E_{31}+E_{41}+E_{13}-E_{14}+E_{53}+E_{45})/4\). The pencil \(P(v)=v_1D+v_2 A\) is capped by \(\|D\|_{\rm op}^2+\|A\|_F^2=5/8<1\). The exact harmonics at \(h=1/125\) are \(125/28561672\) and its negative. A common-phase optimization has their sum as its harmonic, which vanishes in this control.

## Replay

Run from this directory with assertions enabled.

    python3 -IBS replay.py --dilation

The comparison at the original radius checks 2,752 cells, including the ordered tie faces. The second comparison checks all 38,656 cells of the finer cover. It repeats the final comparisons with directed square roots and by squaring after verifying that the deficit has positive sign.
