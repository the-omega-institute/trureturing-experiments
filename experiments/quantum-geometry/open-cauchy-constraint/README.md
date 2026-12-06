# The gravitational Cauchy constraint on the open centered lattice

A supplied conserved stress of finite spatial support on each time slice always has a spatially decaying linearized metric on the open centered lattice. It has a spatially square-summable solution at every time exactly when its total energy vanishes in every spatial and temporal parity sector. A nonzero sector energy forces a Coulomb-scale tail in the metric, in any gauge. [Research issue #1346](https://github.com/the-omega-institute/trureturing-experiments/issues/1346) · [Centered retarded equation](../retarded-spin2-source/README.md)

## Four initial slices

Take spatial sites in \(a_1\mathbb Z\times a_2\mathbb Z\times a_3\mathbb Z\), time step \(\tau>0\), and symmetric \(T\) supplied at every integer time. Assume \(D^\mu T_{\mu\nu}=0\) for \(\eta=\operatorname{diag}(-1,1,1,1)\) and the commuting centered differences. For the trace-reversed perturbation \(H\), set \(C_\nu=D^\mu H_{\mu\nu}\). The equation is
\[
 E(H)_{\mu\nu}=-\Box H_{\mu\nu}+D_\mu C_\nu+D_\nu C_\mu-\eta_{\mu\nu}D^\rho C_\rho=T_{\mu\nu}.
\]
Write \(L=-\sum_iD_i^2\). On each spatial parity coset, \(L\) is the positive nearest-neighbor Laplacian with steps \(2a_i\). Denote by \(L^{-1} f\) the unique spatially decaying solution to \(L u=f\) for a compactly supported input. Its coarse Fourier symbol is \(\sum_i a_i^{-2}\sin^2(k_i/2)\), with positive definite quadratic part at zero. Its inverse is integrable in three dimensions and defines \(u\) by Fourier inversion. Uniqueness follows from the box maximum principle. The Green kernel has a smooth continuum term homogeneous of degree \(-1\) and error \(O(|x|^{-3})\), by the one-term expansion for a monatomic lattice with positive definite quadratic part. Consequently \(L^{-1}f=O(|x|^{-1})\), its centered first differences are \(O(|x|^{-2})\), and on a coset with zero source sum its potential is \(O(|x|^{-2})\). For the last bound, subtract the common continuum term before convolving against the finite source. [Martinsson and Rodin, Section 2](https://doi.org/10.1098/rspa.2002.0985)

For a compact vector field \(q\), let
\[
 \mathcal S(q)_{ij}=-D_i L^{-1}q_j-D_j L^{-1}q_i
                   +\delta_{ij}\sum_\ell D_\ell L^{-1}q_\ell .
\]
Commuting differences gives \(\sum_iD_i\mathcal S(q)_{ij}=q_j\). This symmetric spatial tensor is \(O(|x|^{-2})\) for arbitrary such \(q\).

Put \(P_1=L^{-1}T_{00}(1)\) and \(P_2=L^{-1}T_{00}(2)\). Prescribe \(H_{00}\) on slices \(0,1,2,3\) by \((P_2,P_1,P_2,P_1)\) and \(H_{0i}=0\) on all four. Set \(H_{ij}=0\) on slices \(1,2\), and set
\[
 H_{ij}(0)=\mathcal S(-2\tau T_{0\cdot}(1))_{ij},\qquad
 H_{ij}(3)=\mathcal S(2\tau T_{0\cdot}(2))_{ij}.
\]
Here \(T_{0\cdot}\) is the vector of the three mixed components. Solve \(-\Box H=T\) forward and backward with the recurrence
\[
 H(n+2)=(2-4\tau^2 L)H(n)-H(n-2)+4\tau^2 T(n).
\]
At the two newly exposed slices it gives
\[
 H_{00}(-1)=P_1,\quad H_{00}(4)=P_2,\qquad
 H_{0i}(-1)=4\tau^2 T_{0i}(1),\quad H_{0i}(4)=4\tau^2 T_{0i}(2).
\]
Thus \(C_0=-D_0H_{00}+\sum_iD_iH_{i0}\) vanishes on slices \(0,1,2,3\). The two outer values of \(D_0H_{0i}\) on these slices are \(-2\tau T_{0i}(1)\) and \(2\tau T_{0i}(2)\) and are canceled in \(C_i\) by the prescribed spatial divergences. The inner values vanish along with the inner spatial tensors. Conservation gives \(-\Box C=0\), so the four zero slices propagate to all integer times. The resulting \(H\) satisfies the full equation and decays in space at each fixed time.

More precisely, \(H_{00}(n)\) equals \(P_1\) on odd times or \(P_2\) on even times plus a compactly supported correction, because \(LP_j\) is compactly supported. Every \(H_{0i}(n)\) is compactly supported and every \(H_{ij}(n)\) is \(O(|x|^{-2})\). These properties follow from the same finite-shift recurrence for each fixed \(n\). The construction concerns existence at each integer time.

## Sharp spatial decay forced by a parity charge

Summing \(D^\mu T_{\mu0}=0\) over a spatial parity coset shows that its energy sum is constant separately along each time parity. The two shifts in each \(D_i\) sum over the same neighboring coset. If all sector energies vanish, both \(P_j\) decay as \(O(|x|^{-2})\), and the solution just constructed has all components in \(\ell^2\) at every time.

In any gauge, the \(00\) equation reduces by cancellation to
\[
 T_{00}=L H_{00}+\sum_{i,j}D_iD_j H_{ij}.
\]
Suppose one spatial coset has nonzero total energy at time \(n\). The eight parity characters \(\chi(x)=(-1)^{\sum_i s_i x_i/a_i}\), \(s_i\in\{0,1\}\), span the functions of spatial parity, so one of them has \(Q=\sum_x\chi(x)T_{00}(n,x)\ne0\). Test the displayed equation against \(\chi(x)\varphi(x/R)\), where \(\varphi\) is smooth, equal to one on the unit ball and zero outside the ball of radius two. For large \(R\) the test covers the support of \(T_{00}\). The second spatial differences of the test are \(O(R^{-2})\) and supported in an annulus \(A_R\) of volume \(O(R^3)\) with radii comparable to \(R\). In each centered difference the forward and backward shifts of \(\chi\) have the same sign, so they merely multiply the difference of the cutoff. Discrete summation by parts and Cauchy–Schwarz give
\[
 |Q|\le K R^{-1/2}\left(\sum_{x\in A_R}\sum_{\mu,\nu}|H_{\mu\nu}(n,x)|^2\right)^{1/2}
\]
with \(K\) independent of \(R\). This rules out spatial \(\ell^2\) at that time. It also rules out finite critical weighted square sum \(\sum_{x,\mu,\nu}(1+|x|^2)^{-1/2}|H_{\mu\nu}(n,x)|^2\) and uniform \(o(|x|^{-1})\) decay of all components. The constructed solution has the matching \(O(|x|^{-1})\) decay. Trace reversal is an invertible pointwise linear map, so the same membership and decay statements apply to the metric perturbation.

A free centered scalar with spatially finitely supported initial data yields a source of finite spatial support on each slice. The construction therefore gives an all-time linear response to its full point-split stress, including nonzero energy in a parity sector. The source evolves by the supplied free wave equation. Joint evolution with nonlinear backreaction remains open.

## Exact replay

The replay works with \(K=L H\), which is compactly supported on every slice of the constructed solution. Commutation gives \(C(K)=L C(H)\) and \(E(K)=L E(H)\). The spatially decaying inverse of \(L\) makes an exact check in these variables a check of the original equations. At \(	au=1/2\) and unit spatial steps, the fixture adds a compact time-dependent stress of the form \((D_\mu D_\nu-\eta_{\mu\nu}\Box)F\) to static unit energy concentrated on one spatial coset. It has nonzero mixed components and a nonzero conserved parity charge. Every evaluation uses rational arithmetic on the open lattice.

~~~sh
python3 experiments/quantum-geometry/open-cauchy-constraint/ch39-open-cauchy-constraint.py
~~~
