# Two-clock obstruction for the marked mixed Wick density

On the axially projected marked gravitating reference, two separated clock windows give distinct, equally calibrated strain readouts. Each window separately admits the equal-weight Wick sum with the static vorticity. In a common positive quasifree state, the sum of the variances of the two integrated mixed densities has an exact minimum that grows as the fifth power of the Fourier cutoff. The cause is the nonzero strain bracket between the windows even after calibration to the same strain–vorticity bracket. [Fixed-clock mixed density](https://github.com/the-omega-institute/trureturing-experiments/tree/1e968ce9e000e503e11c7b799df2c74a1e417f79/experiments/quantum-geometry/mixed-wick-density) · [Research issue #1894](https://github.com/the-omega-institute/trureturing-experiments/issues/1894)

## The variance cost of two calibrated strains

Take self-adjoint linear variables \(A_1,A_2,V\) with \([A_j,V]=-ic\), \(c>0\), and \([A_1,A_2]=id\). In a single canonical plane this means \(A_2=A_1-(d/c)V\). Put \(\eta=-d/c\), \(k=\eta/2\) and \(A'=(A_1+A_2)/2\). Write \(x,y,z\) for the centered covariances \(\operatorname{Var} A',\operatorname{Var}V,\operatorname{Cov}_{\rm sym}(A',V)\), respectively. The pair obeys \(xy-z^2\ge c^2/4\), since its commutator has magnitude \(c\).

For a centered Gaussian with real pair covariance \(\Gamma\), the variance of \(A_j^2+V^2\) is \(2\|\Gamma\|_{\rm F}^2-c^2\). This follows by Wick contraction of the Hermitian two-point matrix whose imaginary off-diagonal entry has magnitude \(c/2\). A nonzero mean adds the nonnegative term \(4 m^\mathsf{T}\Gamma m\). For \(A_\pm=A'\pm kV\), the two pair matrices have diagonal entries \(x\pm 2kz+k^2y,\ y\) and off-diagonal entry \(z\pm ky\). Substituting gives
\[
\begin{aligned}
 &2\|\Gamma_+\|_{\rm F}^2+2\|\Gamma_-\|_{\rm F}^2-2c^2-d^2\\
 &\qquad=4\bigl(x-(1+k^2)y\bigr)^2
 +8(1+2k^2)(xy-z^2-c^2/4)+16(1+2k^2)z^2.
\end{aligned}
\]
The minimum \(d^2\) is attained at zero mean with \(z=0\), \(y=c/(2\sqrt{1+k^2})\), and \(x=(1+k^2)y\). This is a pure Gaussian on the canonical plane.

The bound also holds if \(W=A_2-A_1+(d/c)V\) is an extra linear variable that commutes with the displayed triple. In each centered quasifree covariance, subtract the linear regressions against \(W\) from \(A_1,V\) when \(\operatorname{Var}W>0\). The regressed pair still has the same CCR, and its symmetric and antisymmetric cross-covariances with \(W\) are zero. Wick moments factor with the classical Gaussian in \(W\). Given \(W\), both original squared sums have the regressed pair as their covariance, with at most shifts of their means. The mean terms and the variance of the conditional means are nonnegative. The zero-variance case follows directly from Cauchy–Schwarz. Thus \(d^2\) is a lower bound even with this commuting remainder.

For several mutually commuting triples, the centered Wick part of either integrated variance is the sum of the centered individual-mode variances and nonnegative intermode squares. The full mean term is a nonnegative quadratic form. Consequently the joint lower bound is \(\sum_j d_j^2\) for an arbitrary positive quasifree state of the mode system. In the absence of the commuting remainders, independent centered minimizers realize the bound. Subtracting a scalar from either quadratic sum leaves the variance unchanged.

## Exact shear on the gravitating reference

Use the same expanding homogeneous aligned Einstein–æther–mediator torus, with positive density, \(c_{13}=0\), \(X=0\) for the background mediator, and the degree-one marked comoving fluid. Write \(m=M_P^2\), \(v=\sqrt{\det\bar\gamma}\), \(\mathfrak h=\rho'(\bar n)>0\) for the background specific enthalpy, and \(D_0=v\bar n\). Let \(n\) now denote a positive integer wave number. Follow \(k=n\,dx^1\) and the polarization in the second coordinate. The proper half-turn of axes two and three, with the matching target transformation, isolates the vector block. On a nonzero mode fix its spatial gauge by \(\delta\gamma_{12}=\delta\gamma_{13}=0\). Consider a real normalized sine or cosine amplitude \(q=\delta Z^2\), with conjugate momentum \(p=\delta\Pi_2\) and shift \(B=\delta N^2\).

The fluid term relevant to the shift and \(q\) is \(D_0\mathfrak h\bar\gamma_{22}(\dot q-B)^2/2\). The shift part of the Einstein kinetic term is \(mv\bar\gamma^{11}\bar\gamma_{22}n^2 B^2/4\), from the squared transverse symmetric derivative. There is no cross term with the diagonal background extrinsic curvature. In the æther sector \(c_{13}=0\) removes the shear term, the first-order acceleration and twist in covariant spatial tilt variables are independent of transverse shift, and the shift divergence vanishes. For the expansion, the potential second-order shift term from \(\partial_i(v\Gamma B^i)\) vanishes because \(v\) is unperturbed in this block and the tilt Lorentz factor \(\Gamma\) has vanishing first variation. The mediator has zero background, so its quadratic terms use the background projectors and derivatives, and its acceleration coupling uses the shift-independent linear acceleration. The shift variation therefore gives
\[
 p=D_0\mathfrak h\bar\gamma_{22}(\dot q-B),\qquad
 p=\frac{mv\bar\gamma^{11}\bar\gamma_{22}n^2}{2}B,\qquad
 \dot p=0 .
\]
In particular the wave variables drop out of the shear. Define
\[
 S_0=(D_0\mathfrak h\bar\gamma_{22})^{-1},\qquad
 S_1=2/(mv\bar\gamma^{11}\bar\gamma_{22}).
\]
Then \(\dot q=(S_0+S_1/n^2)p\). [Full marked linear reduction](https://github.com/the-omega-institute/trureturing-experiments/tree/7c568d0885a6857bc942c826c4b3f68965918439/experiments/quantum-geometry/marked-horizontal-state) · [Intrinsic strain and vorticity](https://github.com/the-omega-institute/trureturing-experiments/tree/28a4ae8d03f9c4996f9ec965cdb4b3d04a2c314e/experiments/quantum-geometry/gravitating-vorticity)

## Calibrating and comparing the clocks

Let \(H_i(t)\,dt\) be two smooth nonnegative clock densities pulled back to proper time. Divide each strain by \(B_i=\int H_i\bar\gamma^{11}\,dt>0\), so the new window is \(\mu_i(t)=H_i(t)\bar\gamma^{11}(t)/B_i\). In the real material tests the cosine displacement yields sine strain \(-n\int\mu_i q\,dt\) and vorticity \(np/D_0\). The sine displacement gives the opposite signs for cosine strain and vorticity. Each phase has the same calibrated bracket \(\{A_i,V\}=-n^2/D_0\).

Solving the shear shows that the two strains are in the same linear canonical plane, and their cross-strain bracket is \(d_n=C n^2+K\) on both phases, where
\[
 C=\int\mu_1(t)\mu_2(t')\!\int_t^{t'}S_0(u)\,du\,dt\,dt',
 \qquad
 K=\int\mu_1(t)\mu_2(t')\!\int_t^{t'}S_1(u)\,du\,dt\,dt'.
\]
Ordered windows separated by a positive proper-time gap give \(C,K>0\) in the stated bracket convention. This is the difference in the accumulated material shear across the two windows, including the finite spatial-mode contribution of the gravitational shift.

For cutoff \(N\), keep both real phases. In units \(\hbar=1\), the exact minimum of the sum of the two integrated mixed Wick variances is
\[
 2\sum_{n=1}^{N}(C n^2+K)^2.
\]
The two independent real-mode minimizers have covariances of polynomial growth, since \(c=n^2/D_0\) and \(d_n/c\) is bounded. Their Gaussian extends to the full marked linear algebra by its modewise symplectic complement, as in the one-clock construction. If \(C\ne0\), the minimum is asymptotic to \(2C^2N^5/5\). If \(C=0\) and \(K\ne0\), it is exactly \(2K^2N\). If both vanish the calibrated strains coincide on this ray, and the one-clock Gaussian serves both. Thus in a common positive quasifree state, the two integrated cutoffs converge on the cyclic vector after scalar subtractions only if both clock moments agree. The question for the full interacting spacetime observables and for states beyond the quasifree class remains open.

## Replay

The standard-library replay verifies the positive sum-of-squares identity at rational covariances, the sharp equality fixture, the two frequency-growth regimes, and the calibration for separated and overlapping idealized clock averages. The analytic shift equation above establishes the physical coefficients.

~~~sh
python3 -B ch39-two-clock-wick.py
~~~
