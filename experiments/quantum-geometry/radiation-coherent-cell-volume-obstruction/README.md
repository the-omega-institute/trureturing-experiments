# Phase volume and reciprocal cutoff escape independently of the coherent polarization

For the exact homogeneous material-area model, the volume of a classical sublevel of finite energy becomes small compared with the canonical coherent resolution measure as the longitudinal cutoff grows. The resulting spectral bound holds for every normalized covariant coherent-state seed, including cutoff-dependent squeezed seeds and symplectic mixing of the retained nonconstant modes. It is uniform in both prescribed constant modes.

## The exact energy and coefficient chart

Use the common finite Fourier space of all real sine and cosine modes up to degree N≥1. There are d=2N nonconstant canonical pairs. Prescribe arbitrary constant means \(\bar q,\bar P\), with no sign condition, and hold the positive rest coefficient and reference geometry fixed as the cutoff changes. The logarithmic canonical chart has \(R=R_*e^q\), \(u=P/R\), and the energy H satisfies

\[
 H\ge c\int e^q\,dx,\qquad H\ge c\int e^{u-q}\,dx,
 \qquad H\ge c\operatorname{TV}(u-2q/3)
\]

for a positive constant c independent of the cutoff and prescribed means. The estimates follow from the positive configuration, rest and orthonormal momentum terms in the exact matter energy. [Exact reciprocal energy](https://github.com/the-omega-institute/trureturing-experiments/blob/6a9350b4a37145fc26ba1f180a3faa0146b39dca/experiments/quantum-geometry/radiation-areal-reciprocal-quantization/README.md)

The constant trace mean may therefore be a function of the cutoff. All coordinates and volumes below refer to the actual fields in the energy, with the nonconstant real modes normalized in the pairing \(L^2([0,2\pi],dx)\).

## Configuration sublevel volume

Let \(E\ge1\) and use \(L=2N+1\) equally spaced sample points \(x_j=2\pi j/L\). The weighted sample map

\[
 \mathcal S(q)_j=\sqrt{2\pi/L}\,q(x_j)
\]

is an isometry from the real trigonometric space of degree N in the coordinate L² pairing onto Euclidean \(\mathbb R^L\). Indeed q² has degree at most \(2N<L\), so its discrete average equals the circle average. The nonconstant coefficient space maps to the zero-sum hyperplane. Constant means give parallel affine hyperplanes.

The energy sublevel S={H≤E} is invariant under common spatial translations of q and P, which are orthogonal transformations of each coefficient space and preserve Liouville volume. The average over spatial translation θ of \(L^{-1}\sum_j e^{q(x_j+\theta)}\) equals the circle average of \(e^q\), at most CE by the configuration bound. At least half of translations therefore satisfy \(L^{-1}\sum_j e^{q(x_j+\theta)}\le 2CE\). Integrating the corresponding indicator over S and θ and using translation invariance, Tonelli gives \(\operatorname{vol}(S)\le 2\operatorname{vol}(S_{\rm grid})\), where \(S_{\rm grid}\) imposes the latter grid bound at θ=0. The inequality is valid for extended volumes.

On this grid write \(f_j=q(x_j)-\bar q\), so \(\sum_j f_j=0\). The elementary bound \(t_+\le\log(1+e^t)\) and concavity of the logarithm give

\[
 \sum_j|f_j|=2\sum_j(f_j)_+
 \le 2L\log(1+2CEe^{-\bar q}).
\]

The weighted sample vector of nonconstant coefficients thus lies in a zero-sum section of an L1 ball of radius \(r=2\sqrt{2\pi L}\log(1+2CEe^{-\bar q})\).

An affine hyperplane section of an L1 ball of radius r in \(\mathbb R^L\) has d-dimensional volume at most \(\sqrt L(2r)^d/d!\). Delete one coordinate. The remaining vector lies in the d-dimensional L1 ball of volume \((2r)^d/d!\), and the omitted coordinate satisfies the sum constraint with graph Jacobian \(\sqrt L\). Using \(d!\ge(d/e)^d\) and d=2N, the configuration volume of the grid-restricted projection is at most

\[
 \left[\frac{C\log(1+CEe^{-\bar q})}{\sqrt N}\right]^d.       \tag{1}
\]

## Conditional momentum volume

Fix any q in that projection. If the momentum sublevel is nonempty, fix one admissible P_* with the prescribed mean. For another admissible P, write \(p_j=P(x_j)-P_*(x_j)\), \(R_j=R_*e^{q(x_j)}\), and \(v_j=p_j/R_j\). Their continuous shape difference has total variation at most \(2E/c\), by subtracting the two quantities \(u-2q/3\) in the positive momentum bound. The grid samples obey

\[
 \sum_j p_j=0,\qquad
 \sum_{j=0}^{L-2}|v_{j+1}-v_j|\le 2E/c.                    \tag{2}
\]

Write y_j=v_{j+1}-v_j for j=0,...,L-2. The map from y to p on the zero-sum hyperplane is linear and invertible. From \(v_j=v_0+\sum_{k<j}y_k\), the weighted sum constraint \(\sum_jR_jv_j=0\) gives

\[
 v_0=-\sum_{k=0}^{L-2}y_k\frac{\sum_{j>k}R_j}{\sum_jR_j}.
\]

In the Jacobian from y to the vector \((v_0,\ldots,v_{L-2})\), subtract successive rows to recover \(y_0,\ldots,y_{L-3}\). The remaining coefficient of \(y_{L-2}\) in \(v_0\) is \(-R_{L-1}/\sum_jR_j\). Multiplying by the diagonal conversion from v to p gives the absolute determinant of the forward map after deleting the last p coordinate,

\[
              \frac{\prod_{j=0}^{L-1}R_j}{\sum_{j=0}^{L-1}R_j}.
\]

The full weighted sample volume has the additional Jacobian \(\sqrt L(2\pi/L)^{d/2}\), by the isometric sampling and hyperplane graph. The L1 ball for y in (2) has volume \((4E/c)^d/d!\). Since the samples have geometric mean \(R_*e^{\bar q}\), the arithmetic-geometric mean inequality implies \(\prod_jR_j/\sum_jR_j\le (R_*e^{\bar q})^d/L\). Therefore the conditional momentum volume in the nonconstant coefficients is at most

\[
                \left[\frac{CEe^{\bar q}}{N^{3/2}}\right]^d.   \tag{3}
\]

The estimate holds for every prescribed momentum mean. It controls the volume using differences of admissible fields of the same mean.

Integrate (3) over the enclosing configuration ball of (1), use \(x\log(1+b/x)\le b\) for x>0, b≥0, and include the translation factor two. This proves

\[
 \operatorname{vol}_{2d}\{H\le E\}
     \le 2\left[\frac{CE^2}{N^2}\right]^d.                  \tag{4}
\]

All sublevels are closed and the explicit enclosing ball suffices for the Tonelli estimate. The bound is uniform in both prescribed means.

## From Liouville volume to operator spectrum

On the coefficient phase space let φ_N be any normalized vector in the d-mode Schrödinger representation at Planck parameter ℏ>0, and let D_N(z) be Weyl displacement. The resolution of identity for the rank-one covariant measurement is

\[
 \int |D_N(z)\varphi_N\rangle\langle D_N(z)\varphi_N|
                       \frac{dz}{(2\pi\hbar)^d}=1.
\]

It follows, for normalized input ψ, that every nonnegative symbol b≤1 has a positive bounded quantization B whose expectation is its integral against \(|\langle\psi,D_N(z)\varphi_N\rangle|^2 dz/(2\pi\hbar)^d\). The squared overlap is at most one by Cauchy–Schwarz. In particular, the probability of the sublevel H≤E is bounded by its phase volume divided by \((2\pi\hbar)^d\). This holds with arbitrary N-dependent normalized seeds, whether Gaussian or otherwise. A normalized mixed seed is covered by averaging its spectral decomposition.

For \(b_N=(1+H)^{-1}\) the complementary region has \(b_N\le1/(1+E)\). Therefore

\[
 \|B_N\|\le
 2\left[\frac{C E^2}{\hbar N^2}\right]^d
       +\frac{1}{1+E}.                                      \tag{5}
\]

For large N choose \(E_N=\epsilon N\) with ε>0 sufficiently small depending on the fixed reference parameters and ℏ. Then the first term of (5) is at most \(2^{-d}\) for all sufficiently large N. The reciprocal quantum Hamiltonian \(K_N=B_N^{-1}-1\) is defined by spectral calculus because the symbol is strictly positive and the covariant resolution gives zero kernel. Its spectrum has lower bound

\[
                 c_\hbar N-1                      \tag{6}
\]

with \(c_\hbar>0\) independent of both prescribed means and of the coherent seed.

Equations (5) and (6) resolve the coherent metric question for the prescribed-mean sector even if different-cutoff representations have no common infinite Fock embedding. For the full dynamic mean pair, use any family of normalized covariant measurements with tight mean-mode readings on each fixed input vector in a consistent Hilbert-space embedding. On a box of side 2M in the two mean coefficients, integration of the uniform conditional phase volume (4) multiplies the estimate in (5) by at most a fixed constant \(CM^2/\hbar\), accounting for the extra canonical resolution cell. The complement of the box has probability tending uniformly to zero as M increases, by tightness. For fixed M, take N to infinity with \(E=E_N\), then let M increase. This proves strong convergence of \(B_N\) to zero, since \(0\le B_N\le1\). It also gives strong escape of bounded-energy spectral projections. Tightness holds for the fixed oscillator mean-mode measurement in a standard Fock embedding, including arbitrary input entanglement with the nonconstant modes.

These conclusions use fixed normalization of the actual classical energy and fixed positive ℏ. A nontrivial continuum limit of the full model would require an additional change of construction.

## Replay

The companion checks the pinned exact energy, the elementary frequency and sample isometry formulas, the translated grid bound, conditional momentum sample determinant and variation estimates for explicit fields, and finite values of the final cell-volume bound.

~~~sh
python3 -B ch39-radiation-coherent-cell-volume-obstruction.py
~~~
