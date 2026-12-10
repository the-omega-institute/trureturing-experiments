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

Let E≥1 and consider an energy sublevel H≤E. Write M=max q, a=M−q̄≥0. The function M−q is nonnegative and has mean a. Its complex Fourier coefficients therefore have modulus at most a, since the Fourier exponential has modulus one. For each nonzero integer frequency the coefficient of q has the same modulus bound. Summing the derivative Fourier series gives \(\|q'\|_\infty\le N(N+1)a\). Consequently the one-unit neighborhood of the maximum has length at least a fixed positive multiple of \([N^2(1+a)]^{-1}\). The first energy bound then implies

\[
 M\le\log(C E N^2(1+a)).
\]

Since \(M=a+\bar q\) and \(\log(1+a)\le a/2+C_0\), this gives

\[
 a\le C[\log(eEN)+(-\bar q)_+],\qquad
 e^{\bar q}\le CE.                                              \tag{1}
\]

The second inequality is Jensen applied to the positive configuration term. Constants may be enlarged uniformly when passing between normalized average and the coordinate integral.

Use L=2N+1 equally spaced sample points \(x_j=2\pi j/L\). The weighted sample map

\[
 \mathcal S(q)_j=\sqrt{2\pi/L}\,q(x_j)
\]

is an isometry from the degree-N real trigonometric space with its coordinate L² pairing onto Euclidean \(\mathbb R^L\). Indeed q² has degree at most 2N<L, so its discrete average equals the circle average. The nonconstant coefficient space maps to the zero-sum hyperplane. Constant means give parallel affine hyperplanes.

At the grid points, \(q(x_j)-\bar q\le a\) and their sum is zero by Fourier quadrature. Thus the total absolute deviation is at most 2La, and the weighted sample nonconstant vector lies in a zero-sum section of an L1 ball of radius \(r=2\sqrt{2\pi L}a\).

An affine hyperplane section of an L1 ball of radius r in \(\mathbb R^L\) has d-dimensional volume at most \(\sqrt L(2r)^d/d!\). To see this, delete the last coordinate. The remaining vector lies in the d-dimensional L1 ball with volume \((2r)^d/d!\). The omitted coordinate is given by the sum constraint and the graph has constant Jacobian \(\sqrt L\). Using \(d!\ge(d/e)^d\) and \(d=2N\), the configuration volume is bounded by

\[
 \operatorname{vol}_d\{q: \exists P,\ H(q,P)\le E\}
 \le\left[\frac{C(\log(eEN)+(-\bar q)_+)}{\sqrt N}\right]^d.    \tag{2}
\]

Here (1) gives a common radius bound for the entire projection onto the q coordinates.

## Conditional momentum volume

Fix any such q. The corresponding momentum sublevel may be empty. If nonempty, consider any two admissible momenta P₁,P₂ with the same prescribed mean. The difference \(\Delta P=P_1-P_2\) has zero mean, so it vanishes somewhere on the circle. For their retained shape difference \(\Delta u=\Delta P/R\), the total-variation bound on the two energies gives

\[
 \operatorname{TV}(\Delta u)\le
 \operatorname{TV}(u_1-2q/3)+\operatorname{TV}(u_2-2q/3)
 \le 2c^{-1}E .
\]

Because \(\Delta u\) is zero somewhere, this controls every pointwise difference. Hence

\[
                  |P_1(x)-P_2(x)|\le CE e^{q(x)}.               \tag{3}
\]

This conditional argument uses neither a sign of the individual momenta nor their magnitude. It uses only the fixed common mean and the positive trace profile.

Apply the same isometric grid coordinates to P. By (3) its possible jth weighted sample lies in an interval of length at most \(CE e^{q(x_j)}/\sqrt L\). Delete the coordinate j₀ at which the sampled q is largest. The conditional volume in the affine mean-P hyperplane is at most the product of the remaining lengths times the Jacobian \(\sqrt L\). The sum of the sampled q is \(L\bar q\) and \(q(x_{j_0})\ge\bar q\). Therefore

\[
 \operatorname{vol}_d\{P:H(q,P)\le E\}
 \le\sqrt L\left[\frac{CE}{\sqrt L}\right]^d
          \exp\left(\sum_{j\ne j_0}q(x_j)\right)
 \le\left[\frac{CEe^{\bar q}}{\sqrt N}\right]^d .            \tag{4}
\]

The last constant absorbs \(\sqrt L\) uniformly in N.

All sublevels are closed, the projections are Lebesgue measurable (or the bound can be applied directly to the explicitly enclosing configuration ball), and Tonelli integrates the conditional volume (4). Combining (2) and (4), note from (1) that

\[
 e^{\bar q}[\log(eEN)+(-\bar q)_+]
 \le CE\log(eEN)+1/e.
\]

It follows that the joint nonlinear sublevel has phase volume

\[
 \operatorname{vol}_{2d}\{H\le E\}
 \le\left[\frac{C E^2\log(eEN)}{N}\right]^d.                  \tag{5}
\]

This estimate is independent of both prescribed means. The role of conditional volume matters here. A momentum estimate that only bounded the absolute momentum instead of its differences would require an extra sign or mean condition.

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
 \left[\frac{C E^2\log(eEN)}{\hbar N}\right]^d
       +\frac{1}{1+E}.                                      \tag{6}
\]

For large N choose \(E_N=\epsilon\sqrt{N/\log N}\) with ε>0 sufficiently small depending on the fixed reference parameters and ℏ. Then the first term of (6) is at most \(2^{-d}\) for all sufficiently large N. The reciprocal quantum Hamiltonian \(K_N=B_N^{-1}-1\) is defined by spectral calculus because the symbol is strictly positive and the covariant resolution gives zero kernel. Its spectrum has lower bound

\[
                 c_\hbar\sqrt{N/\log N}-1                      \tag{7}
\]

with \(c_\hbar>0\) independent of both prescribed means and of the coherent seed.

Equations (6) and (7) resolve the coherent metric question for the prescribed-mean sector even if different-cutoff representations have no common infinite Fock embedding. For the full dynamic mean pair, use any family of normalized covariant measurements with tight mean-mode readings on each fixed input vector in a consistent Hilbert-space embedding. On a box of side 2M in the two mean coefficients, integration of the uniform conditional phase volume (5) multiplies the estimate in (6) by at most a fixed constant (C M^2/hbar), accounting for the extra canonical resolution cell. The complement of the box has probability tending uniformly to zero as M increases, by tightness. For fixed M, take N to infinity with (E=E_N), then let M increase. This proves strong convergence of (B_N) to zero, since (0le B_Nle1). It also gives strong escape of bounded-energy spectral projections. Tightness holds for the fixed oscillator mean-mode measurement in a standard Fock embedding, including arbitrary input entanglement with the nonconstant modes.

These conclusions use fixed normalization of the actual classical energy and fixed positive ℏ. A nontrivial continuum limit of the full model would require an additional change of construction.

## Replay

The companion checks the pinned exact energy, the elementary frequency and sample isometry formulas, the configuration deviation and conditional momentum sample estimates for explicit fields, and finite values of the final cell-volume bound.

~~~sh
python3 -B ch39-radiation-coherent-cell-volume-obstruction.py
~~~
