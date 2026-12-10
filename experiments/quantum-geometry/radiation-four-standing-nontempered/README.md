# Exponential growth prevents tempered Weyl quantization of the exact planar radiation energy

The periodic negative viscosity trace gives an exact reduced conformal Hamiltonian on a conical neighborhood of each large-amplitude four-standing critical ray. It grows at least exponentially in amplitude on each such neighborhood. As a result its local symbol has no global tempered extension, so it cannot arise as the Weyl symbol of an operator continuous from Schwartz functions to tempered distributions. This tests the same exact trace that supplies the finite-degree Hamiltonian near homogeneous data.

## Uniform growth on open cones

Fix a positive reference volume and take the spatial scale \(X\) in a compact interval about the first four-standing critical value. In the normalized planar four-mode amplitude coordinates write \(u=aU\) and \(p=aP\), with \(a=|A_1|>0\) and \(|U_1|=1\). Take any one of the four oriented critical ends and use a half-period translation if needed to place its normalized shape minimum at \(\theta=0\). Its coefficients satisfy
\[
  \sum_{n=2}^4n^2|U_n|<974/1000,\qquad U(0)<0,\qquad U''(0)>0 .
\]
These strict inequalities persist on a compact neighborhood of the normalized input amplitudes, with uniform margins. Choose it small enough that \(U(0)\le-b<0\) and \(U''(0)\ge d>0\) there. The derivative dominance by the first harmonic, and the nondegenerate maximum at \(\pi\), hold throughout the neighborhood. The unscaled coefficients of \(P\) and their fixed derivatives are uniformly bounded there. [Certified critical lines](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md) · [Periodic negative trace and its supersolution](https://github.com/the-omega-institute/trureturing-experiments/blob/daaaff818a04c031dc319d10dfe0ab5f52a140e0/experiments/quantum-geometry/radiation-four-standing-periodic-trace/README.md)

Write \(y=-\widehat T\), \(L=aU''(0)\), \(B=\sqrt{XL}e^{-aU(0)}\). The periodic trace proof constructs a viscosity supersolution of the form \(\bar w=r-\bar y\) with
\[
 \bar y(\theta)=B Y(\sqrt L|\theta|),\qquad
 Y(s)=\tfrac32s e^{-s^2/2}+10^{-4} e^{3s}
             \quad(0\le s\le11/10).
\]
All thresholds in that construction can be taken uniform on the chosen compact neighborhood. In the core and the linear taper, the Taylor bounds are uniform in the normalized Fourier coefficients, \(U''(0)\ge d\), and \(X\) has a positive lower bound. The error term from the primitive derivative is polynomial in \(a\) divided by an exponentially growing factor. On the exterior the quadratic curvature sign near the minimum is uniform because \(U''(0)\ge d\) and higher derivatives are uniformly bounded. Near the maximum its second derivative has a uniform negative upper bound. Between those neighborhoods the first-harmonic derivative estimate is uniform. Thus the same core and taper comparison gives \(y\ge\bar y\ge1\) and periodic uniqueness for all sufficiently large \(a\) on this neighborhood.

In a fixed finite neighborhood of each such input, the viscosity solution is continuous with respect to the phase-space data in the uniform trace norm. Indeed the proper equation with the extension below \(y=1\) has a uniform Lipschitz constant for its solutions on each such bounded parameter neighborhood. The same constant-barrier and coercivity bounds used in the grid proof give it. The coefficient comparison at bounded test slopes then uses strict properness, as in the curved planar comparison argument. Thus its integrated energy is a positive continuous local symbol. [Coefficient comparison](https://github.com/the-omega-institute/trureturing-experiments/pull/2407)

At fixed volume the physical reduced conformal generator is a fixed positive multiple of \(\int y(\theta)\,d\theta\). Any fixed transverse coordinate periods are included in that multiple. The core alone gives
\[
 \int_{-\pi}^{\pi} y(\theta)\,d\theta
    \ \ge\ \frac{2B}{\sqrt L}\int_0^{11/10}Y(s)\,ds
    \ =\ 2\sqrt X e^{-aU(0)}\int_0^{11/10}Y(s)\,ds
    \ \ge\ c e^{b a}.
]
The lower bound holds on the interior of the normalized neighborhood, so it describes an open high-amplitude cone and is stronger than a bound along a single ray. [Exact reduced conformal Hamiltonian](https://github.com/the-omega-institute/trureturing-experiments/blob/3c5167241d8781eb5fc4d76409361b7f7b03894c/experiments/quantum-geometry/marked-radiation-quartic-jet/README.md)

## Obstruction for the standard Weyl domain

At any fixed reading in the stated scale interval, the amplitude to physical oscillator chart is an invertible linear canonical normalization of the finite modes, with the prescribed fixed shifts absorbed into the momentum coordinates. In that finite-dimensional phase space choose a nonnegative smooth compactly supported test function \(\varphi\) with integral one. Translate it by the points \(a z_*\) on the chosen physical critical direction. For large \(a\) the translated support lies entirely in the cone and its amplitude differs from \(a\) by a bounded amount. If a tempered distribution \(F\) agreed with the exact symbol on the cone, we would have
\[
             \langle F,\varphi(\cdot-a z_*)\rangle\ge c' e^{b a}.
\]
Continuity of a tempered distribution bounds this pairing by a fixed finite sum of Schwartz seminorms of the translated functions. Every such seminorm grows at most polynomially in \(a\). This contradiction rules out a tempered extension, regardless of the symbol's definition outside the open cone. Reversing the clock sign or subtracting finite-degree symbol terms gives the same obstruction.

The Schwartz kernel theorem assigns a tempered kernel to any continuous linear map from Schwartz functions to tempered distributions. A linear coordinate change and a partial Fourier transform identify that kernel with its tempered Weyl symbol. Hence no continuous operator on that domain has a Weyl symbol extending this exact local energy. In particular a closed Hilbert-space operator with the whole Schwartz space in its domain and with this symbol is excluded. Its restriction would have closed graph from the Fréchet Schwartz space to Hilbert space and hence be continuous by the closed graph theorem. This result leaves quantization on smaller domains or with a different symbol-to-operator rule open. [Weyl quantization and tempered Weyl kernels](https://math.jhu.edu/~lindblad/633/Zworski_final.pdf#page=66)

## Replay

The standard-library companion replays the certified shape and the core comparison margins, then verifies the analytic scaling of the exponential lower bound on rational fixtures. The proof establishes uniform growth and the Schwartz domain obstruction. The replay takes `--trace` for the preceding periodic trace verifier and the same four pinned input paths.
