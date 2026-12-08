# Third-order convergence after exact Wick subtraction in the marked radiation model

Consider the nonzero-mode scalar Fock space over the spatial lattice \(\mathbb Z^3\setminus\{0\}\), with free energy \(H_0=d\Gamma(c|k|)\), \(c=1/\sqrt{3}\). Let \(W=1+H_0\). Use the same translation-invariant, normal-ordered Hermitian scalar cubic \(V_R(t)=f(t)H_{3,R}(t)\) as in the [second-order experiment](https://github.com/the-omega-institute/trureturing-experiments/blob/99c278b57a01f862f74a603dc020c2b4f59e0cbe/experiments/quantum-geometry/marked-radiation-weak-second-order/README.md), with mode cutoff \(|k|\le R\) and real \(f\in C_c^\infty((0,\infty))\). All expressions below are formal Taylor coefficients, evaluated initially on finite occupation vectors.

Fix any real smooth compactly supported profiles \(g_2,g_3\) in positive time with integral one. In the interaction picture, add the exact cutoff-dependent corrections at orders two and three specified below. For every real \(m\ge0\), the resulting third Dyson coefficient converges on each vector of \(D(W^{m+34})\) in the norm \(\|W^m\cdot\|\). In particular it converges strongly on every finite occupation vector. The third correction uses the entire integrated cubic and imposes translation invariance. Its spatial locality and a cutoff-free nonlinear propagator are separate open questions.

## The corrections and the connected terms

Write \(T_R=\int V_R(t)\,dt\) and \(A_R=-\frac{1}{2i}\int_{t>s}[V_R(t),V_R(s)]\,ds\,dt\). Subscripts following \(R\) denote Wick degree. The Hamiltonian correction at order two is
\[
C_{2,R}(t)=g_2(t)(A_{R,0}+A_{R,2}).
\]
The first two Magnus coefficients of the corrected interaction are \(\Omega_{1,R}=-iT_R\) and \(\Omega_{2,R}=iA_{R,4}\). With \(V_j=V_R(j)\) and \(C_j=C_{2,R}(j)\), the third coefficient before the order-three correction is
\[
\widetilde\Omega_{3,R}
 =-\tfrac12\int_{t>s}([V_t,C_s]+[C_t,V_s])\,ds\,dt
 +\tfrac i6\int_{t>s>u}
 ([V_t,[V_s,V_u]]+[V_u,[V_s,V_t]])\,du\,ds\,dt.
\]

In a Wick commutator the zero-contraction terms cancel. Each cross-contraction removes two operators. The mixed commutator with the quadratic correction has Wick degrees three and one, and the nested cubic commutators have degrees five, three and one. Translation invariance and exclusion of the zero lattice mode force the degree-one terms to vanish. The remaining degree-three term is anti-Hermitian, so \(C_{3,R}(t)=g_3(t)\widetilde\Omega_{3,R,3}/i\) is Hermitian and contributes \(-\widetilde\Omega_{3,R,3}\) to the third Magnus coefficient. Consequently \(\Omega_{3,R}=\widetilde\Omega_{3,R,5}\).

A degree-five contribution has exactly one contraction in the inner commutator and exactly one in the outer commutator. Its graph on the three cubic vertices is a tree. Momentum conservation fixes each internal edge by summing the signed external momenta on one side of the cut at that edge. Thus each fixed external Wick coefficient eventually agrees exactly with its no-cutoff value. A forced zero internal momentum gives no term. The degree-five coefficient depends only on the original cubic and its switching window. The degree-four term in \(iA_R\) has the corresponding two-vertex, one-edge property.

## Weighted graph estimates

Use energy bins \([b,b+1)\) for the input with \(b\) a nonnegative integer, and signed energy-gap bins \([j,j+1)\) for \(E_{\mathrm{out}}-E_{\mathrm{in}}\), with \(j\) an integer. A fixed \(j\) pairs each input bin with at most two output bins and each output bin with at most two input bins. On the block,
\[
 (1+E_{\mathrm{out}})^m
 \ \lesssim_m\ (1+b)^m(1+|j|)^m .
\]
Let \(L\ge1\) be the largest external mode magnitude rounded up to the next dyadic scale. A nonzero matrix entry has \(L\lesssim 1+b+|j|\), since each active external leg occurs in the input or output. Internal tree momenta have magnitude \(O(L)\) by the same conservation law. On the compact time support the phase-stripped cubic vertex and all time derivatives are \(O(L^{13/2})\), using the scalar vertex bound in the linked second-order analysis.

For a time-ordered integral of a tree term, translate all vertex times together. This derivative is tangential to the chronological boundaries. After the internal contraction phases cancel, the common translation acts on the phase as multiplication by \(i(E_{\mathrm{out}}-E_{\mathrm{in}})\). Repeated integration by parts along this direction differentiates only the smooth compactly supported amplitudes. It gives \(O_J((1+|j|)^{-J})\) for every \(J\), with the preceding polynomial bound in the external momenta.

At Wick degree four, the momentum condition gives \(O(L^9)\) external keys of maximum magnitude at most \(L\). The scalar coefficient bound for two cubic vertices is \(O(L^{13})\) before the gap decay. For each key, the occupation ladder is a weighted partial shift of the occupation basis, with operator norm \(O((1+b)^2)\) on input bin \(b\). This gives the graph loss \(13+9+2=24\), since summing the dyadic scales up to \(O(1+b+|j|)\) keeps the same power. At degree five there are \(O(L^{12})\) keys, each with coefficient \(O(L^{39/2})\), and the ladder bound is \(O((1+b)^{5/2})\). The loss is \(39/2+12+5/2=34\). In both estimates, the harmless powers of \(1+|j|\) from the dyadic and energy bounds are absorbed by choosing \(J\) large enough and summing over \(j\). These arguments prove cutoff-uniform bounds for \(A_{R,4}:D(W^{m+24})\to D(W^m)\) and \(\Omega_{3,R}:D(W^{m+34})\to D(W^m)\).

For \(T_R\), use the [sharp first-order energy estimate](https://github.com/the-omega-institute/trureturing-experiments/blob/5cd143a35c322b73ad5c9c8846a62b445b2ff39b/experiments/quantum-geometry/marked-radiation-optimal-energy/README.md). Its split and merge estimates resolve the signed energy-gap bins and allow arbitrary gap decay. In each block the same factor \((1+b)^m(1+|j|)^m\) yields \(T_R:D(W^{m+11/2})\to D(W^m)\). The triple-creation and annihilation kernels have rapid decay in the sum of the three energies, which is the absolute external energy gap, and retain the first-order occupation estimate after inserting this weight. All constants may depend on \(m\) and the window.

For each finite occupation input, the uniform gap estimates make large output energies a uniformly small tail in \(\|W^m\cdot\|\). Below a fixed energy there are finitely many occupation states and each coefficient stabilizes. Density in the input graph norms extends this cutoff convergence to the respective graph domains.

## The third Dyson coefficient

Expanding the exponential of the Magnus series gives
\[
 D_{3,R}
 =\Omega_{3,R}+
 \tfrac12(\Omega_{1,R}\Omega_{2,R}+\Omega_{2,R}\Omega_{1,R})
 +\tfrac16\Omega_{1,R}^3.
\]
For each product, insert the limiting value of its inner factor. The uniform outer graph estimate controls the change in the inner factor, and convergence of the outer factor applies to its fixed limiting input. Iterating this argument gives graph loss \(24+11/2=59/2\) for either two-factor product and \(33/2\) for the cube. Including the quintic gives the common sufficient loss \(34\).

## Exact replay

From this experiment directory run the standard-library-only script.

<pre><code>python3 ch39-marked-radiation-third-order.py</code></pre>

From a standalone copy, give the path to the [pinned second-order replay](https://github.com/the-omega-institute/trureturing-experiments/blob/99c278b57a01f862f74a603dc020c2b4f59e0cbe/experiments/quantum-geometry/marked-radiation-weak-second-order/ch39-marked-radiation-weak-second-order.py) as the sole argument. The script checks its SHA-256 digest.

The finite fixture uses independent Gaussian-rational phases for two consecutive Hermitian cubic segments, followed by the two corrections. It compares direct products of exponentials on occupation ladders with the Wick-commutator formulas at orders one, two and three. All intermediate occupation sectors reachable to this order are included. It checks momentum and Hermiticity, verifies both correction signs, and confirms that for external modes of magnitude at most two the nonsubtracted cubic changes across cutoffs while the corrected quintic is identical at \(R=4,5,6\). Each internal tree edge at an end vertex sums two such external momenta, explaining the exact cutoff value four in this fixture. The smooth-window graph estimates above prove the analytic convergence.
