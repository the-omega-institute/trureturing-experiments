# Differentiable transverse Gaussian trajectories

In the marked radiation transverse Fock model, a centered pure Gaussian evolves with a norm-differentiable ray precisely when its corrected initial graph satisfies a weighted Hilbert–Schmidt condition. The weight is that of the free generator domain. This criterion applies at every interior time of the fixed-start trajectory. It distinguishes finite reference energy from norm differentiability. [Research issue #2167](https://github.com/the-omega-institute/trureturing-experiments/issues/2167) · [Short-time vacuum comparison](https://github.com/the-omega-institute/trureturing-experiments/pull/2166)

## The Gaussian graph

Use the same actual transverse quadratic block, positive speeds \(c_A,c_Y\), and compact positive-time radiation slab. Let \(r=|k|\) on the nonzero lattice of the \(2\pi\)-periodic three-torus and \(\mathsf C=\operatorname{diag}(c_A,c_Y)\). Both transverse polarizations are included. Consider centered pure Gaussian vectors given by mode-diagonal complex symmetric matrices \(Z_r\), with \(\sum_k\|Z_r\|_{\mathrm{HS}}^2<\infty\) and \(\sup_r\|Z_r\|<1\). Low modes can use any fixed compatible canonical normalization.

For a block Bogoliubov map \(M\) with number and creation matrices \((\alpha,\beta)\), its action on the graph \(\binom{Z}{I}\) is
\[
 {\cal F}_M(Z)=(\alpha Z+\beta)(\bar\beta Z+\bar\alpha)^{-1}.
\]
The normalized Gaussian in the phase with positive vacuum overlap is a scalar multiple of
\(\exp[\tfrac12 \sum_{ij}Z_{ij}a_i^\dagger a_j^\dagger]\Omega\).
This is a smooth map of the symmetric Hilbert–Schmidt disk to Fock space. The pair graph can be recovered by dividing the two-particle component by the vacuum component, with the fixed two-particle normalization. Thus norm differentiability of the ray is equivalent to Hilbert–Schmidt differentiability of \(Z\). A phase change leaves this ratio invariant. The denominator is nonzero for the contractive Hilbert–Schmidt graph.

## Corrected evolution and the criterion

Use the signed first correction from the transverse calculation. Write \(A_t=e^{-K_r(t)}\) for the map from corrected to instantaneous coordinates, so \(V_I(t,t_0)=A_t V_C(t,t_0)A_{t_0}^{-1}\). In the corrected evolution \(V_C\), let \(U\) be the unitary propagator of its number block. That block has generator \(-ir\mathsf C+O(1)\). The corrected pairing generator has order \(r^{-2}\), and the corrected transfer satisfies \(\beta_C=O(r^{-3})\). Its first derivative in the output time is \(O(r^{-2})\), since the number generator has order \(r\). The diagonal Duhamel equation then gives
\[
 \alpha_C-U=O(r^{-5}),\qquad \partial_t(\alpha_C-U)=O(r^{-4}).
\]
Indeed its source is the product of the pairing generator with the conjugate creation block. These estimates hold uniformly on the compact slab. [Corrected transverse transfer](https://github.com/the-omega-institute/trureturing-experiments/pull/2164)

Take \(Z_0\) as the initial graph in corrected coordinates. Its corrected evolution has the decomposition
\[
 Z_C(t)=U Z_0 U^{\mathsf T}+R(t),\qquad R\in C^1(\ell^2_{\rm HS}).
\]
In fact, set \(D=\bar\beta_C Z_0+\bar\alpha_C\) and \(\Delta\alpha=\alpha_C-U\). Subtracting the purely number-preserving transform gives
\[
 R=\bigl[\Delta\alpha Z_0+\beta_C
        -(U Z_0 U^{\mathsf T})(\bar\beta_C Z_0+\overline{\Delta\alpha})\bigr]D^{-1}.
\]
The numerator is \(O(r^{-3})\) and its time derivative is \(O(r^{-2})\). The inverse is uniformly bounded and its first derivative is \(O(r)\). At high modes this follows from its proximity to the unitary inverse. At low modes it follows from symplecticity and uniform contractivity on the slab. Thus \(R_r'=O(r^{-2})\), sufficient for dominated convergence of the graph derivative on the three-dimensional lattice. The smooth frame \(A_t\) and its inverse act on the graph with Hilbert–Schmidt creation term and derivative \(O(r^{-2})\). Their fractional maps preserve the criterion for differentiability.

The derivative of the rotating graph \(\widetilde Z=U Z_0 U^{\mathsf T}\) is
\[
 \widetilde Z'=-ir(\mathsf C\widetilde Z+\widetilde Z\mathsf C)
                      + O(\|Z_{0,r}\|_{\mathrm{HS}})
\]
in each block. The sums \(c_i+c_j\) are uniformly positive and \(\|\widetilde Z_r\|_{\mathrm{HS}}=\|Z_{0,r}\|_{\mathrm{HS}}\). Consequently the derivative is in Hilbert–Schmidt space if and only if
\[
                        \sum_{k\ne0}|k|^2\|Z_{0,|k|}\|_{\mathrm{HS}}^2<\infty.
\]
Necessity follows by taking the derivative in each fixed finite block and using the high-frequency lower bound \(2r\min_i c_i-C\) times \(\|Z_{0,r}\|_{\mathrm{HS}}\). Sufficiency follows by dominated convergence in the graph norm. The equivalence holds at any interior time and yields a continuously differentiable ray on the compact slab when the condition is met.

## Energy and generator domains

Put \(H_0=d\Gamma(r\mathsf C)\). The criterion above is exactly \(\Omega_{Z_0}\in D(H_0)\) in the corrected initial representation. Indeed the free Fock group sends the graph to \(e^{-itr\mathsf C}Z_0e^{-itr\mathsf C}\) and leaves the vacuum overlap fixed. The graph criterion for a strong derivative of this free orbit, together with the domain characterization of the self-adjoint generator, gives the equivalence. The form domain \(D(H_0^{1/2})\) instead uses \(\sum r\|Z_{0,r}\|_{\mathrm{HS}}^2<\infty\). The one-particle density of a Gaussian graph is \(Z_0 Z_0^*(I-Z_0 Z_0^*)^{-1}\), bounded above and below by fixed multiples of \(Z_0Z_0^*\) for uniformly contractive graphs. Taking the trace against the positive reference frequency in each block gives the form-domain criterion.

For a fixed nonzero symmetric \(D\) of suitably small norm, \(Z_{0,r}=D/r^{9/4}\) has finite mean reference energy and lies outside the reference generator domain. Indeed the lattice radial density has order \(r^2\), so the energy tail has integrable radial order \(r^{-3/2}\) and the generator test has divergent order \(r^{-1/2}\). At \(p=5/2\) the latter has a logarithmic divergence. For an instantaneous initial vacuum, its corrected graph is \(W(t_0)/r^2+O(r^{-3})\). If either transverse coupling is nonzero, this fails the generator test and the instantaneous-coordinate trajectory is nowhere norm differentiable in its interior, for every choice of phase. An initial vacuum of the corrected coordinates has \(Z_0=0\) and yields a differentiable trajectory.

This condition concerns centered pure Gaussian rays in the actual linear transverse block. The interacting quantum constraint remains open.

## Replay

    python3 -B ch39-transverse-gaussian-generator.py

The replay uses Python 3, NumPy 2.5.5, and SciPy 1.18.1 in the recorded run. It evaluates the lattice weights and finite graph transforms, including both distinct and repeated speeds in the actual transverse block. The differentiability criterion uses the uniform analytic bounds above.
