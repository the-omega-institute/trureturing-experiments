# Ordered radiation readings with signed switches at large volume ratio

Use the prescribed homogeneous radiation response and nonzero-mode conformal vacuum on the cubic coordinate tori of the late-volume experiment. Translate each fixed smooth compact switch by the same proper time \(T\). Allow the switch \(\chi_j\) to be real and signed. The moving energy window and normalized centered reading keep the sign convention of the late-volume experiment. Write
\[
 \phi_j(t)=e^{-p_*t}\chi_j(t),\qquad M_j=\int\phi_j(t)\,dt,\qquad
 g_j=\sqrt2\,\overline{\widehat\phi_j},\qquad d\nu(k)=ck^2\,dk .
\]
A switch is balanced when \(M_j=0\). Take \(T,\mathcal V\to\infty\) with \(r_T=T^{1/4}/\sqrt{\mathcal V}\to\infty\). In this regime positive switches give point-mass vacuum marginals. Signed balanced switches retain Gaussian marginals. A joint product can retain a dependence on the position and parameters of the point-mass readings. [Late-volume mode coefficients and finite-ratio ordered products](https://github.com/the-omega-institute/trureturing-experiments/blob/040ab843b6f85ada519e50424290b77713cce23a/experiments/quantum-geometry/radiation-late-volume-transition/README.md)

## Ordered large-ratio limit and detuning

Let the labels \(i,j,\ell\) follow the order of the unitary product from left to right. Use bounded real parameters \(s_{j,T}\to s_j\). For balanced endpoints \(i<j\) assume the limit
\[
 L_{ij}=\lim_T r_T\sum_{i<\ell<j}s_{\ell,T}M_\ell
\]
exists in the extended reals. Write \(J\) for the set of balanced switches. The limit of the ordered vacuum characteristic product is the exponential of
\[
 -\frac12\sum_{j\in J}s_j^2\|g_j\|^2
 -\sum_{\substack{i<j\\ i,j\in J\\ |L_{ij}|<\infty}}
       s_i s_j\,\langle g_i,e^{4ib_0 k L_{ij}}g_j\rangle .
 \tag{1}
\]
The inner product is in \(L^2(d\nu)\), conjugate-linear in its first argument. In particular, at fixed parameters a cross term survives exactly when the intervening weighted sum of areas is zero. Its coefficient in (1) can vanish if the endpoints have zero cross covariance. An intervening detuning of order \(1/r_T\) changes the surviving cross term by the displayed one-particle phase.

For the proof, first fix a compact positive momentum annulus. Use the common phase origin of the oscillator pair coefficients from the late-volume calculation. The uniform translated-window expansion gives
\[
 d_{j,T}=r_T b_0 kM_j+O(r_T/T),\qquad
 \sup_{\rm annulus}|e_{j,T}|\longrightarrow0 .
\]
The estimate for \(d_{j,T}\) uses the number bilinear exactly as for the positive case. Multiplication by a signed switch preserves the absolute error bounds. Since \(r_T/T=T^{-3/4}/\sqrt{\mathcal V}\to0\), the number coefficients tend uniformly to zero for balanced switches. For unbalanced ones, their moduli diverge uniformly on the annulus.

For a single oscillator \(2dn+ea^2+\overline e(a^\dagger)^2\), expand its exponentials on the vacuum to second order in the pairs, leaving \(2dn\) unexpanded. This scalar vacuum calculation applies to arbitrary real \(d\), including \(d=0\). Each individual unitary is defined by the self-adjoint quadratic oscillator generator. On finite particle vectors this follows from the analytic vector criterion, since each application increases the particle number by at most two and has norm growth linear in that number. The Duhamel remainder of the product on the vacuum is bounded by \(C(\sum_j|e_j|)^3\) for bounded characteristic parameters. Each of the first three pair insertions reaches a bounded particle sector and the number propagators are unitary. The remainder constant is uniform in the \(d_j\), including along this large-ratio limit. The logarithm of the mode product adds only a fourth-order error. Its second-order expression is
\[
 \sum_j 2|e_j|^2\,\frac{e^{4is_{j,T}d_j}-1-4is_{j,T}d_j}{(4d_j)^2}
 +2\sum_{i<j}e_i\overline e_j
       F_i F_j e^{4i\sum_{i<\ell<j}s_{\ell,T}d_\ell},
 \qquad F_j=\frac{e^{4is_{j,T}d_j}-1}{4d_j}.
 \tag{2}
\]
The fractions are evaluated continuously at zero. The diagonal and endpoint factors for unbalanced switches tend uniformly to zero after dividing out the pair amplitudes. For balanced endpoints the fractions tend to \(is_j\), and the diagonal coefficient gives \(-s_j^2|e_j|^2\). The lattice pair magnitudes have a bounded square sum, so the summed third- and fourth-order errors vanish.

The remaining cross terms are oscillatory annular radial sums with phase \(4b_0 k r_T\sum s_{\ell,T}M_\ell\). The fixed-amplitude annular expansions of the pair factors can be used inside these sums with \(o(1)\) error, since the phases have modulus one. Replacing the number coefficients by their asymptotes adds \(O(r_T/T)\) phase error. The reciprocal spacing satisfies
\[
 h_T r_T=\frac{4\pi}{\sqrt{2A}}\,T^{-1/4}\mathcal V^{-5/6}\longrightarrow0.
\]
For a smooth radial weight on the fixed annulus the cell approximation error is \(O(h_T(1+r_T))\). This follows by bounding the gradient of the oscillating weight on cells, with an additional \(O(h_T)\) boundary error. Thus the annular sum and integral have the same limit. A finite \(L_{ij}\) gives the phase in (1). An infinite \(L_{ij}\) yields zero by the Riemann–Lebesgue lemma.

Finally, the uniform vacuum variance tail of a switch is controlled by \(2\sum|e_j|^2\) on the discarded nonzero modes. The pair estimate of the late-volume calculation remains valid for signed translated switches, since it uses absolute derivative bounds. The zero mode still has vacuum standard deviation \(O(T^{-5/4}/\sqrt{\mathcal V})\). Products with the omitted modes differ in vacuum expectation by at most the sum of the discarded standard deviations times the bounded pulse magnitudes. One can take finite mode cutoffs first, then use this bound on the vacuum and on finite mode vectors. This removes the cutoffs and proves (1).

## Fixed-parameter representation and discontinuity

Let \(\ell^2(\mathbb R_{\rm disc})\) have orthonormal basis \(\delta_x\) for \(x\in\mathbb R\) with the discrete topology, and let \(S_a\delta_x=\delta_{x+a}\). Use the bosonic Fock space over \(\mathcal H\otimes\ell^2(\mathbb R_{\rm disc})\), with \(\mathcal H=L^2(d\nu)\). A balanced pulse \(j\) with parameter \(s\) is \(W(is g_j\otimes\delta_0)\). An unbalanced pulse is \(\Gamma(I\otimes S_{sM_j})\). The latter fixes the vacuum. Moving the number rotations to the right shifts each Weyl displacement by the accumulated intervening signed charge. The inner product of two shifted displacements is their \(\mathcal H\) inner product if the labels coincide and is zero otherwise. The Weyl product formula gives (1) at fixed parameters.

For one nonzero balanced profile \(A\) and one unbalanced profile \(B\), consider \(U_A(s)U_B(t)U_A(-s)U_B(-t)\). Its vacuum expectation is
\[
 \begin{cases}
 1 & t=0,\\
 \exp(-s^2\|g_A\|^2) & t\ne0 .
 \end{cases}
\]
Taking \(t_T=\zeta/(r_T M_B)\) instead gives
\(\exp[-s^2\langle g_A,(I-e^{4ib_0 k\zeta})g_A\rangle]\), a continuous function of \(\zeta\). It equals one at zero and tends to the fixed nonzero-parameter answer as \(|\zeta|\to\infty\). Pointwise fixed-parameter convergence therefore loses strong continuity of the unbalanced group on states created by balanced pulses. The discontinuous history expectation precludes a strongly continuous unitary group for the unbalanced pulse in any simultaneous realization of these fixed-parameter vacuum products. The point-mass marginal by itself is compatible with a trivial generator. The full ordered family distinguishes these cases. [Nonregular representations in quantum mechanics, Halvorson](https://arxiv.org/abs/quant-ph/0110102)

## Replay

The replay verifies the number-exact quadratic factors against a direct single-oscillator matrix approximation. It also checks the detuning formula, the discrete-label compatibility of several balanced insertions, and a radial quadrature with vanishing phase shift per cell. The derivation above controls the original expanding three-dimensional lattice.

~~~sh
python3 -B ch39-radiation-large-ratio-balanced-windows.py
~~~
