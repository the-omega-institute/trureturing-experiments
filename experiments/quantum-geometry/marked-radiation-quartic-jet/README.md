# The fourth-order trace and Hamiltonian in marked radiation

Fix the pure ADM model with a marked radiation fluid \(\rho_{\mathrm f}(n)=C_{\mathrm{mat}}n^{4/3}\) on the coordinate \(2\pi\)-periodic three-torus. Take positive homogeneous material density \(D_0\), identity-winding spatial gauge \(Z^A=x^A\), and the expanding homogeneous flat comoving reference. Near that reference the spatial row solves the material label momentum as \(\Pi_A=-(C_{\mathrm{grav}})_A\). This sets the full momentum density, including its spatial mean. The fixed parameter \(D_0\) specifies the rest law and does not prescribe separate translation charges. The calculation uses the regular branch near comoving rest. [Research issue #2239](https://github.com/the-omega-institute/trureturing-experiments/issues/2239) · [Material spatial gauge](https://github.com/the-omega-institute/trureturing-experiments/pull/2003) · [Marked pressure row](https://github.com/the-omega-institute/trureturing-experiments/pull/2007)

Prescribe the homogeneous volume clock \(Q=(2/3)\log(V/V_*)\), with \(V=\sqrt{\det\gamma}=a^3\). Here \(a\) is spatially constant on each slice. Let \(h>0\) be the reference proper-time Hubble rate, \({\cal H}=ah\) its conformal-time counterpart, and \(M=M_P\) the ADM mass normalization. Write \(m_0=V\rho_{\mathrm f}(D_0/V)=3M^2 Vh^2\) and \(s=4m_0/3\). The background trace is \(T_0=-3M^2Vh\). In the reference conformal parameter \(\eta\), the prescribed clock satisfies \(Q'=2{\cal H}\). The exact reduced Hamiltonian in that parameter is
\[
 H_\eta=-2ah\int_{\mathbb T^3}T\,d^3x,\qquad T=\gamma_{ij}\pi^{ij}.
\]
This uses the clock rate of the reference. The gauge-preserving lapse for perturbed data is determined by the adjoint of the trace derivative on the local graph. [Exact trace graph](https://github.com/the-omega-institute/trureturing-experiments/pull/2131) · [Prescribed volume and true Hamiltonian](https://github.com/the-omega-institute/trureturing-experiments/blob/d9d5625ec0a8db2424350613b9aab35727f89d0e/experiments/quantum-geometry/local-volume-clock/README.md) · [Cubic in the same canonical chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2199)

## Exact density and the radiation expansion

Write the spatial metric as \(\gamma=a^2 e^S\) with \(S\) a symmetric trace-free logarithmic shape, and let \(P\) be its exact symmetric trace-free canonical momentum. Put \(J=\pi\gamma-TI/3\) and \(P_{\rm sym}=e^{S/2}J e^{-S/2}\), its symmetric-frame representative. The spatial momentum density and the remaining scalar constraint are
\[
\begin{split}
 C_i&=-2\partial_jJ^j{}_i+2\Gamma^k_{ji}J^j{}_k-\tfrac23\partial_i T,\\
 {\mathscr H}[T,S,P]&=\frac{2\operatorname{tr}(P_{\rm sym}^2)-T^2/3}{M^2 V}
 -\frac{M^2V}{2}R(\gamma)+{\cal E}({\mathscr S}),\qquad
 {\mathscr S}=\gamma^{ij}C_i C_j .
\end{split}
\]
The connection trace \(\Gamma^j_{ji}\) vanishes because \(V\) is spatially constant. The pressure term is the normal energy density at fixed \(D_0\) and \(V\). [ADM normalization and lower trace coefficients](https://github.com/the-omega-institute/trureturing-experiments/pull/2199)

Let \(y\) be the square of the physical fluid speed relative to the slice normal. The rest density is \(n=(D_0/V)\sqrt{1-y}\). With the normal perfect-fluid energy and momentum densities, radiation gives
\[
 x=\frac{{\mathscr S}}{s^2}=y(1-y)^{-2/3},\qquad
 \frac{{\cal E}}{m_0}=(1+y/3)(1-y)^{-1/3}.
\]
The first function has derivative one at \(y=0\), so its analytic inverse begins \(y=x-\tfrac23 x^2+O(x^3)\). It follows that
\[
 {\cal E}({\mathscr S})=m_0+\frac{{\mathscr S}}{2s}
                     -\frac{{\mathscr S}^2}{12s^3}+O({\mathscr S}^3).
\]
The negative quartic pressure contact in \({\mathscr H}\) is present even at fixed material density. [Radiation pressure and positive Legendre branch](https://github.com/the-omega-institute/trureturing-experiments/pull/2007)

## Extracting the fourth trace coefficient

Use the affine canonical input \(S_\varepsilon=\varepsilon S\), \(P_\varepsilon=\varepsilon P\), and let \([F]_j\) denote the coefficient of \(\varepsilon^j\). In the following formulas \(S,P\) denote the fixed input profiles. The differential of \(e^S\) in the symmetric frame acts on a variation by
\(\mathcal K_S=\int_{-1/2}^{1/2}e^{z\operatorname{ad}_S}\,dz\), with \(\operatorname{ad}_S X=[S,X]\). The map is self-adjoint for the trace pairing on symmetric matrices, so the canonical one-form gives \(P_{\rm sym}=\mathcal K_S^{-1}P\) at the unscaled argument. Expanding the exact affine path gives
\[
 \begin{split}
 P_{{\rm sym},\varepsilon}
 &=\varepsilon P-\frac{\varepsilon^3}{24}[S,[S,P]]+O(\varepsilon^5),\\
 J_\varepsilon
 &=\varepsilon P-\frac{\varepsilon^2}{2}[S,P]
     +\frac{\varepsilon^3}{12}[S,[S,P]]+O(\varepsilon^4),\\
 [\,\operatorname{tr}(P_{{\rm sym},\varepsilon}^2)\,]_4
 &=-\frac1{12}\|[S,P]\|_{\rm F}^2.
 \end{split}
\]
In the last line use \(\operatorname{tr}(P[S,[S,P]])=-\operatorname{tr}([S,P]^2)=\|[S,P]\|_{\rm F}^2\). Here \(\|\cdot\|_{\rm F}\) is the Frobenius norm. The mixed representative follows from \(J=e^{-S/2}P_{\rm sym}e^{S/2}\). [Logarithmic canonical chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2199)

Expand \(T=T_0+\sum_{j\ge1}\varepsilon^j T_j\), \(C=\sum_{j\ge1}\varepsilon^j C_j\), and \(R(\gamma_\varepsilon)=\sum_{j\ge1}\varepsilon^j R_j\). Explicitly, with the Christoffel symbols from \(\gamma_\varepsilon\),
\[
 (C_j)_i=-2\partial_b(J_j)^b{}_i
 +2\sum_{\ell=1}^{j-1}(\Gamma_\ell)^d{}_{bi}(J_{j-\ell})^b{}_d
 -\tfrac23\partial_i T_j .
\]
The curvature coefficients through \(R_4\) are obtained by expanding
\[
 a^{-2}(e^{-\varepsilon S})^{ij}
   \big(\partial_k\Gamma^k_{ij}-\Gamma^k_{j\ell}\Gamma^\ell_{ik}\big)
\]
through degree four. The exponential factors in the metric, its inverse and the connection are ordinary finite Taylor products at this order.

The coefficients through third order are
\[
\begin{split}
 T_1&=\frac{M^2 V}{4h}R_1,\\
 2hT_2&=-\left(
  \frac{2\operatorname{tr}(P^2)-T_1^2/3}{M^2V}
  -\frac{M^2V}{2}R_2+\frac{|C_1|^2}{2sa^2}\right),\\
 2hT_3&=-\left(
  -\frac{2T_1T_2}{3M^2V}-\frac{M^2V}{2}R_3
  +\frac{2 C_1\cdot C_2-C_1^\mathsf{T} S C_1}{2sa^2}\right).
\end{split}
\]
All dot products and transposes in these coefficient formulas use the coordinate Euclidean matrix. Each \(C_j\) uses the \(T_j\) already determined at that step. At fourth order one obtains
\[
\begin{split}
 B_4={}&-\frac{2T_1T_3+T_2^2}{3M^2V}
        -\frac{\|[S,P]\|_{\rm F}^2}{6M^2V}
        -\frac{M^2V}{2}R_4\\
 &+\frac{2 C_1\cdot C_3+|C_2|^2-2 C_1^\mathsf{T} S C_2
                       +\tfrac12 C_1^\mathsf{T} S^2 C_1}{2sa^2}
   -\frac{|C_1|^4}{12s^3a^4},\\
 T_4={}&-\frac{B_4}{2h},\qquad [H_\eta]_4=a\int_{\mathbb T^3} B_4\,d^3x .
\end{split}
\]
The first pressure bracket is the degree-four coefficient of \(C^\mathsf{T}e^{-\varepsilon S}C\). The last term uses the degree-two part of \({\mathscr S}\) twice. Both pressure contributions depend only on the trace coefficients through \(T_3\).

## Spatial mean and comparison with the exact graph

At the reference, \(\partial_T{\mathscr H}=2h\) and \(\partial_{\nabla T}{\mathscr H}=0\). The first identity follows from the negative background trace and the second from \(C=0\). At each order \(j\) the only unknown trace contribution is \(2h T_j\), including at spatial frequency zero. For finite Fourier input, all operations above are derivatives and finite convolutions. An intermediate zero sum of Fourier vectors is retained, even when every external scalar input is nonzero. A homogeneous trace-free shape or its momentum can also be supplied directly as a canonical datum. The nonzero-mode scalar tensor \(3\widehat k\widehat k^\mathsf{T}-I\) uses a direction and only parametrizes \(k\ne0\). [Exact trace graph](https://github.com/the-omega-institute/trureturing-experiments/pull/2131) · [Nonzero-mode scalar canonical chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2149)

For a fixed finite Fourier seed, set \(T^{[4]}=T_0+\sum_{j=1}^4\varepsilon^jT_j\). The local residual \({\mathscr H}[T^{[4]},S_\varepsilon,P_\varepsilon]\) is \(O(\varepsilon^5)\) in the supremum norm. For sufficiently small \(\varepsilon\) the exact small \(C^1\) trace \(T^*\) exists by the local graph result. At a maximum or minimum of \(T^*-T^{[4]}\) their gradients agree. In a sufficiently small branch neighborhood the local density has \(\partial_T{\mathscr H}\ge h\) along the segment between the two values at fixed gradient. The mean-value estimate at both extrema gives
\[
 \|T^*-T^{[4]}\|_\infty
 \le h^{-1}\|{\mathscr H}[T^{[4]},S_\varepsilon,P_\varepsilon]\|_\infty.
\]
Consequently the integrated exact Hamiltonian has the quartic coefficient displayed above. The same estimate is uniform on bounded small parameter sets of a fixed finite family of Fourier profiles. Polarizing the quartic term then gives the general finite set of labeled Fourier coefficients on this branch. [Local solution and comparison principle](https://github.com/the-omega-institute/trureturing-experiments/pull/2131)

## An exact zero-output scalar example

Choose units \(M=a=h=1\) on the reference slice, so \(V=1\), \(T_0=-3\), \(m_0=3\), and \(s=4\). Take the scalar planar input \(S=0\), \(P=(p/6)\operatorname{diag}(2,-1,-1)\) with \(p(x)=\cos x\). Its Fourier input has only the two nonzero momenta \(\pm e_1\). The row through quartic order follows from \(C_x=-2(\varepsilon p'+T')/3\),
\[
 0=\frac{\varepsilon^2p^2-T^2}{3}+3
   +\frac{(\varepsilon p'+T')^2}{18}
   -\frac{(\varepsilon p'+T')^4}{3888}+O(\varepsilon^6).
\]
Here primes in the example denote the spatial derivative. Its first four coefficients are
\[
 T_1=0,\qquad T_2=-\frac{p^2}{6}-\frac{(p')^2}{36},\qquad
 T_3=-\frac{p'T_2'}{18},\qquad
 T_4=\frac{T_2^2}{6}-\frac{(T_2')^2+2p'T_3'}{36}
           +\frac{(p')^4}{7776}.
\]
Taking the coordinate mean gives \(\langle T_2\rangle=-7/72\) and \(\langle T_4\rangle=77/46656\). The direct radiation pressure contact accounts for \(1/20736\) of the quartic trace mean. Thus the conformal Hamiltonian quartic per coordinate volume is \(-77/23328\). Fixing the mean trace at its background value would already leave a nonzero average constraint at quadratic order for this scalar seed.

The scalar quartic is a restriction of the local classical Hamiltonian to the specified scalar input directions. The fixed linear curvature change of canonical variables used for the cubic applies to these four slots and its time-dependent generator is quadratic. A coupled quantization would require the tensor and other retained mixed vertices, an operator ordering and rule for the homogeneous canonical variables, and estimates for the resulting operators and their cutoff limits. The one-tensor, two-scalar cubic already provides a channel between the scalar and tensor sectors. [Fixed scalar curvature map](https://github.com/the-omega-institute/trureturing-experiments/pull/2149) · [Mixed tensor and sound transfer](https://github.com/the-omega-institute/trureturing-experiments/pull/2208)

## Exact and finite-amplitude replay

    python3 -B ch39-marked-radiation-quartic-jet.py

The standard-library script checks the truncated rational Fourier constraint independently of the displayed fourth-order recurrence. It retains the mean and verifies every Fourier mode through fourth order for the single-mode momentum seed and for a two-mode seed with both shape and momentum at a nonunit background. It also checks the radiation pressure contact and the symmetric-frame momentum correction on exact fixtures. A finite-amplitude evaluation of the unexpanded radiation energy density gives a residual reduction factor near 32 under amplitude halving for both seeds. Removing the quadratic trace mean changes the quartic result and leaves a quadratic residual, with halving factor near four.
