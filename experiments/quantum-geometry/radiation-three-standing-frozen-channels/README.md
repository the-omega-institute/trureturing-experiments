# Frozen three-standing boundary channels and minimal graph

Freeze the actual three-standing radiation polynomial of modes \(1,2,3\), sufficiently close to and strictly after the first mixed threshold. The polynomial includes the free oscillator, cubic and quartic Wick interactions at fixed nonzero coupling, and the scalar and time normalization of the positive-drift clock. We construct both signs of frozen boundary channels with their full two-oscillator transverse spaces, and characterize the minimal graph.

[Three-standing projective and canonical pole geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/75abb35cf88079d51f1781e61679176d7a3ed3c1/experiments/quantum-geometry/radiation-three-standing-projective-flow/README.md)

## Minimal graph

In the symmetric-pole canonical chart of the mixed projective flow, let \(x,\xi\) denote the longitudinal pair and \(U\in\mathbb R^4\) the two transverse pairs. Write \(p\) for the homogeneous quartic and \(P\) for the full Weyl polynomial. In the original quadratures let \(W=1+N_1+N_2+N_3\), with principal symbol \(w=|Z|^2/2\). The frozen chart is metaplectically implemented and the occupation weights of the charts are equivalent. The full-characteristic bracket of \(m=-x\xi\) satisfies \(\{m,p\}\ge c_I w^2\) on \(p=0,\ Z\ne0\), including both poles, on any compact strict interval \(I\) sufficiently close to the opening.

By compactness of the unit sphere and homogeneity there are \(c,C>0\) such that
\[
 \{m,p\}+Cp^2/w^2-2cw^2\ge0.
\]
Cut off this homogeneous expression near the phase origin with a nonnegative cutoff, equal to one outside a bounded phase neighborhood, and call the resulting symbol \(q\). The global Weyl calculus gives the form identity on Schwartz space
\[
 i[P^w,m^w]+C(W^{-1}P^w)^*(W^{-1}P^w)-2cW^2=q^w+E^w,\quad E\in\Gamma^3 .
\]
Here the squared norm term is understood on the core. Anti-Wick quantization of \(q\) is positive and differs from \(q^w\) by an order-two symbol, by Gaussian Taylor expansion. The order-minus-one normalized error \(W^{-1}E^wW^{-1}\) is uniformly compact on \(I\) in the following sense. At large phase radius its symbol has order-zero seminorms \(O(R^{-1})\), while the bounded-phase family is precompact in \(L^2\), hence its Weyl operators are precompact in Hilbert-Schmidt norm. Finite Hermite compressions therefore approximate the normalized errors uniformly in operator norm. This implies, including the anti-Wick correction,
\[
 |\langle v,E^w v\rangle|\le\epsilon\|Wv\|^2+C_\epsilon\|v\|^2 .
\]
The commutator is bounded in form by \(2C_m\|P^wv\|\|Wv\|\), since \(m^w W^{-1}\) is bounded. Absorption gives
\[
 \|Wv\|\le C_I(\|P^wv\|+\|v\|).
 \tag{1}
\]
This is the graph argument established for two standing modes, here using the new escape bracket in six phase dimensions. All lower polynomial terms enter the lower-order error. [Harmonic oscillator inverse symbol estimates](https://arxiv.org/abs/1306.6866)

Let \(S\) be the closure on finite product Hermite vectors and \(S^*=P_{\max}\). The Schwartz and compactly supported smooth cores have the same closure by approximation in Schwartz topology, so the maximal expression is the distributional one. For \(u\in D(P_{\max})\cap D(W)\), take \(u_K=\chi(W/K)u\), with \(\chi=1\) near zero and zero for large arguments. The fixed finite bandwidth and original matrix-entry bound \(O(W^2)\) imply
\[
 \|[P^w,\chi(W/K)]u\|\le C\|\mathbf 1_{W\ge cK}Wu\|\to0.
\]
Indeed the adjacent cutoff differences are \(O(K^{-1})\) on a shell \(W\asymp K\). Thus \(u_K\to u\) in the maximal graph by the distributional product identity. Conversely (1) passes to the closed minimal graph. This proves
\[
 D(S)=D(P_{\max})\cap D(W)
\]
with compact inclusion of the minimal graph into the bulk Hilbert space.

## Longitudinal raising terms and channel vectors

At either pole with slope \(y\), put \(g=\partial_y p(1,y,0)\), with \(g_o>0>g_i\). Apply the quadratic chirp \(e^{iyx^2/2}\), replacing \(\xi\) by \(\eta+yx\) where \(\eta=D_x\). The exact positive longitudinal-increment terms, where a Weyl monomial \(x^a\eta^b P_d(U)\) has increment \(a-b\), are
\[
 g x^3\eta+x^2 L(U)+x^2\eta A_1(U)+x R(U).
 \tag{2}
\]
The first two raise by two and the last two by one. Here \(A_1\) is transverse linear, \(L=B(U)+\ell^T U+d\) has strictly negative quadratic part \(B\) and includes the genuine cubic linear coupling, while \(R\) has degree at most three. In particular the quartic \(x^4,x^3U\) vanish by the pole equations. The pure longitudinal cubic is identically zero because the canonical longitudinal plane lies in the odd-mode subspace. The quartic possibilities with positive increment that remain are \(x^3\eta,x^2U^2,x^2\eta U,xU^3\), and the cubic ones are \(x^2U,xU^2\). The lower terms enter \(L,R\). All other monomials have \(a-b\le0\) and \(a+b+d\le4\). Wick to Weyl ordering lowers the degree by two and is included in this enumeration.

Complete the square in \(L\) by translation to \(-B^{-1}\ell/2\) and use positive-definite Williamson congruence on \(-B\). The affine metaplectic transformation gives a Schwartz orthonormal product Hermite basis of the transverse operator
\[
 L^w\phi_{\boldsymbol n}=\lambda_{\boldsymbol n}\phi_{\boldsymbol n},\quad
 \lambda_{\boldsymbol n}=d_*-\beta_1(2n_1+1)-\beta_2(2n_2+1),\quad\beta_j>0.
\]
The transverse transformed polynomials have the same degree bounds, and \(A_1\) can acquire a constant. No separation of oscillator frequencies is required.

On end \(\sigma x>0\) let \(r=|x|\), and \(\rho_{\boldsymbol n}=-3/2-i\lambda_{\boldsymbol n}/g\). The exact Weyl identities are
\[
 (x^3\eta)^w=x^3D_x-\tfrac32 ix^2,\qquad
 (x^2\eta)^w=x^2D_x-ix .
\]
The order-two raising terms annihilate \(r^{\rho_{\boldsymbol n}}\phi_{\boldsymbol n}\). Their coefficient on \(r^{\rho_{\boldsymbol n}-1}\) at power \(\rho_{\boldsymbol n}+1\) is \(L^w-\lambda_{\boldsymbol n}+ig\). The order-one coefficient on the leading vector is \(\sigma T_{\boldsymbol n}\phi_{\boldsymbol n}\), where
\[
 T_{\boldsymbol n}=R^w-i(\rho_{\boldsymbol n}+1)A_1^w .
\]
Define
\[
 \psi_{\boldsymbol n,\sigma}
 =-\sigma(L^w-\lambda_{\boldsymbol n}+ig)^{-1}T_{\boldsymbol n}\phi_{\boldsymbol n}.
 \tag{3}
\]
This exact correction cancels the nonintegrable differential residual, including that of the new mixed derivative term. The inverse has norm at most \(1/|g|\) because \(L^w\) is self-adjoint. For \(N=1+n_1+n_2\), a degree-\(d\) polynomial maps a basis vector into at most \(d\) ladder steps with norm \(O(N^{d/2})\). Since \(\rho_{\boldsymbol n}=O(N)\), the correction has norm \(O(N^{3/2})\), supported within three steps.

With a fixed smooth cutoff \(\chi\) zero below one and equal to one above two, set \(R_N=N^{3/2}\). On its indicated spatial end define
\[
 b_{y,\boldsymbol n,\sigma}=
 \chi(r/R_N)e^{iyx^2/2}r^{\rho_{\boldsymbol n}}
       (\phi_{\boldsymbol n}+r^{-1}\psi_{\boldsymbol n,\sigma}),
 \tag{4}
\]
and extend by zero across the other end. For the uncut sheared amplitude \(u\), on \(r\ge R_N\),
\[
 \|P_d(U)D_x^b u\|\le C N^{b+d/2}r^{-3/2-b}.
\]
This follows by differentiating the logarithmic powers and applying the ladder bounds, with \(N^{3/2}/r\le1\). On the correction alone retain that extra factor. Nonraising terms have bound \(CN^2r^{-3/2}\), since \(a+b+d\le4,\ a\le b,\ r\ge N\) implies \(N^{b+d/2}r^{a-b}\le N^2\). The degree-one terms acting on the correction are bounded by \(CN^3r^{-3/2}\). The canceled raising coefficients contribute zero. Weyl reordering preserves the longitudinal increment and lowers the occupation powers. The tail residual thus has Hilbert norm bounded by \(CN^3/R_N=CN^{3/2}\).

For the cutoff commutators, on \(r\asymp R_N\) a term with \(j\ge1\) derivatives hitting the cutoff in \(x^aD_x^b P_d\) has Hilbert norm at most \(CN^{b-j+d/2}R_N^{a-b-1}\). The largest increment among derivative-containing monomials is two, from \(x^3D_x\), giving \(O(R_N)\). For increment at most one the exponent in \(N\) is at most \(3/2\) by the total degree bound. This proves
\[
 \|b_{y,\boldsymbol n,\sigma}\|+\|P_{\max}b_{y,\boldsymbol n,\sigma}\|
       \le C N^{3/2}.
\]
Membership in the distributional maximal domain follows from square-integrable action and vector. Both the references and their actions have uniformly finite index overlap in the transverse oscillator basis, so for all finite sequences \(a\),
\[
 \left\|\sum_{\boldsymbol n}a_{\boldsymbol n} b_{y,\boldsymbol n,\sigma}\right\|_{D(P_{\max})}^2
 \le C\sum_{\boldsymbol n}(1+n_1+n_2)^3|a_{\boldsymbol n}|^2.
 \tag{5}
\]
Closedness gives the lift on this weighted Hilbert space.

## Flux and frozen extension

Use the antilinear-first convention and boundary form \(\mathcal B(u,v)=\langle u,P_{\max}v\rangle-\langle P_{\max}u,v\rangle\). For fixed channel indices the leading derivatives of (4), up to third order, have the factors \((yx)^j\) with transverse Schwartz vectors, and errors \(O(r^{j-5/2})\) in each fixed transverse polynomial norm. In the truncated longitudinal Green formula only pure longitudinal quartic monomials contribute at order zero, since a monomial of longitudinal total degree \(k\le3\) contributes \(O(r^{k-4})\). Coefficient derivatives lower the order further. The leading pure quartic coefficient is \(-i\) times the divided difference of \(p(1,\cdot,0)\) at the two slopes. It is zero at distinct roots and equals \(g\) at a coincident slope. The negative end's orientation cancels the sign of \(x^3\). Transverse orthogonality also holds for repeated eigenvalues. Consequently
\[
 \mathcal B(b_{y,\boldsymbol n,\sigma},b_{z,\boldsymbol m,\sigma'})
 =-ig\,\mathbf1_{y=z}\mathbf1_{\boldsymbol n=\boldsymbol m}
                          \mathbf1_{\sigma=\sigma'} .
\]
The weighted lifts preserve the identity by graph continuity. The von Neumann decomposition identifies the quotient of maximal by minimal graph with the two deficiency spaces, with form \(2i(\langle u_+,v_+\rangle-\langle u_-,v_-\rangle)\). The two signs have arbitrarily large definite channel spans, so both deficiency indices are countably infinite. Their cross form vanishes.

The contractive operator-matrix completion already established for the two-standing minimal graph applies to these spans in arbitrary Hilbert dimensions. Outgoing span coordinates prescribe a contraction \(K_0:X\subset N_-\to N_+\), and incoming ones prescribe \(L_0:Y\subset N_+\to N_-\), on the closures of their coordinate domains. Cross orthogonality gives \(\langle K_0 x,y\rangle=\langle x,L_0y\rangle\). The two row and column contractions admit a contractive completion \(K:N_-\to N_+\) with \(K|_X=K_0,\ K^*|_Y=L_0\) by the defect-operator construction. The graph domain \(D(S)\dotplus\{Kx+x:x\in N_-\}\) realizes \(-iP_{\max}\) as a maximal dissipative operator. Indeed it is dissipative by the flux form and \(i-P_{\max}\) maps the added graph onto \(N_-\), orthogonal complement of the closed range of \(i-S\). Outgoing references belong to this realization and every domain vector is boundary-orthogonal to the incoming references. The outgoing vectors divided by \(\sqrt{g_o}\) represent an orthonormal family in the completed positive flux quotient. Time-dependent traces and saturation of the full quotient remain open for the three-standing system.

## Replay

The companion script reconstructs the actual canonical pole and chirp charts from the pinned projective-flow coefficient source and its earlier exact Fourier sources. It enumerates all 35 degree combinations of the longitudinal and transverse monomials and checks the graph powers with rational exponents. It also checks both longitudinal ends and the two Weyl raising coefficients on 216 dyadic fixtures.

For six actual pole examples at three strictly positive values of the critical parameter increment, the high-precision diagnostic verifies the allowed raising terms in (2). The largest forbidden coefficient is below 1.1e-88. The mixed derivative, cubic transverse raising term, and affine oscillator linear term are all genuinely present. At the outgoing pole for the first sampled increment 1e-7 their largest coefficient magnitudes are approximately 3.27407e-5, 0.269062, and 0.00158636, respectively, in the physical normalization at unit fixed coupling and scale. These are numerical checks of the chart algebra. The uniform analytic graph and exact cancellation statements use the critical geometry and the estimates above.

Run the script with mpmath and the pinned paths through --flow, --two, --three, --endpoint and --critical-seeds when the source directories are not siblings. All replay checks passed.
