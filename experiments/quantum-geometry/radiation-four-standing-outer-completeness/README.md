# Completeness of the four-standing outer well channels

The two moving oscillator families exhaust the outer sector of the actual four-standing radiation Hamiltonian. In particular, a precritical state orthogonal to the range of the limiting adjoint and to all constructed oscillator channels has logarithmically averaged outer mass entirely at the origin. The proof controls the actual evolution on longitudinal occupation windows growing as \(h^{-1/2}\) at reference readings, with \(h=c-t\). Repeated transverse eigenvalues are allowed.

Use the normalized analytic drift clock, with \(c\) its first quartic critical reading. Let \(U(t,t_0)\) be the strictly precritical unitary evolution. Write \(\mathcal C_j\) for the closed range of all known Cook states associated with well \(j\), and \(\mathcal C=\mathcal C_1\oplus\mathcal C_2\) for their orthogonal sum. The limiting adjoint isometry is \(T=\operatorname{s\!-\!lim}_{t\uparrow c}U(t_0,t)\). Let \(P_{\rm out}\) be the outer-center projection. Known results put \(\mathcal C\subset\operatorname{ran}P_{\rm out}\subset\ker T^*\) and give pointwise outer concentration at the two centers on \(\operatorname{ran}P_{\rm out}\). They also give spectral tightness of \(h^{-1}D_h\) there, where \(D_h\) is the modified well-energy defect. The bounded-normal and incoming-channel manuscripts are pinned to SHA-256 fc20b2c6eaec1c262d55d25f5d4e12c1a5b404b1030704059a2c72de6d03e7ec and 364a616666306447a212cc2d48b7abdc4de328d45420f599550020ea59b5d135, respectively. [Critical rays and first quartic threshold](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md) · [Actual moving incoming wells](https://github.com/the-omega-institute/trureturing-experiments/blob/11c0ddfffa55402204e9b38343c3971eabdf2c14/experiments/quantum-geometry/radiation-four-standing-incoming-loss/README.md) · [Bounded physical normals](https://github.com/the-omega-institute/trureturing-experiments/blob/e9099118b93fb2263248655435cf42681ce96984/experiments/quantum-geometry/radiation-four-standing-bounded-well-normals/README.md) · [All excited and resonant incoming channels](https://github.com/the-omega-institute/trureturing-experiments/blob/6f23f7ac1ea2e2b880ab6310fa1c823bb6ad81e5/experiments/quantum-geometry/radiation-four-standing-incoming-channels/README.md)

## The exact growing-window row

Work in one physical ray's moving Cook coordinates, with longitudinal coordinate \(X\) and \(\Pi=-i\partial_X\). Use \(s=h^{-1}\) and \(\epsilon=s^{-1/2}\), and set \(Q=\sqrt\epsilon X,\ P=\sqrt\epsilon\Pi\). The variables \(Q,P\) have commutator \(i\epsilon\). The three transverse pairs \(U\) remain in their fixed Hilbert representation. In the new time \(dt/ds=h^2\), \(hx=K+\epsilon Q\), and \(\eta=b+P\). Here \(b\) is the constant velocity-cancelling momentum in the original Cook construction. Differentiation of the moving translation gives \(-K(b+P)\) in this time after the rescaling. Differentiation of the dilation gives \(-\epsilon(QP)^w/4\). An irrelevant common scalar phase removes \(h^{-1}F(K)\).

The physical generator exact expansion, with \(v=hx\), is
\[
 h^3 A(c-h,v/h,\eta,U)
   =F(v)+hG(v,\eta,U)+h^2 J(v,\eta,U)+h^3 L_h(v,\eta,U).
\]
Here \(F(v)=-\kappa v^4+Cv^3\), \(F'(K)=0\), and the polynomial coefficient rows \(G,J,L_h\) have normal degrees at most two, three, four. Their coefficients and fixed derivatives stay bounded near \(h=0\). This is the coefficient regrouping used in the Cook proof. In particular \(G(v,\eta,U)\) has no \(\eta U\) row at any \(v\), by the fixed critical shear, and \(G_\eta(K,b,U)=K\). The generator in the moving chart and \(s\) time after the scalar phase is therefore
\[
 H_s = L+A_\parallel(Q,P)^w+\epsilon R_1(Q,P)^w
                   +\epsilon^2 R_2(Q,P)^w+\epsilon^3 R_{3,s}^w,
 \qquad A_\parallel=-aK^2P^2-\beta Q^2,\quad \beta=3CK/2.
 \tag{1}
\]
Here \(L=G(K,b,U)^w-Kb\) is the fixed transverse negative oscillator including its affine shift and scalar. Explicitly
\[
 \begin{split}
 R_1 &= F'''(K)Q^3/6+QG_v(K,b+P,U)^w-\tfrac14(QP),\\
 R_2 &= F''''(K)Q^4/24+\tfrac12 Q^2G_{vv}(K,b+P,U)^w+J(K,b+P,U)^w .
 \end{split}
\]
The superscript on transverse polynomials acts only in \(U\), with subsequent longitudinal Weyl quantization on the whole row. The same convention applies to scalar terms with mixed \(Q,P\). The remainder \(R_{3,s}\) is a polynomial in \(Q,P,U\) of bounded degree with uniformly bounded coefficients. This follows by exact finite Taylor expansion in \(v-K=\epsilon Q\), and the uniform boundedness of \(L_h\) and the retained Taylor coefficients. Because the chart is affine symplectic at fixed time, this retains all Weyl ordering terms. The only nonscalar transverse coefficient in \(R_1\) is \(Q\) times a fixed Hermitian \(M\) of transverse degree at most two. Its other terms are odd longitudinal polynomials or a scalar multiple of \(QP\). Harmonic averaging under \(A_\parallel\) therefore gives zero for the entire \(R_1\). The derivative of an \(\epsilon\)-independent smooth symbol in the fixed \(X\) representation is exact:
\[
 \partial_s a(\sqrt\epsilon X,\sqrt\epsilon \Pi)^w
    =-\tfrac{\epsilon^2}{4}(Q\partial_Q+P\partial_P)a(Q,P)^w .
 \tag{2}
\]
This follows by differentiating the Weyl kernel, or by the Weyl Fourier integral for each scaled phase-space letter. Explicit powers of \(\epsilon\) have derivative \(\partial_s\epsilon^m=-(m/2)\epsilon^{m+2}\).

Let \(N_\parallel\) be the occupation of the fixed longitudinal oscillator with quadratic \(aK^2\Pi^2+\beta X^2\). The symbol \(I=-A_\parallel\) has \(\epsilon\)-Weyl operator \(\epsilon\omega(2N_\parallel+1)\) in this chart for \(\omega=\sqrt{aK^2\beta}>0\). Choose a fixed action upper bound \(D\), a fixed finite set of transverse energy eigenspaces for \(L\), and a strict reference \(s_0\) with \(\epsilon_0=s_0^{-1/2}\). The reference subspace \(\mathcal E_0\) consists of those complete transverse eigenspaces and the longitudinal levels with \(\epsilon_0\omega(2N_\parallel+1)\le D\). It is finite at each \(s_0\). For \(s\ge s_0\) its longitudinal action stays within \(D\). We will approximate the true evolution on that entire reference subspace with a unitary diagonal evolution and a bounded microlocal conjugation, with divided residual \(O(\epsilon^3)\) uniformly in \(s_0\).

## Two normal-form steps on fixed action neighborhoods

Use nested smooth cutoff functions of \(I\), equal to one on successively larger fixed neighborhoods of the interval \([0,D]\). They preserve the harmonic rotation. Use also a larger finite transverse oscillator window containing the chosen eigenspaces and a fixed number of neighboring levels for each finite polynomial product below. All transverse symbols are finite matrices there. The cutoffs are applied to the coefficients used for the conjugating operators. We compute their expansions on the region where the cutoffs are identically one.

First separate the transverse eigenspaces of \(L\). For a cutoff Hermitian symbol \(V_1\), conjugate by \(\exp(i\epsilon V_1^w)\). The order-\(\epsilon\) row is \(R_1+i[L,V_1]\). On its off-diagonal blocks choose \(i[L,V_1]=-(R_1)_{\rm off}\), dividing each matrix entry by the corresponding nonzero difference of eigenvalues of \(L\). Use zero on diagonal blocks. Equal eigenvalues are retained as whole blocks, so this division has a positive minimum gap on the fixed finite set of nonzero differences involved. The Hermitian choice is possible since \(R_1\) is Hermitian and the commutator reverses its matrix symmetry. At order \(\epsilon^2\) include the first longitudinal commutator with \(A_\parallel\), the pointwise matrix commutator with \(R_1\), and the second commutator with \(L\). These are the contributions obtained by twice expanding
\[
 e^{-i\epsilon V_1^w} H_s e^{i\epsilon V_1^w}
 =H_s+i\epsilon[H_s,V_1^w]-\tfrac12\epsilon^2[[H_s,V_1^w],V_1^w]+\cdots .
\]
Its time connection is \(O(\epsilon^3)\) by (2). Conjugate further by \(\exp(i\epsilon^2 V_2^w)\), using the same division on the resulting off-diagonal order-\(\epsilon^2\) blocks. We obtain on the retained windows \(L+A_\parallel^w+\epsilon K_1^w+\epsilon^2 K_2^w+O(\epsilon^3)\), with \(K_1,K_2\) block diagonal for \(L\). On each eigenspace the sole nonscalar coefficient of \(K_1\) is \(Q M_\lambda\), where \(M_\lambda\) is the compression of \(M\). The remaining \(K_1\) is scalar. Each retained expression has the exact displayed longitudinal Weyl terms, including the first longitudinal commutator in order \(\epsilon^2\).

Next average longitudinally within each transverse eigenspace. Let \(\langle k\rangle\) be the symbol average over the periodic Hamilton flow of \(A_\parallel\). Since \(\langle K_1\rangle=0\), choose a real Hermitian \(G_1\) with zero average solving
\[
                 \{G_1,A_\parallel\}=-K_1
\]
near the reference action region. Such a solution is obtained by integrating along the finite harmonic period with a linear weight and then removing the constant average. Choose the compact extension using a cutoff in \(I\). On each eigenspace \(G_1\), \(K_1\), and every derivative of \(G_1\) lie in the linear span of the identity and \(M_\lambda\), so they commute pointwise. Use the longitudinal transformation \(\exp(iG_1^w)\), whose norm need not be close to identity on the growing window.

For precision, the scalar quadratic \(A_\parallel\) has exact commutator \(i[A_\parallel^w,G_1^w]=\epsilon\{G_1,A_\parallel\}^w\). The conjugation of \(A_\parallel^w\) can be expanded to second order of \(\epsilon\) by its commutator integrals. The first commutator has row \(-\epsilon K_1\) and the next commutator gains another \(\epsilon\), since all matrices at this step and their differentiated symbols commute pointwise within the one fixed algebra. The same applies to the conjugation of \(\epsilon K_1^w\). The order-\(\epsilon^2\) row \(K_2\) need not commute with \(G_1\). Its contribution at that order is the full pointwise matrix conjugation \(e^{-iG_1}K_2e^{iG_1}\). The other terms of that order also include the leading time connection \(-i e^{-iG_1^w}\partial_s e^{iG_1^w}\), whose symbol is \(-\epsilon^2 (Q\partial_Q+P\partial_P)G_1/4\) up to \(O(\epsilon^3)\), by (2) and commutation of the leading pointwise derivative. Hence the result is \(L+A_\parallel^w+\epsilon^2 K_3^w+O(\epsilon^3)\) on the action region. Here \(K_3\) is smooth Hermitian and block diagonal, with all fixed derivatives bounded on the compact region. It is assembled from these full terms and the real symmetrization of the retained Weyl row. Compactly extend it using a cutoff in \(I\).

Finally solve the zero-average equation \(\{G_2,A_\parallel\}=-(K_3-\langle K_3\rangle)\) and conjugate by \(\exp(i\epsilon G_2^w)\), with the same action cutoff convention as before. Its first commutator with the scalar quadratic is exact to order \(\epsilon^2\). Its second commutator is \(O(\epsilon^3)\) even without pointwise matrix commutativity at this step. The time term is also \(O(\epsilon^3)\). This produces an effective generator
\[
       E_s=L+A_\parallel^w+\epsilon^2\langle K_3\rangle^w .      \tag{3}
\]
It commutes exactly with \(N_\parallel\) and the transverse energy projections, since the diagonal blocks of its last symbol are harmonic invariant. This may be checked by the exact quadratic Weyl commutator. The rows of (3) have common domain \(D(N_\parallel)\) in the finite transverse window, and their finite restriction to \(\mathcal E_0\) gives an exact unitary effective evolution preserving \(\mathcal E_0\).

We justify the uniform operator estimates in these steps. A compact smooth matrix symbol at parameter \(\epsilon\) has the standard bounded Weyl product expansion with fixed operator norm remainders. The transverse dimension here is fixed for the chosen finite window. An exponential of such a Hermitian Weyl operator has the corresponding finite symbol expansion with leading pointwise exponential. One direct proof solves the compact Weyl product differential equation in the exponentiation parameter, with the identity initial condition. The zeroth solution is the pointwise matrix exponential, and each higher coefficient solves the finite pointwise matrix equation with an inhomogeneous term consisting of derivatives of earlier rows. After any prescribed finite order, Duhamel in that parameter, using unitarity of the true exponential, bounds the residual in norm. The nonconstant coefficients have compact longitudinal supports. For any fixed integer \(m\), the commutator of \((1+I^w)^m\) with a compact conjugating symbol is uniformly bounded by the finite polynomial Weyl products. The exponential is then bounded uniformly in this graph norm by its commutator integral. This estimate and finite multiplication by the polynomial generator give the same symbol remainders with the needed graph weights. In the latter calculation, use the exactly finite Weyl product for a polynomial of fixed degree and take extra terms in each compact expansion. On a symbol equal to the identity or constant off its compact support, the same argument applies to the constant term plus its compact correction. Formula (2) gives the differentiated estimates for the time connections. For the unitary factors with a prefactor \(\epsilon\) or \(\epsilon^2\), direct commutator-integral expansion also gives the asserted \(O(\epsilon^3)\) bound. These facts justify using the full pointwise exponential on \(K_2\), even when the matrices in it fail to commute with \(G_1\).

An input in \(\mathcal E_0\) is localized to the retained longitudinal action plateau at parameter \(\epsilon\), uniformly for \(s\ge s_0\). Indeed the fixed positive quadratic symbol \(I\) is separated from every eigenvalue \(\le D\) outside the plateau. Divide the exterior symbol by \(I-\lambda\) and correct its Weyl product against the quadratic to any fixed order. This gives arbitrary-power exterior smallness for each eigenstate, with polynomial graph factors handled by taking further products. The number of these longitudinal eigenstates is \(O(\epsilon^{-1})\); summing the estimates gives norm bounds on the entire window. Compact-symbol products and their exponent expansions preserve the fixed action margins to arbitrary order, since the products of disjoint cutoff supports vanish in every finite coefficient and higher-order remainders are arbitrarily small. This keeps all polynomial generator errors outside the guard arbitrarily small with the needed graph weights. Transversely \(G_1,G_2\) preserve each exact eigenspace. The two transverse off-diagonal exponential corrections have positive powers of \(\epsilon\) and finite matrix windows. Their first two retained rows involve only finitely many mode steps, which remain inside a larger window with sufficient margin. Their omitted parts have norm \(O(\epsilon^3)\) after any fixed transverse graph power on that finite window. Applying the full polynomial degree-four generator to these omitted parts also incurs only a fixed finite transverse enlargement, so the same norm bound holds. No estimate for arbitrarily large transverse mode numbers is needed at fixed reference cutoff.

Write \(J_s\) for the product of the four rotating unitaries just constructed, on the moving-coordinate Hilbert space. Extend the finite transverse unitaries by identity on the orthogonal complement. The preceding expansions give
\[
 \|(H_s J_s-J_s E_s-i\partial_s J_s)w\|
                         \le C_{D,\mathcal E_\perp}\epsilon^3\|w\|,
                    \qquad w\in\mathcal E_0,\quad s\ge s_0 .     \tag{4}
\]
The constant is independent of \(s_0\). All vectors in (4) belong to the Schwartz core at fixed \(s\), by spectral localization of the reference subspace and the smooth symbol exponential construction. The normal form can be used with strictly nested reference and auxiliary action bounds. In particular, for any smaller fixed bound \(D'<D\) and a smaller union of transverse eigenspaces with a fixed finite margin in the retained reference set, the operator \(J_{s_0}^*\) sends that smaller reference subspace into \(\mathcal E_0\) up to \(o(1)\) in operator norm as \(s_0\to\infty\). Longitudinally this follows from the fixed action separation and the same elliptic and product estimates. Transversely the leading block unitaries preserve the subspace and the off-diagonal ones are \(O(\epsilon_0)\) from identity. Thus
\[
 \sup_{\substack{w\text{ in the smaller window}\\\|w\|\le1}}
           \operatorname{dist}(w,J_{s_0}\mathcal E_0)\longrightarrow0 .
 \tag{5}
\]
This estimate is only for the initial window and does not impose any assumption on the actual trajectory after \(s_0\).

## Exhausting the outer range

Return to physical coordinates by the moving unitary and scalar phase. For any reference vector \(w\in\mathcal E_0\), evolve it by the effective equation (3) and apply \(J_s\). This gives an approximate trajectory with physical Hilbert norm \(\|w\|\) and integrated residual bounded by
\[
 C_{D,\mathcal E_\perp}\|w\|\int_{s_0}^\infty s^{-3/2}\,ds
                 =2 C_{D,\mathcal E_\perp}s_0^{-1/2}\|w\|.
\]
There is no additional factor from the physical clock: the residual transforms under its time derivative \(dt/ds=h^2\). On each compact strict time interval the trial has Schwartz profiles. The common-domain unitary formula therefore gives a backward Cook limit in the initial Hilbert space at \(t_0\). Its evolved vector at the reference time differs from the physical version of \(J_{s_0}w\) by at most the displayed integrated residual.

This backward limit belongs to \(\mathcal C_j\). To see this, fix \(s_0\) and its finite reference set throughout the limit \(s\to\infty\). The effective solution stays in this exact finite set. On it all four \(J_s\) factors tend to identity in operator norm. For the first, second and fourth factors this follows from their explicit small prefactors and bounded symbols. For the third, \(G_1\) has zero constant term at \(Q=P=0\), since it is the zero-average inverse of harmonic rotation applied to the polynomial \(K_1\) and its action cutoff is one there. Thus \(G_1^w\) tends to zero on a fixed finite set of \(X,\Pi\)-Hermite vectors. This follows by decomposing its symbol into first-order factors \(Q,P\) near the origin and using arbitrary-order elliptic exterior estimates on these fixed levels. The \(Q,P\) factors have norms \(O(\sqrt\epsilon)\) there, and the first Weyl product error is \(O(\epsilon)\). The inequality \(\|(\exp(iG_1^w)-1)v\|\le\|G_1^w v\|\) then gives the asserted norm convergence on the finite subspace.

For the same finite set, the exact evolved known Cook states, after return to the moving coordinates, differ from their leading product Hermite vectors with scalar phases by a quantity tending to zero. Within each resonant transverse energy block the Cook construction chooses an orthonormal basis. The finite reference space contains each selected block in full, so those leading vectors still span the reference space. Thus every bounded vector in the finite set has distance tending to zero from the moving-coordinate version of \(U(t,t_0)\mathcal C_j\). The bound is uniform on finite-dimensional unit balls, and the scalar phases preserve it. Applying this to the effective trajectory, then using \(J_s\to1\) and passing to its backward limit, proves membership in the closed space \(\mathcal C_j\). The argument requires no equality between the individual scalar effective phases and the previously used Cook phases. We have shown, in the physical chart at the reference reading, that every vector in the smaller product window has distance \(o(1)\) from the evolved Cook range, uniformly on its unit ball. This follows by (5) and the integrated residual bound, with the smaller and larger cutoffs fixed before \(s_0\to\infty\).

It remains to show that the smaller windows approximate every fixed outer datum. Let \(f\in\operatorname{ran}P_{\rm out}\) and \(u=U(t,t_0)f\). For each tolerance first take \(M\) fixed and large and replace \(u\) by
\[
                 u_M=\mathbf1_{\{D_h\le Mh\}}(\widetilde B_h)u .
\]
The error is small uniformly at sufficiently late times by the spectral tightness of the bounded-normal theorem. That theorem gives, on \(u_M\), upper bounds \(C(M+1)h\|f\|^2\) on the forms of \(h^3\operatorname{AW}(p_c)\) and of \(\operatorname{AW}(\min(1,\operatorname{dist}(hz,\mathcal W)^2))\). Choose fixed disjoint smooth phase-space cutoffs \(\chi_j(hz)^w\) supported near their respective centers, equal to one on smaller neighborhoods. The sum of these cutoff operators differs from identity on \(u_M\) by \(O_M(\sqrt h)\|f\|\). Indeed the complementary symbol vanishes near both wells, so its squared anti-Wick form is bounded by the distance observable just described. Comparing bounded-symbol Weyl products and the anti-Wick Gaussian gives an additional \(O(h^2)\|f\|^2\) in the squared norm.

In the physical ray chart near center \(j\), the squared energy of the normalized longitudinal variables and the physical transverse oscillator is bounded on \(\chi_j(hz)^w u_M\), uniformly in small \(h\) at fixed \(M\). To verify this, the normalized variables in (1) have physical expressions \(Q=\sqrt h(x-K/h)\), \(P=\eta-b\). The transverse oscillator \(L\) differs from a negative definite quadratic by a fixed affine change and scalar. In the scaled phase coordinates \(Z=hz\) the relevant positive symbol is bounded by a fixed multiple of
\[
   1+h^{-1}|v-K|^2+h^{-2}|n|^2
\]
on the fixed well neighborhood. There \(p_c(Z)\ge c|n|^2\), and the squared distance from \(Z\) to the centers controls \(|v-K|^2\). The anti-Wick bounds on \(u_M\) therefore give bounded expectation of this symbol times \(\chi_j^2\). For the Weyl product with the cutoff on both sides, the quadratic factors have coefficients of size at most \(O(h^{-2})\) in \(Z\), including their fixed derivatives on the compact support. The first product correction at parameter \(h^2\) costs only \(O(1)\) in norm, and higher remainders are bounded by the finite polynomial product and the compact composition expansion. The centered Gaussian comparison of the compact product has the same \(O(1)\) bound. This proves the normalized longitudinal oscillator-action and transverse occupation form bounds on the cut vectors in their respective moving coordinates. In particular no inversion of the coherent-state transform or uniform bound on the uncut state in a physical graph is used.

By the spectral theorem these two bounded expectations make the Hilbert norm outside a fixed upper bound on \(\epsilon N_\parallel\) and a fixed finite transverse spectral window small, with the bounds chosen depending on \(M,f\) and the tolerance. The projections commute since they act on separate factors. The transverse window is chosen as a union of complete eigenspaces of \(L\). After the fixed action normalization used in (1), the longitudinal window is precisely a smaller reference window at \(s_0=h^{-1}\). Thus, for every prescribed tolerance, all sufficiently late \(U(t,t_0)f\) are within that tolerance of a sum of vectors from the two smaller product windows, each returned to the physical representation of its own moving ray chart. The norms of these approximants are uniformly bounded by a constant times \(\|f\|\). Applying the uniform reference estimate already proved for each window gives
\[
                   \operatorname{dist}(f,\mathcal C)=0 .
\]
Here distance is unchanged under the actual strict unitary \(U(t,t_0)\), and the tolerance is arbitrary. The opposite inclusion was already known, hence
\[
                       \operatorname{ran}P_{\rm out}
                                      =\mathcal C_1\oplus\mathcal C_2 .
\]
The individual well projections agree with the projections onto \(\mathcal C_j\), since they are orthogonal, sum to \(P_{\rm out}\) and fix their corresponding Cook states. A residual kernel may still have all its outer-scale probability at zero. The result establishes completeness at the two outer wells, with a separate smaller-scale question for the full weak endpoint kernel.

## Replay

The standard-library diagnostic checks the pinned normal-bound and incoming-channel sources. Its exact rational fixtures verify the oscillator average, the longitudinal and transverse commutator equations, and the powers in the rescaled moving-coordinate residual. The operator proof above controls the full model on the growing reference subspaces.

```sh
python ch39-radiation-four-standing-outer-completeness.py \
  --normals ../radiation-four-standing-bounded-well-normals/README.md \
  --channels ../radiation-four-standing-incoming-channels/README.md
```
