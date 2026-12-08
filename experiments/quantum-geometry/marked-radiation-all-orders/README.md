# Formal unitarity and zero vacuum radius after Wick subtraction

Keep the marked radiation scalar cubic on the nonzero lattice modes of the flat three-torus. The free energy is \(H_0=d\Gamma(c|k|)\), \(c=1/\sqrt3\), and \(W=1+H_0\). Write \(V_R(t)=f(t)H_{3,R}(t)\), with real \(f\in C_c^\infty((0,\infty))\), and retain every interaction leg of radius at most \(R\). The second-order version of the prescription is the [exact scalar and quadratic subtraction](https://github.com/the-omega-institute/trureturing-experiments/blob/99c278b57a01f862f74a603dc020c2b4f59e0cbe/experiments/quantum-geometry/marked-radiation-weak-second-order/README.md).

At the end of the smooth switching window, an exact recursive subtraction of the lower Wick degrees gives a strong limit of every Taylor coefficient, and the series is unitary coefficient by coefficient on \(\mathcal H^\infty=\bigcap_{m\ge0}D(W^m)\). For every nonzero switching window the resulting vector series on the vacuum has zero radius of convergence in Fock norm.

## Exact lower-degree subtraction at each order

At finite mode cutoff work on algebraic Fock space, with exact creation and annihilation operators and their commutation relations. Expand the time ordered exponential of
\[
 -i\left(\lambda V_R(t)+\sum_{r\ge2}\lambda^r C_{r,R}(t)\right)
\]
as a formal series. Its formal logarithm \(\Omega_R\) is a Lie series. For example, at variable terminal time its differential form is obtained by inverting \((e^{\mathrm{ad}\,\Omega}-1)/\mathrm{ad}\,\Omega\). Order by order this gives finite linear combinations of nested commutators integrated over orderings of the vertex times. The finite-cutoff Wick coefficients preserve translation invariance and parity of Wick degree at each coupling order. The generator is formally anti-Hermitian so each coefficient of \(\Omega_R\) is skew for the Fock pairing.

At order \(r\ge2\), calculate the Magnus coefficient using only the already chosen corrections of order less than \(r\). Let \(B_{r,R}\) be its part of degree at most \(r\). Choose a real \(g_r\in C_c^\infty((0,\infty))\) of integral one and set \(C_{r,R}(t)=g_r(t)B_{r,R}/i\). This is Hermitian and enters the coefficient only as \(-i\int C_{r,R}=-B_{r,R}\). The choice subtracts the entire integrated lower-degree term, including its finite part.

The zero-contraction terms cancel in each Wick commutator. A nested Lie term at coupling order \(n\) with \(\ell\) vertices, of which \(q\) are counterterms, therefore has degree at most
\[
 \sum_{a=1}^{\ell}d_a-2(\ell-1)\le n+2-2q .
\]
Here an original vertex has \(d_a=3\) and order one, and a counterterm of order \(r\) has \(d_a\le r\). Each term has degree congruent to \(n\) modulo two. The only surviving part at each order is degree \(n+2\) from original cubic vertices, and it is independent of the profiles \(g_r\). This completes the induction on the subtraction.

## Highest-degree tree and graph estimates

Reaching degree \(n+2\) uses exactly one contraction at every binary commutator. Each such contraction joins two disjoint labeled vertex sets. The \(n-1\) edges form a tree on the \(n\) original cubic vertices. Removing an edge determines its momentum as the signed sum of the external legs on either shore, with opposite signs on the two shores. If that momentum is zero the term is absent. Otherwise it appears exactly at cutoffs containing each external and each forced internal radius. In particular, if the largest external radius is \(L\), then all internal radii are at most \(\lfloor(n+2)/2\rfloor L\). There are \(n+2\) exterior slots in total and either shore bounds the momentum on their shared edge.

Use input energy bins \([b,b+1)\) and signed energy-gap bins \([j,j+1)\). For fixed \(j\), input and output bin decompositions have at most two neighbors in each direction. Take the largest external radius at dyadic scale \(L\). Every active external leg occurs in input or output, hence \(L\lesssim1+b+|j|\). The marked scalar normalized vertex and its phase-stripped time derivatives on the compact switching support are \(O(L^{13/2})\). Each internal momentum is \(O_n(L)\), so the coefficient before time decay is \(O_n(L^{13n/2})\). A common translation of all the times is tangential to the ordering boundaries. The internal phases cancel, so integration by parts in the common time coordinate yields an extra factor \(O_{n,J}((1+|j|)^{-J})\) for every \(J\).

Signed momentum conservation leaves \(O_n(L^{3(n+1)})\) exterior tuples. Each normal-ordered monomial acts as a weighted partial shift of occupation states, with norm on input bin \(b\) at most \(O_n((1+b)^{(n+2)/2})\). The output energy weight costs at most \(O_m((1+b)^m(1+|j|)^m)\). Sum the dyadic scales up to \(O(1+b+|j|)\), then choose \(J\) large enough to sum over \(j\). This yields for \(n\ge2\) a cutoff-uniform bound and a strong graph limit
\[
 \Omega_{n,R}:D(W^{m+10n+4})\longrightarrow D(W^m),\qquad m\ge0.
\]
Indeed fixed finite occupation inputs have uniformly small high output tails in every output graph norm by the same gap decay. Below a fixed energy there are finitely many output states, and the tree coefficients eventually stabilize exactly. Density and the uniform graph estimates give convergence on each stated domain. For \(n=1\) the same output weighting in the established detuning-bin proof gives the sharper loss \(11/2\). [First-order energy estimate](https://github.com/the-omega-institute/trureturing-experiments/blob/5cd143a35c322b73ad5c9c8846a62b445b2ff39b/experiments/quantum-geometry/marked-radiation-optimal-energy/README.md)

Each term of the \(n\)th Dyson coefficient \(D_{n,R}\) is a composition of Magnus coefficients with orders summing to \(n\). The graph losses add, and each loss is at most \(12\) times its order. Convergence follows by inserting the inner limiting factors in succession and using the uniform outer graph estimates. Thus \(D_{n,R}\) converges strongly from \(D(W^{m+12n})\) to \(D(W^m)\), with constants allowed to depend on the order. On \(\mathcal H^\infty\) the limit operators preserve the core, and the skew relation for each \(\Omega_n\) passes to the limiting pairing. In the formal real variable \(\lambda\), the exponential of the resulting series satisfies \(U^*U=UU^*=I\) coefficient by coefficient on this core. This construction concerns the completed smooth window. Evolution across variable times and dynamical closure in the other constrained sectors remain open.

## Growth in a fixed three-mode output

Take a noncollinear triad \(\tau=(k_1,k_2,k_3)\) with \(k_1+k_2+k_3=0\). Let \(B\) denote its first-order triple-creation coefficient in \(\Omega_1\). To create \(3n\) particles from vacuum at Dyson order \(n\), every Magnus factor in a contributing term must have order one. A factor at order \(r>1\) changes the particle number by at most \(r+2<3r\). All \(n\) original factors must then act by triple creation.

Project onto the normalized occupation state with \(n\) bosons in each of the selected modes. Each triple must draw only from these three modes. For a zero-sum triple the multiplicities must all coincide since \(k_1,k_2\) are linearly independent and \(k_3=-k_1-k_2\). Each factor thus creates exactly one boson in each mode. The projected coefficient is
\[
 \frac{B^n}{n!}(n!)^{3/2}=B^n\sqrt{n!}.
\]
This equality holds for every cutoff containing the triad and passes to the strong limit. If \(B\ne0\), then \(\|D_n\Omega_{\mathrm{vac}}\|\ge |B|^n\sqrt{n!}\). No nonzero coupling lies inside the radius of convergence of the resulting vacuum power series. The argument leaves open nonanalytic constructions of the dynamics.

## A nonvanishing triple for every nonzero window

Choose the base triad \(\tau_0=(e_1,e_2,-e_1-e_2)\). The marked scalar vertex is rotationally invariant as a tensor contraction on a single triple. The following exact scale relation holds for its all-creation coefficient before the free phase:
\[
 A(r\tau_0,t)=r^{3/2}A(\tau_0,rt).
\]
For the simultaneous transformation \((k,t)\mapsto(rk,t/r)\), the background quantities \(a\), \(H\), \(h=H/a\), and \(V=a^3\) have scale weights \(-1,1,2,-3\). The shape has weight one and the linear trace and canonical logarithmic momentum both have weight zero. In the finite tensor jet of the constraint, a coefficient of metric degree \(\ell\) has weight \(\ell\). The Ricci term has two spatial derivatives and the curvature prefactor \(M_P^2a/2\) has weight \(-1\). The mixed momentum and trace terms of degree \(\ell\) have weight \(\ell-1\). For their quadratic kinetic term, the inverse volume gives weight three. In the pressure term, each degree-\(\ell\) coefficient of the full momentum source has weight \(\ell\), the inverse metric contributes its metric degree, and the factor \((\mathrm{enthalpy}\,a^2)^{-1}\) has weight one. Therefore each degree-\(\ell\) coefficient of the Hamiltonian constraint has weight \(\ell+1\). Dividing the residual by \(2h\) gives the claimed trace weight at degrees two and three. The conformal cubic is proportional to \(ah\) times the degree-three trace, of total weight three. The three oscillator denominators supply \(r^{-3/2}\). These rows give the relation above with all background normalization constants held fixed. [Full scalar trace and momentum row](https://github.com/the-omega-institute/trureturing-experiments/blob/b954957520092aaef66e47856612e039e71251f2/experiments/quantum-geometry/marked-radiation-nonplanar-symbol/README.md)

At fixed \(\tau_0\), these finite jet operations involve only Laurent powers of \(t\), including division by background monomials. The leading all-creation asymptotic of the scaled triangle, together with exact scaling, makes the largest Laurent power five and its coefficient \(a_5\) nonzero. Write \(A(\tau_0,t)=\sum_{j=j_0}^5 a_j t^j\). [All-creation asymptotic](https://github.com/the-omega-institute/trureturing-experiments/blob/29135e382103a7c8a287f68146d5adfd25edc82c/experiments/quantum-geometry/marked-radiation-dyson-vacuum/README.md)

For integers \(a,b\), the triple with first two legs \((a,b,0),(-b,a,0)\) is a rotation and dilation of \(\tau_0\) with \(r=\sqrt{a^2+b^2}\). Its sum frequency is \(r\omega_0\), where \(\omega_0=c(2+\sqrt2)\). Use \(\widehat h(z)=\int h(t)e^{izt}\,dt\) and \(s=\max(0,-j_0)\). If all these triples had zero integrated creation coefficient, then the entire function
\[
 F(z)=\sum_{j=j_0}^5 a_j\,\omega_0^{-j} z^{s+j}\widehat{(t^j f)}(z)
\]
would vanish at every \(r\omega_0\). This follows by substituting the scaling relation in the creation coefficient and multiplying its zero relation by \(z^s\). Compact support away from zero ensures the Fourier transforms are entire and of exponential type, with polynomial growth factors for \(F\).

Take \(N\le a\le2N\) and \(1\le b\le\lfloor\sqrt N\rfloor\). The squared radii from different \(a\)'s lie in disjoint intervals, and the \(b\)'s within each interval yield distinct frequencies. This gives at least a constant times \(N^{3/2}\) zeros in \(|z|\le3\omega_0N\). For a nonzero \(F\), divide out any finite order zero at the origin and apply Jensen's formula at radius twice the counting radius. The growth bound gives only \(O(N)\) zeros. Therefore \(F\equiv0\).

Fourier inversion would then give the differential equation
\[
 \sum_{j=j_0}^5 a_j\,\omega_0^{-j} i^{s+j}(t^j f)^{(s+j)}=0.
\]
Its highest derivative has coefficient \(a_5\omega_0^{-5}i^{s+5}t^5\), nonvanishing for all \(t>0\). The zero Cauchy data on a positive-time interval outside the support force \(f=0\) by uniqueness. Thus every nonzero window has at least one noncollinear triple with nonzero integrated creation coefficient, and the factorial lower bound applies.

## Exact replay

    python3 -B ch39-marked-radiation-all-orders.py

The script uses the Python standard library and the sibling [pinned second-order Wick algebra](https://github.com/the-omega-institute/trureturing-experiments/blob/99c278b57a01f862f74a603dc020c2b4f59e0cbe/experiments/quantum-geometry/marked-radiation-weak-second-order/ch39-marked-radiation-weak-second-order.py). The path to the pinned script can also be passed as the sole argument. The finite fixture uses two nonparallel zero-sum triples sharing a mode and two phases with Gaussian-rational weights. It recursively subtracts the lower Wick degrees through order five, compares independent direct exponential ladders with the Wick transfer, verifies both coefficientwise unitarity products, and checks the squared three-mode coefficient \(|B|^{2n}n!\) through order five.
