# A self-adjoint generator for finitely many spacetime transverse corrections

Choose finitely many trace momenta of the marked density and prescribe their first quadratic corrections from the spacetime-smeared transverse block. The corrected Gaussian admits a self-adjoint cubic generator for these data, with the whole transverse Fourier lattice retained above one fixed low-mode cutoff. Conjugating the linear trace momenta by this generator gives an exactly strongly commuting family. The construction realizes the prescribed first corrections. The higher coefficients are those of the conjugation. [Research issue #2093](https://github.com/the-omega-institute/trureturing-experiments/issues/2093) · [Spacetime pair estimates](https://github.com/the-omega-institute/trureturing-experiments/pull/2096)

## Signed spacetime quadratic operators

Work in units \(\hbar=1\) with the corrected initial transverse Fock representation. Fix real smooth spacetime tests \(F_1,\ldots,F_m\) with compact time support in the interior of the expanding interval. For a real coefficient vector \(q\in\mathbb R^m\), use \(F(q)=\sum_i q_i F_i\). Uniform positivity of this linear combination is unnecessary for the following operator construction. Write \(A(q),B(q)\) for its one-particle number and symmetric pair matrices in the corrected modes. The normal-ordering scalar is fixed by that vacuum. The number matrix is Hermitian with Fourier entries bounded by \(C_N\langle k-l\rangle^{-N}\langle k\rangle\) for every \(N\), and \(B(q)\) is Hilbert–Schmidt. In the pair estimate the conjugate index is identified by momentum reversal, as in the transverse calculation. Both matrices are linear in \(q\). Compressing to an original fixed high-mode sector preserves these bounds.

On finite Fourier vectors the number matrix is essentially self-adjoint. For a proof, use diagonal cutoff functions \(\chi_R(k)=\chi(\langle k\rangle/R)\), where \(\chi=1\) on \([0,1]\), is zero above \(2\), and is Lipschitz. The matrix \([A(q),\chi_R]\) has uniformly bounded norm by the Schur test. For \(\langle k\rangle\le3R\), the extra factor \(|\chi_R(l)-\chi_R(k)|\langle k\rangle\) is at most \(C|k-l|\). For \(\langle k\rangle>3R\), a nonzero difference requires \(\langle l\rangle<2R\) and hence \(|k-l|\ge\langle k\rangle/3\). Both cases absorb the factor into the off-diagonal decay. These commutators tend strongly to zero, first on finite Fourier vectors by strong convergence of the cutoffs and then by uniform boundedness. For any \(\psi\in\operatorname{Dom}A(q)^*\), the finite Fourier vector \(\chi_R\psi\) satisfies
\[
 A(q)\chi_R\psi=\chi_R A(q)^*\psi+[A(q),\chi_R]\psi
\]
by testing against finite Fourier vectors. Thus \(\chi_R\psi\to\psi\) in the adjoint graph norm, proving essential self-adjointness. We use the self-adjoint closure in the one-particle number evolution.

Use the algebraic Fock domain consisting of finite-particle vectors with finite Fourier support. On it the normal-ordered action is
\[
 H(q)=d\Gamma(A(q))+\tfrac12\bigl(a^\dagger(B(q))+a(B(q))\bigr),
 \qquad a^\dagger(B)=\sum_{j,l}B_{jl}a_j^\dagger a_l^\dagger .
\]
This action is also essentially self-adjoint. The number block is self-adjoint on each particle sector and has the finite Fourier tensors as a core, by the joint functional calculus on the finitely many tensor slots. From the \(n\)-particle sector to the \(n+2\) sector the pair term has norm at most \(\sqrt{(n+1)(n+2)}\|B(q)\|_{\rm HS}/2\), by symmetric tensor multiplication. The reverse block is its adjoint.

For \(\psi\in\operatorname{Dom}H(q)^*\), testing one sector at a time shows that each \(\psi_n\) belongs to the domain of its number block, since only two bounded neighboring pair blocks enter that sector. Let \(\chi(N/R)\) cut off particle number. A vector supported in finitely many sectors and lying in the number domains can be approximated in the full graph by finite Fourier tensors in those sectors. Thus \(\chi(N/R)\psi\) is in the minimal closed domain. The commutator with this cutoff uses only the pair blocks, their factor at most linear in \(n\), and a cutoff difference bounded by \(C/R\) near the moving particle boundary. Its norm is uniformly bounded and it tends strongly to zero on the Fock space. The sector version of the displayed adjoint identity then approximates every adjoint graph vector, proving essential self-adjointness. This argument works for every signed \(q\) and every radial Fourier compression.

The self-adjoint closures \(H(q)\) depend continuously on \(q\) in strong resolvent sense. Each has the same algebraic core, on which the action is linear in \(q\). Convergence on this core proves strong resolvent convergence, since the vectors \((H(q)-z)\phi\) from the core are dense for nonreal \(z\), and the resolvents are uniformly bounded there. The Fourier-compressed \(H_R(q)\), acting with the identity on the outside Fock tensor factor, likewise converge in strong resolvent sense for fixed \(q\). The number part converges on finite Fourier tensors by the matrix bound, and \(P_RB(q)\overline P_R\to B(q)\) in Hilbert–Schmidt norm controls the creation and annihilation actions on every fixed particle sector. These facts establish the operator limits without choosing separate ground-energy constants for different \(q\).

## The trace generator and strong commutation

Use \(\mathcal H=L^2(\mathbb R^m,dq;\mathcal F)\), with the transverse Fock fiber \(\mathcal F\) and initially commuting momenta \(P_i=-i\partial_{q_i}\). The canonical finite trace Weyl representation can equivalently be written in Gaussian coordinates after the standard unitary density change. The fiber unitaries \(e^{-isH(q)}\) are strongly measurable in \(q\) by the strong resolvent continuity. Their direct integral is a strongly continuous unitary group by dominated convergence. Write it as \(U_s=e^{-isG}\) for its self-adjoint generator. The same construction for \(H_R(q)\) yields \(U_{R,s}\), with \(U_{R,s}\to U_s\) strongly for each \(s\).

On a compactly supported smooth trace function with values in the algebraic Fock domain, \(G\) acts by the linear fiber expression \(H(q)\). Both compositions in the commutator with \(P_i\) exist there. Differentiating the linear expression gives
\[
 [G,P_i]\phi=iH(e_i)\phi ,
\]
where \(e_i\) is the \(i\)-th real coordinate vector. Thus the self-adjoint generator gives the intended cubic row correction. Define \(C_i(s)=U_sP_i U_s^*\) by unitary conjugation. These are self-adjoint and their spectral projections commute because those of the \(P_i\) do. The exact comparison at first order can be made with bounded Weyl translations. If \(T_v=e^{i v\cdot P}\), then \(T_v\phi(q)=\phi(q+v)\) and \([G,T_v]\phi=-H(v)T_v\phi\) on the algebraic product domain. This yields the strong derivative there
\[
 \left.\frac{d}{ds}\bigl(U_s T_v U_s^*\bigr)\phi\right|_{s=0}
    =iH(v)T_v\phi .
\]
No assertion about a fixed operator domain for \(C_i(s)\) is needed for this derivative. The radial conjugations of \(P_i\) converge in strong resolvent sense for fixed \(s\), since both signs of \(U_{R,s}\) converge strongly and the resolvent of \(P_i\) is bounded. Joint spectral measures and any averaging carried out by them are the unitary images of the original finite trace measures.

This is an operator realization for a specified transverse spacetime correction and a finite set of retained trace momenta. A joint realization of the coupled nonlinear density and of all trace rows in the continuum remains open.

## Replay

    python3 -B ch39-spacetime-cubic-closure.py

The rational replay uses two noncommuting oscillator quadratics on a finite particle cutoff. It verifies the first cubic commutator, the failure of the bare sum of linear and quadratic rows at the next order, and the cancellation after conjugation through several orders of its exact formal expansion. The operator argument above handles the full high-mode transverse Fock factor.
