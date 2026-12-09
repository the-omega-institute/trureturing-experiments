# A common Schrödinger domain for the corrected transverse flow

Above one fixed spatial cutoff, the corrected linear transverse æther–mediator block of the marked radiation model has a self-adjoint time-dependent quadratic Hamiltonian on the common free reference operator domain. Its nonautonomous unitary evolution implements the classical symplectic flow. A finite interacting-mode approximation with the remaining free tail converges uniformly from the common graph norm to Fock space. [Research issue #2170](https://github.com/the-omega-institute/trureturing-experiments/issues/2170) · [Actual corrected transverse flow](https://github.com/the-omega-institute/trureturing-experiments/pull/2164)

## The corrected moving generator

Use the \(2\pi\)-periodic three-torus, the expanding marked radiation background, positive transverse speeds, and \(c_{13}=0\). Keep a fixed compact interval \(I\) of positive conformal times. Throughout this proof the linear transverse model includes both polarizations. For \(r=|k|\) above a fixed cutoff \(R_0\), the signed correction of the instantaneous normal chart gives the moving equation
\[
 z'_r=-i(r\mathsf C+D_r(t))z_r+E_r(t)\overline{z_r},\qquad
 \mathsf C=\operatorname{diag}(c_A,c_Y).
\]
Here \(D_r(t)\) is Hermitian, \(E_r(t)\) is complex symmetric, and uniformly on \(I\)
\[
 D_r,D_r'=O(1),\qquad E_r,E_r'=O(r^{-2}).
\]
The order-\(r^{-2}\) estimate includes the derivative of the signed correction and the residual pairing after the leading Sylvester cancellation. The underlying conformal coefficients are smooth on \(I\), so the bounds extend to the indicated time derivatives. The construction uses the gap between the frequency signs, including when speeds coincide. [Signed and higher-order transverse corrections](https://github.com/the-omega-institute/trureturing-experiments/pull/2123)

Let \({\cal F}\) be the bosonic Fock space of the retained modes in the common normalized coordinates. Set \(H_0=d\Gamma(r\mathsf C)\), \(N=d\Gamma(I)\), and \({\cal D}=D(H_0)\) with its graph norm. We use \(\hbar=1\). For a symmetric Hilbert–Schmidt matrix \(B\) over the retained modes, denote by \(Q(B)\) the operator that on finite particle vectors has pair expression
\[
 Q(B)=\tfrac12\sum_{ij}(B_{ij}a_i^\dagger a_j^\dagger
                            +\bar B_{ij}a_i a_j).
\]
The normally ordered Hamiltonian is
\[
 K(t)=H_0+d\Gamma(D(t))+Q(iE(t)).
\]
The sign follows from \(i[Q(B),a]=-iBa^\dagger\). Wick ordering sets the scalar vacuum expectation to zero at each time.

## Self-adjointness and the common operator domain

On the \(n\)-particle sector, the creation part before multiplication by \(1/2\) has norm at most \(\|B\|_{\mathrm{HS}}\sqrt{(n+1)(n+2)}\), by symmetrizing the tensor product of \(B\) and the sector vector. The adjoint annihilation bound uses \(\sqrt{n(n-1)}\). Hence \(Q(B)\) extends to \(D(N)\) with norm bounded by \(\|B\|_{\mathrm{HS}}\|(N+2)\psi\|\). Finite-support particle vectors give a core for the reference operator. The two bounds and the adjoint relation on that core give a symmetric perturbation on \({\cal D}\).

In three dimensions the sum of \(r^{-4}\) over \(r>R_0\) is \(O(R_0^{-1})\). Thus \(\|E(t)\|_{\mathrm{HS}}\le C R_0^{-1/2}\). Also \(N\le(c_{\min}R_0)^{-1}H_0\), with the same norm inequality since these operators commute, and the number perturbation is bounded by \(C N\) in operator norm on each particle sector. The combined bound is
\[
 \|(K(t)-H_0)\psi\|
 \le C(R_0^{-1}+R_0^{-3/2})\|H_0\psi\|
             +C R_0^{-1/2}\|\psi\|.
\]
The constants are uniform on \(I\). Choosing one \(R_0\) sufficiently large gives a relative bound strictly below one. Kato–Rellich gives a self-adjoint operator \(K(t)\) with domain exactly \({\cal D}\) for every \(t\in I\), with uniformly equivalent graph norms. Applying the same sector and tail estimates to the coefficients differentiated in time gives \(K\in C^1(I;{\cal B}({\cal D},{\cal F}))\). To see continuity in this graph-to-Fock norm, truncate the perturbations to finitely many modes. Their matrices and differentiated matrices are continuous, and the high-mode tails converge uniformly in that norm.

The common-domain case of Kato's evolution theorem now applies. Take \(A(t)=iK(t)\) on \({\cal D}\) and the isomorphism \(S(t)=\kappa+iK(t)\) from \({\cal D}\) to \({\cal F}\) for \(\kappa>0\). It is continuously differentiable in the graph norm, and similarity by \(S(t)\) leaves \(A(t)\) invariant. The family is stable because each \(K(t)\) is self-adjoint. The resulting evolution \(U(t,s)\) acts continuously on the graph domain and satisfies \(i\partial_t U(t,s)\psi=K(t)U(t,s)\psi\) in Fock norm for \(\psi\in{\cal D}\). Reversing the time interval gives the inverse evolution, so \(U(t,s)\) is unitary and maps \({\cal D}\) onto itself. The graph norm of the propagator is uniformly bounded on the compact slab, by the graph norm comparison and the bounded derivative of the similarity. [Kato, *Linear evolution equations of “hyperbolic” type*, Theorem 6.1 and Remark 6.2](https://ilorentz.org/beenakker/MO/Kato_1970.pdf#page=12)

## Finite interacting-mode approximation

For \(L>R_0\), retain \(D,E\) only at \(r\le L\), while keeping the free \(H_0\) at every mode. Call this Hamiltonian \(K_L(t)\). All domain and graph bounds above apply uniformly to \(K_L\). The number tail has operator graph bound \(O(L^{-1})\), using \(N_{>L}\le(c_{\min}L)^{-1}H_0\). The pair tail has graph-to-Fock bound \(O(L^{-1/2})\), including its constant term on the vacuum. Therefore
\[
 \sup_{t\in I}\|K_L(t)-K(t)\|_{{\cal B}({\cal D},{\cal F})}=O(L^{-1/2}).
\]
Duhamel's formula with the full domain-preserving evolution on the right gives
\[
 \sup_{s,t\in I}\|U_L(t,s)-U(t,s)\|_{{\cal B}({\cal D},{\cal F})}
       =O(L^{-1/2}).
\]
On every finite set of oscillator modes, the finite-interaction propagator gives the Weyl action of the corresponding exact corrected real ODE once the cutoff contains the set. It is the finite quadratic Schrödinger evolution tensor the free tail. Taking strong limits of \(U_L\) and their inverses proves the Weyl implementation for finitely supported Weyl tests. Density on the one-particle space and strong continuity of Weyl operators extend this to all Weyl tests. The argument also fixes the time-dependent implementer phase through the normally ordered generator.

## Including stable low modes

At the omitted nonzero modes \(r\le R_0\), use a fixed normalization of the original transverse covector coordinates. The quadratic Hamiltonian is
\[
 \tfrac12\left[|P-C(t)q|^2+
 q^{\mathsf T}\operatorname{diag}(r^2c_A^2+d/\eta^2,\,
                                  r^2c_Y^2+M^2\eta^2)q\right].
\]
If the two entries of this potential are positive at the retained low modes throughout \(I\), the full real quadratic form is uniformly positive in this fixed finite chart. The expanding radiation model with \(d\ge0\) and \(M^2\ge0\) satisfies the condition for every nonzero mode.

For a positive finite quadratic form, a Williamson transformation and its metaplectic implementer conjugate its Weyl quantization to a positive combination of oscillator number operators plus a scalar. The finitely many positive oscillator frequencies are bounded above and below on the compact interval. The linear changes of canonical variables and their inverses are bounded there. On the Schwartz core, transforming each original oscillator generator gives a quadratic polynomial whose graph norm is controlled by the transformed oscillator graph norm, and conversely. Closing the operators gives the fixed low-mode domain \(D(N_{\rm low})\) with uniform graph equivalence. The original finite coefficient matrices are smooth in time, so the low-mode operators are \(C^1\) on that domain. Wick ordering only changes their scalar term.

The high-mode operators have uniform lower bounds. The sector pair bound and \(2ab\le a^2+b^2\) bound the pair form by a multiple of \(\|E\|_{\mathrm{HS}}\langle N+2\rangle\), which is absorbed by the high free energy and a uniform constant. Shift the high and low operators by constants to make them positive. On the tensor product they strongly commute, and the graph norm of their sum is equivalent to the sum of the two graph norms. Thus the assembled operator has the common free reference domain for all nonzero modes under this finite positivity condition. The high-mode theorem covers general omitted finite sectors, which can be represented by their separate canonical propagators. The interacting marked constraint remains open.

## Replay

    python3 -B ch39-transverse-schrodinger-domain.py

The recorded replay used Python 3, NumPy 2.5.5, and SciPy 1.18.1. It checks the corrected moving coefficients in the actual radiation model, lattice annuli of the frequency sums, and the finite Fock pairing convention. The summation bounds and common domain follow from the analytic estimates.
