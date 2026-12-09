# Strong resolvent convergence for one transverse mediator row

For one strictly positive smooth spatial weight in the equal-time transverse mediator block, subtract the lowest energy of each radial cutoff. On the matched homogeneous Fock space the resulting operators converge in strong resolvent sense to the zero-infimum generator of the continuum quadratic flow. For a nonconstant weight the subtraction grows logarithmically. [Research issue #2046](https://github.com/the-omega-institute/trureturing-experiments/issues/2046) · [Pair kernel](https://github.com/the-omega-institute/trureturing-experiments/pull/2042)

## Embedded one-particle cutoffs

Let \(W\) be the diagonal matched frequency operator on the nonzero transverse modes, and let \(A,B\) be the number and pairing blocks of the normalized quadratic row. The positive weight gives \(mW\le A\le M W\) and a strict form lower bound for the full doubled block. The pair estimate gives bounded \(B\) and Hilbert–Schmidt \(W^{-1/2}B\overline W^{-1/2}\). These are the same hypotheses used for the continuum Bogoliubov diagonalization and the logarithmic cutoff energy. [Ground-energy bounds](https://github.com/the-omega-institute/trureturing-experiments/pull/2049)

Use finite projections \(P_R\) commuting with \(W\). They increase strongly to the identity. Allow a free exterior for the proof and set \(A_R=P_RAP_R+(1-P_R)W\), \(B_R=P_RB\overline P_R\), with the number operator specified by its form. All number and doubled forms have the same uniform lower and upper comparisons with \(W\). If \(D=W^{-1/2}AW^{-1/2}\), its padded compression is \(D_R=P_R D P_R+1-P_R\). It converges strongly to \(D\), with \(D_R^{-1}\) uniformly bounded and converging strongly to \(D^{-1}\). Multiplying by the compact \(W^{-1/2}\) on both sides gives \(A_R^{-1}\to A^{-1}\) in norm, and therefore strong resolvent convergence. The free number evolutions converge strongly, locally uniformly in time.

The normalized pair matrices \(G_R=A_R^{-1/2}B_R\overline A_R^{-1/2}\) converge in Hilbert–Schmidt norm. Indeed \(W^{-1/2}B_R\overline W^{-1/2}\) is the finite compression of a Hilbert–Schmidt matrix. The bounded exterior factors \(A_R^{-1/2}W^{1/2}\) converge strongly, first on finite-mode vectors by the norm convergence of inverse square roots and then by their uniform bound from the form comparison. The factor on the right is the conjugate of their adjoint. Left multiplication by strongly convergent bounded factors and right multiplication by their adjoints therefore converge on Hilbert–Schmidt matrices.

## The restricted symplectic flow

Write the doubled generator as \(D_R^0+E_R\), with \(D_R^0=\operatorname{diag}(A_R,-\overline A_R)\) and \(E_R\) having off-diagonal blocks \(B_R,-\overline B_R\). Denote the full and free evolutions under \(i(D_R^0+E_R)\) and \(iD_R^0\) by \(S_R(t),S_R^0(t)\). Bounded perturbation of the free evolution gives strong convergence of both evolutions and their adjoints, locally uniformly in time, since \(B_R\) and \(B_R^*\) converge strongly and are uniformly bounded. For example the Duhamel series converges uniformly in operator norm on compact time intervals, with each term converging strongly there.

In the joint left-right spectral variables \(a,b>0\) of \(A_R,\overline A_R\), define the symmetric Hilbert–Schmidt solution \(X_R\) of \(A_R X_R+X_R\overline A_R=B_R\) by multiplying \(G_R\) by \(\sqrt{ab}/(a+b)\). The multiplier is bounded by \(1/2\). These \(X_R\) converge in Hilbert–Schmidt norm. To verify this on a fixed Hilbert–Schmidt input, use the spectral variables \(x=1/a,y=1/b\). On any rectangle \(x,y\ge\epsilon>0\) the multiplier \(\sqrt{xy}/(x+y)\) has a continuous extension after multiplying by cutoffs near zero. The norm convergence of the two bounded inverse operators gives convergence of these continuous joint functions by polynomial approximation. The cutoffs near zero can be removed in the strong topology on Hilbert–Schmidt inputs because the two limiting inverses have no kernel. Boundedness of the multiplier and \(G_R\to G\) then give the claim.

With \(K_R\) having off-diagonal blocks \(X_R,\overline X_R\), the finite support of \(K_R\) gives \([D_R^0,K_R]=E_R\) on the free domain. Integrate the derivative of \(S_R^0(t-s)K_RS_R(s)\) to rewrite Duhamel's formula as
\[
 S_R(t)-S_R^0(t)=S_R^0(t)K_R-K_RS_R(t)
     +i\int_0^t S_R^0(t-s)K_R E_R S_R(s)\,ds .
\]
Strong convergence of the bounded factors and their adjoints, and Hilbert–Schmidt convergence of \(K_R\), give convergence of the right side in Hilbert–Schmidt norm, locally uniformly in \(t\). This in particular gives Hilbert–Schmidt convergence of the antilinear blocks \(q_R(t)\), starting at \(q_R(0)=0\). [Sylvester commutator method for implementability](https://arxiv.org/pdf/1608.03289#page=30)

## Fixing the phase by the ground energy

Let \(U_R(t)\) be the finite Fock implementation with its ground shifted to zero, tensored with the free exterior evolution, and let \(\mu_R\) be its vacuum spectral measure. The positive diagonalization gives a uniform Hilbert–Schmidt bound on the antilinear block of each diagonalizer, because the normalized pairing norm stays uniformly below one and \(\|G_R\|_{\rm HS}\) is bounded. The Gaussian overlap formula then gives a uniform \(\kappa>0\) with \(\mu_R(\{0\})\ge\kappa\). In fact the squared ground overlap is \(\det(1+v_R^*v_R)^{-1/2}\ge\exp(-\|v_R\|_{\rm HS}^2/2)\), where \(v_R\) is the antilinear block of the diagonalizer. [Implementable diagonalization](https://arxiv.org/pdf/1508.07321#page=7) · [Gaussian overlap formula](https://arxiv.org/pdf/1608.03289#page=22)

Put \(\phi_R(t)=\langle\Omega,U_R(t)\Omega\rangle\). The characteristic function of \(\mu_R*\widetilde\mu_R\), the law of the difference of two independent spectral samples, is
\[
 |\phi_R(t)|^2=\det(1+q_R(t)^*q_R(t))^{-1/2}.
\]
It converges uniformly on compact time intervals and the limit is continuous at zero. This uses Hilbert–Schmidt convergence of \(q_R\), hence trace-norm convergence of \(q_R^*q_R\). By the characteristic function continuity theorem the difference laws are tight. Since \(\mu_R\) is supported on \([0,\infty)\), a sample in the positive tail paired with the zero atom in the second sample gives
\[
 \kappa\,\mu_R((L,\infty))\le
        (\mu_R*\widetilde\mu_R)((L,\infty)).
\]
Thus the original spectral laws are tight as well. In particular this determines phases without assuming that the energy expectation of the old vacuum is finite.

Take any weakly convergent subsequence of \(\mu_R\). Its characteristic functions converge uniformly on compact time intervals. The limiting modulus is strictly positive there from the determinant formula. The natural implementers chosen with positive real vacuum overlaps converge strongly. To verify the latter, their squeezed vacuum parameters converge in Hilbert–Schmidt norm from the strong convergence of the linear blocks and adjoints and the Hilbert–Schmidt convergence of the antilinear blocks. The inverse linear blocks are uniformly bounded by the symplectic identities. The squeezed parameters have operator norms bounded by a common constant strictly less than one on compact time intervals by the uniform bound on the linear blocks. The normalized squeezed vectors are continuous in these parameters, by the convergent even-particle series and its determinant normalization. Applying the Weyl covariance identity to coherent vectors extends strong convergence from the vacuum to a dense set, locally uniformly in time. [Natural implementer and its vacuum amplitude](https://arxiv.org/pdf/1608.03289#page=22)

Multiplying these natural implementers by the phases \(\phi_R/|\phi_R|\) now gives strong convergence of the ground-shifted unitary groups along the subsequence. Convergence for both time signs and the original group law show that the limit is a strongly continuous unitary group implementing the continuum flow. Its generator is nonnegative, because the spectral measures of every vector are weak limits of positive-support spectral measures. The vacuum measure has an atom at zero by the closed-set inequality for weak convergence. Any two implementing groups differ only by a continuous scalar character by Fock irreducibility. Both generators have infimum zero, so the character is trivial. Therefore every subsequence has the same limit, and the full sequence converges strongly, locally uniformly in time. The generators converge in strong resolvent sense. Finally, the exterior free unitaries converge strongly to the identity since every finite-mode vector is eventually in their vacuum. Removing the padded exterior proves the same result for the original cutoffs.

This establishes a limit for one positive weight and one transverse quadratic block. A common operator realization of the full inhomogeneous marked constraints remains open.

## Replay

    python3 -B ch39-marked-mediator-resolvent.py

The shell control has \(n^2\) oscillators of frequency \(n\) and pairing coefficient \(\eta/n\) at each shell. Its bare energy shift per cutoff doubling approaches \(-\eta^2\log(2)/4\) while its shifted vacuum law retains a positive zero-energy atom and its off-diagonal flow has a finite Hilbert–Schmidt norm. The replay checks these statements in closed one-mode formulas. The proof for the physical Fourier pair kernel is the operator argument above.
