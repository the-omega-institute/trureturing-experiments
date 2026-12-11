# Point spectrum exclusion and scalar-charge spectral averaging

The exact charged reciprocal ordering in the homogeneous logarithmic chart has no eigenvalues at any fixed nonzero scalar charge. When the real scalar charge is quantized by a direct integral, the frozen Hamiltonian has purely absolutely continuous spectrum. The direct-integral proof uses a factorization of the difference quotient of the bounded reciprocal symbol.

## Fixed nonzero charge

At any fixed positive expanding reference reading use the established symbol
\[
 R=R_* e^q,\qquad
 b_J(q,P)=\left(1+h R+\frac{h Ca^2e^{P/R}}R+\frac{h C_s J^2}R\right)^{-1}.
\]
Here \(h,a,C,C_s,R_*,\hbar>0\), \(q,P\in\mathbb R\), \(J\in\mathbb R\), and the Hilbert space \(\mathscr H=L^2(\mathbb R,dq)\) carries the normalized oscillator coherent isometry \(\mathcal C_\hbar\). Define \(B_J=\mathcal C_\hbar^*b_J\mathcal C_\hbar\), \(K_J=B_J^{-1}-1\). The positive injective reciprocal and its spectral threshold have been proved in the previous experiment. [Charged homogeneous spectrum](https://github.com/the-omega-institute/trureturing-experiments/blob/714ee6467c75cbb43beae0460c9787dec2ede779/experiments/quantum-geometry/radiation-charged-reciprocal-spectrum/README.md)

Let \(A(q)=1+hR+h C_s J^2/R\) and \(X(q,P)=h Ca^2e^{P/R}/R\). For \(J\ne0\),
\[
 w_J(q,P)=-\partial_P b_J(q,P)
             =\frac{X}{R(A+X)^2}>0,\qquad
 w_J\le\frac1{4RA}\le\frac1{4h C_s J^2}.
\]
The first bound uses \(4AX\le(A+X)^2\). Let \(U_s f(q)=e^{-isq/\hbar}f(q)\). Covariance of the coherent transform gives \(U_s^*B_J U_s=\mathcal C_\hbar^*b_J(q,P-s)\mathcal C_\hbar\). The difference quotient therefore converges strongly to the bounded positive injective operator \(D_J=\mathcal C_\hbar^*w_J\mathcal C_\hbar\). Indeed the symbol quotient tends pointwise to \(w_J\), is bounded uniformly by the preceding derivative estimate, and one can apply dominated convergence to \(\mathcal C_\hbar f\) for any \(f\in\mathscr H\). The exact commutator relation on the whole Hilbert space is
\[
             (B_J U_s-U_s B_J)/s
                       =U_s(U_s^* B_J U_s-B_J)/s\ \longrightarrow D_J
                      \quad\text{strongly}.
\]
If \(B_J f=\lambda f\) for \(f\ne0\), self-adjointness implies that the expectation of the left side in \(f\) is zero for every \(s\ne0\). Its limit is \(\langle f,D_J f\rangle>0\), a contradiction. This proof uses no unbounded domain assumption on the putative eigenvector. As positive eigenvalues of the reciprocal and eigenvalues of the inverse Hamiltonian correspond, \(K_J\) has no eigenvalues. Together with the previous spectrum calculation, its spectrum is the continuous half-line \([E_{\rm gap}(J),\infty)\). The distinction between absolutely and singularly continuous parts of a fixed fiber is a further question.

## Quantized real scalar charge

Fourier transform in the real cyclic scalar variable gives the Hilbert space \(L^2(\mathbb R,dJ;\mathscr H)\). The frozen reciprocal \(B=\int^\oplus B_J\,dJ\) is a bounded injective positive operator. The frozen Hamiltonian is its self-adjoint spectral inverse \(K=B^{-1}-1\). Decompose the real-charge space by the sign of \(J\); the null set \(J=0\) has no Hilbert-space component. On each half transform to \(u=J^2\in(0,\infty)\). The change of variable is unitary with density absorbed into the vector by the square root of \(1/(2\sqrt u)\). Since \(B_J\) depends on \(J^2\), both components are the same operator
\[
 (B f)(u)=\mathcal C_\hbar^* b_u\,\mathcal C_\hbar f(u),\qquad
 b_u(z)=\frac1{c(z)+u\,\alpha(z)},\qquad
 \alpha(z)=\frac{h C_s}{R(q)}>0,\quad
 c(z)=1+hR(q)+hCa^2e^{P/R(q)}/R(q)>0 .
\]
Here \(z=(q,P)\) and the coherent range space is \(\mathscr Z=L^2(\mathbb R^2,dq\,dP/(2\pi\hbar))\).

Restrict first to any finite open interval \(I\) with closure in \((0,\infty)\). This direct-integral subspace reduces \(B\). Define the bounded multiplication operators \(F_u=\sqrt{\alpha}\,b_u\) on \(\mathscr Z\). If \(u_0=\inf I>0\), then
\[
 \|F_u\|^2\le\sup_{\alpha>0}\frac{\alpha}{(1+u_0\alpha)^2}
                     =\frac1{4u_0}.
\]
Their strong measurability follows from the explicit symbols. In what follows \(T:L^2(I;\mathscr H)\to\mathscr Z\) denotes the bounded Bochner integration operator
\[
                    T f=\int_I F_u\mathcal C_\hbar f(u)\,du .
\]
Cauchy–Schwarz bounds its norm by \(\sqrt{|I|/(4u_0)}\).

Let \(H_I\) be the compression to \(I\) of the Hilbert transform of the real line, acting in the \(u\) variable and tensored with the identity of \(\mathscr H\). Use the Hilbert transform convention
\[
 (H g)(u)=\frac1\pi\operatorname{p.v.}\int_{\mathbb R}\frac{g(v)}{u-v}\,dv.
\]
Its Fourier multiplier is \(-i\operatorname{sgn}(k)\). Thus \(H_I\) is bounded and skew-adjoint, and \(A_I=iH_I\) is bounded self-adjoint. The reciprocal difference quotient is exactly
\[
 \frac{b_u(z)-b_v(z)}{u-v}=-\alpha(z)b_u(z)b_v(z)=-F_u(z)F_v(z).
 \tag{1}
\]
Consequently the bounded commutator identity on the restricted direct integral is
\[
                       i[B,A_I]=\frac1\pi T^*T .
 \tag{2}
\]
For a justification, truncate the Hilbert kernel at \(|u-v|>\varepsilon\). These truncated Hilbert transforms converge strongly by the Fourier multiplier formula and are uniformly bounded. In the commutator the difference quotient after cancellation is the uniformly bounded operator kernel \(-\mathcal C_\hbar^* F_uF_v\mathcal C_\hbar\). The discarded strip tends to zero in operator norm by its width bound and the Schur test. The remaining integral kernel is precisely that of \(-T^*T/\pi\). Since \(i[B,iH_I]=-[B,H_I]\), the sign in (2) is positive.

For every measurable subset \(E\subset I\) let \(M_E\) be the multiplication projection in \(u\). It commutes with \(B\). The bounded self-adjoint operator \(A_E=M_E A_I M_E\) then satisfies
\[
                 i[B,A_E]=\frac1\pi (T M_E)^*(T M_E).
 \tag{3}
\]
By the bounded Putnam–Kato positive commutator theorem, the closure of the range of each positive commutator is contained in the absolutely continuous subspace of \(B\). [Putnam's commutator theorem](https://doi.org/10.1007/BF02545787), [Direct integrals and spectral averaging, Proposition 2.3](https://arxiv.org/abs/1011.1920)

If \(f\) lies in the singular spectral subspace, it is orthogonal to these ranges. Hence \(T M_E f=0\) for every \(E\). In particular for intervals with rational endpoints the Bochner integrals of \(F_u\mathcal C_\hbar f(u)\) vanish. Pairing with a countable dense set of vectors in the separable space \(\mathscr Z\) and using uniqueness of the indefinite integral gives \(F_u\mathcal C_\hbar f(u)=0\) for almost every \(u\). Since \(F_u(z)>0\) everywhere and \(\mathcal C_\hbar\) is isometric, \(f(u)=0\) almost everywhere. The singular subspace on \(I\) is therefore zero.

Countably many disjoint bounded intervals with positive left endpoints cover \((0,\infty)\) up to a null set. Their reducing subspaces give a direct sum of absolutely continuous restrictions, so the whole \(B\) is purely absolutely continuous, including both signs of \(J\). As the scalar spectral map \(b\mapsto b^{-1}-1\) is a smooth diffeomorphism on \((0,1)\), the spectral measures of \(K\) are absolutely continuous as well. The reciprocal is injective and has zero point mass at \(b=0\), and it has no mass at \(b=1\) by absolute continuity.

The joint spectrum of \(K\) is \([0,\infty)\). For every \(\lambda\in(0,1)\) the previously determined reciprocal fiber spectrum contains \(\lambda\) at all sufficiently small nonzero charges, because its upper edge tends to one. On a charge interval of positive measure, every spectral neighborhood of \(\lambda\) thus has a nonzero fiber projection. The measurable family of projections gives a nonzero joint projection, as follows by testing a countable dense set of normalized fiber vectors over that interval. Hence \(\lambda\in\sigma(B)\). Positivity and \(B\le1\) give the reverse containment and closedness supplies zero and one. The inverse spectral map gives the claimed joint Hamiltonian spectrum.

This absolute continuity is a frozen-in-time operator result for the real scalar direct integral in the logarithmic reciprocal ordering. In the discrete charge representation of a periodic scalar variable the charge averaging argument is unavailable. In the present continuous charge representation the proof permits arbitrary joint scalar and geometry states, including charge-dependent geometry vectors.

## Replay

The companion verifies the pinned charged-spectrum source, fixed-charge derivative bound, difference quotient and positive Gram factorization on finite quadrature matrices for the scalar-charge integration. The bounded Hilbert-transform and direct-integral arguments establish the full infinite-dimensional conclusion above.

~~~sh
python3 -B ch39-radiation-charged-reciprocal-continuity.py
~~~
