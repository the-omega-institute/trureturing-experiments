# Unitary conformal-time evolution of the quartic radiation triad

Fix an oriented noncollinear traveling-wave triad \(k_1+k_2+k_3=0\) of the marked scalar radiation model, a sufficiently large simultaneous lattice dilation \(L\), and a compact interval \(I\Subset(0,\infty)\) of conformal time since the bang. Retain these three spatial modes and the genuine Hamiltonian terms through fourth degree in the same pure Wick ordering. Let \(\lambda\in\mathbb R\setminus\{0\}\) be fixed. The coefficients are the actual evolving background coefficients. The confining quartic is present throughout the interval. [Quartic confinement of the frozen triad](https://github.com/the-omega-institute/trureturing-experiments/pull/2266)

In this model the occupation-cutoff unitaries converge strongly and uniformly in both endpoints in \(I\) to a unitary propagator. The limit preserves \(D(n^2)\) and solves the Schrödinger equation there. The convergence rate on that domain is \(O(K^{-1/2})\) in the maximum occupation \(K\). The weak-coupling propagators converge strongly to the free propagator, uniformly in those times.

## The time-dependent Jacobi domain

In the \(e_n=|n,n,n\rangle\) sector use the fixed canonical oscillator letters of the linear scalar chart. With \(e_{-1}=0\),
\[
 H_\lambda(t)e_n
   =\big[\nu_L n+\lambda^2(\alpha_L(t)n^2+\beta_L(t)n)\big]e_n
     +\lambda B_L(t)(n+1)^{3/2}e_{n+1}
     +\lambda\overline{B_L(t)}n^{3/2}e_{n-1}.
\]
The three free scalar frequencies sum to the positive constant \(\nu_L=c L\sum_a |k_a|\). The cubic \(B_L(t)\) can be complex. Its phase can vary with time and is kept in the shift. The two quartic coefficients are real. The selection rules giving this band structure are conservation of signed spatial momentum for the three modes and the pure Wick degree. The leading mixed-pair quartic coefficients are positive multiples of \(t^{10}L^{12}\). Their uniform \(O_I(L^{11})\) lower-order terms and the subleading self-pair terms imply \(\inf_{t\in I}\alpha_L(t)>0\) for sufficiently large \(L\). The finite coefficient formulas are smooth on \(I\). [Exact scalar quartic and its leading mixed pair](https://github.com/the-omega-institute/trureturing-experiments/blob/3d58ac4e2c2a1eed443b9520050635df0dd8044a/experiments/quantum-geometry/marked-radiation-quartic-wick/README.md)

Write \(D(t)\) for this full diagonal and \(V(t)\) for the two shifts. Set \(P_K=\mathbf 1_{n\le K}\) and \(H_K(t)=D(t)+P_KV(t)P_K\) on \(\ell^2\). This choice pads the cutoff system by its exact diagonal on the unused tail. It leaves the time evolution inside \(P_K\ell^2\) equal to the hard occupation cutoff. All these operators and the full one have common domain \(D(n^2)\). Indeed the coefficient of \(n^2\) is uniformly positive on \(I\) at the fixed nonzero \(\lambda\), and the shifts have order \(n^{3/2}\). For any \(\epsilon>0\) the norm of either shift on a sequence is bounded by \(\epsilon\|n^2u\|+C_\epsilon\|u\|\), uniformly in its compression and \(t\). The diagonals are self-adjoint, so the relative bound zero gives self-adjointness and the finite occupation span is a core. The same estimates, or the scalar nearest-neighbor form estimate, give a uniform lower bound across \(K\) and \(t\in I\). Choose a real shift \(C>0\) so \(A_K(t)=H_K(t)+C\ge1\), with \(A(t)=H_\lambda(t)+C\) as well.

With \(W=1+n\), the norms \(\|A_K(t)u\|\) and \(\|W^2u\|\) are uniformly equivalent on \(I\), including the full operator. For the lower comparison first estimate \(\|W^2u\|\) by \(\|D(t)u\|+\|u\|\). Then absorb the small relative bound of the shift and use \(\|A_K(t)u\|\ge\|u\|\). The upper comparison is immediate from the polynomial orders. Time derivatives \(H_K'(t)\) are bounded uniformly as operators from \(D(W^2)\) to \(\ell^2\), by the smooth coefficient formulas and the same weight estimates. Thus \(\|H_K'(t)A_K(t)^{-1}\|\le C_I\). The constants here can depend on \(L,\lambda,I\).

## Uniform graph control and cutoff convergence

Let \(U_K(t,s)\) be the finite-dimensional propagator on \(P_K\ell^2\) plus the explicit diagonal phases on the rest. For finite initial data \(\psi\) the support of the resulting vector stays finite. Differentiate \(A_K(t)U_K(t,s)\psi\). The contribution of \(-iH_K(t)\) is skew in its norm derivative because \(A_K(t)\) commutes with \(H_K(t)\) at that time. The derivative of \(A_K(t)\) gives
\[
 \|A_K(t)U_K(t,s)\psi\|\le e^{C_I|t-s|}\|A_K(s)\psi\|.
\]
Approximation by finite vectors extends this graph estimate to \(D(W^2)\).

If \(K'\ge K\), then \(H_{K'}-H_K\) consists of weighted shifts supported at occupations at least \(K\). Its \(D(W^2)\to\ell^2\) norm is \(O_I((K+1)^{-1/2})\), since its off-diagonal weights grow as \(n^{3/2}\). Duhamel's formula for the two padded finite propagators, followed by the uniform graph estimate, gives
\[
 \sup_{t,s\in I}\|(U_{K'}(t,s)-U_K(t,s))\psi\|
   \le C_I(K+1)^{-1/2}\|W^2\psi\|.
\]
It applies with time reversed as well. Density and the unitary bounds yield strong uniform convergence for every \(\psi\in\ell^2\), and the composition and inverse identities pass to the limit. The limiting \(U(t,s)\) is unitary.

For \(\psi\in D(W^2)\), weak compactness on that graph yields \(U(t,s)\psi\in D(W^2)\) and
\[
 \|A(t)U(t,s)\psi\|\le e^{C_I|t-s|}\|A(s)\psi\|.
\]
In passing this bound use finite occupation tests: \(A_K(t)\) agrees with \(A(t)\) on any fixed finite test for all sufficiently large \(K\). The limiting graph vectors are therefore uniquely identified against those tests. As \(t\to s\), \(A(s)U(t,s)\psi\) converges weakly to \(A(s)\psi\). Its limsup norm is no greater than the same value, by this estimate and continuity of \(A(t)-A(s)\) as a map from \(D(W^2)\) to \(\ell^2\). It follows that the convergence holds in graph norm. The composition identity gives strong graph continuity at every time. Pairing the finite Schrödinger equations with finite tests and passing to the strong limit then gives the integral equation for \(U\), since \(H_\lambda(t)U(t,s)\psi\) is strongly continuous. Differentiation gives the strong Schrödinger equation for \(\psi\in D(W^2)\). The same equation and conservation of inner products show uniqueness among propagators with this domain property.

## Weak-coupling comparison

At \(\lambda=0\), \(U_0(t,s)=\exp[-i(t-s)\nu_L n]\) preserves all the number-operator graph norms. For \(\psi\in D(W^2)\), Duhamel's formula comparing the limiting \(U_\lambda\) with \(U_0\) gives
\[
 \sup_{t,s\in I}\|(U_\lambda(t,s)-U_0(t,s))\psi\|
 \le C_{I,L}\bigl(|\lambda|\|W^{3/2}\psi\|
                      +\lambda^2\|W^2\psi\|\bigr).
\]
The bound uses the free evolution on the factor acted on by \(H_\lambda-H_0\), so \(C_{I,L}\) needs no uniform graph bound for the interacting domain as \(\lambda\to0\). Density extends the uniform strong weak-coupling limit to all initial vectors. This is a nonperturbative occupation limit for the retained time-dependent triad through fourth degree. If the quartic confinement is switched to zero inside the interval the common-domain estimate requires further work. Removing the spatial mode cutoff for the interacting field remains open.

## Replay

    python3 -B ch39-radiation-triad-propagator.py

The replay uses NumPy, SciPy and mpmath and checks the SHA-256 digests of two sibling experiment scripts. For a standalone copy, pass the paths to the [nonplanar scalar tensor script](https://github.com/the-omega-institute/trureturing-experiments/blob/b954957520092aaef66e47856612e039e71251f2/experiments/quantum-geometry/marked-radiation-nonplanar-symbol/ch39-marked-radiation-nonplanar-symbol.py) and the [quartic tensor script](https://github.com/the-omega-institute/trureturing-experiments/blob/3d58ac4e2c2a1eed443b9520050635df0dd8044a/experiments/quantum-geometry/marked-radiation-quartic-wick/ch39-marked-radiation-quartic-wick.py), in that order.

The script reconstructs the full time-dependent finite-dilation coefficients for an equilateral triad. Three held-out time points verify the Laurent interpolation. It propagates with a tridiagonal action on ([0.75,1.25]). Raising the cutoff from 32 to 48 changes the test output vector by (1.12	imes10^{-9}). Composition and reversal errors are below (4.8	imes10^{-12}). The centered weak-coupling derivative agrees with an independent Duhamel quadrature within (0.094%) relative.
