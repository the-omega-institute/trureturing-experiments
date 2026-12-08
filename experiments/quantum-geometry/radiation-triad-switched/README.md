# Unitary occupation limits at the switching endpoints of a radiation triad

Fix an oriented noncollinear traveling scalar triad in the marked ADM radiation model, a compact conformal-time interval \(I=[a,b]\Subset(0,\infty)\), and a nonzero real coupling \(\lambda\). Dilate the three wave vectors together by a sufficiently large fixed integer. On the sector \(e_n=|n,n,n\rangle\), retain the genuine conformal Hamiltonian through quartic order, with the quartic in pure degree-four Wick ordering. Let \(f\) be a nonnegative smooth envelope, positive in \((a,b)\), zero at \(a,b\), and monotone toward zero near each endpoint. Multiply the cubic by \(f\), and the quartic by \(f^2\). Smooth envelopes flat at the endpoints satisfy these conditions if they have the stated local monotonicity. [Switched-triad question](https://github.com/the-omega-institute/trureturing-experiments/issues/2270) · [Time evolution with strictly positive confinement](https://github.com/the-omega-institute/trureturing-experiments/blob/5ab3d5ffebae34a7b01a65c7f6425f7eddcccd66/experiments/quantum-geometry/radiation-triad-propagator/README.md)

The hard occupation-cutoff propagators converge strongly and uniformly for both endpoints in \(I\). The limit has unitary endpoint maps and agrees in the interior with the common-domain Schrödinger evolution. The proof uses an occupation-tail estimate in the direction of decreasing confinement.

## Directed energy bound

Put \(x(t)=|\lambda| f(t)\), and absorb the sign of \(\lambda\) in the complex cubic coefficient \(B(t)\). Use the Jacobi Hamiltonian
\[
 H(t)=\nu n+x(t)J_{B(t)}+x(t)^2\bigl(\alpha(t)n^2+\beta(t)n\bigr),\qquad
 J_B e_n=B(n+1)^{3/2}e_{n+1}+\overline B n^{3/2}e_{n-1}.
\]
The free coefficient \(\nu\) is positive and constant. At sufficiently large dilation, \(\alpha\) has a positive lower bound and \(\alpha\nu\ge4|B|^2\) uniformly on \(I\). This follows from the leading quartic-to-cubic ratio of at least \(8\), with the remainders uniform on a compact positive-time interval. The coefficients and their time derivatives are bounded for the fixed dilation. Use \(H_K(t)\) with only its off-diagonal truncated to the occupations \(0,\ldots,K\); the padded tail has the exact diagonal. [Uniform quartic coefficient comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/8fe44beb9ac734ddff71ab2974b6952664b45d57/experiments/quantum-geometry/radiation-triad-quartic-stability/README.md)

For every finite vector the absolute off-diagonal quadratic form is bounded by the expectation of \(|B|\big((n+1)^{3/2}+n^{3/2}\big)\). The row sum is \(2|B|n^{3/2}+O(|B|\sqrt{1+n})\). Near either endpoint, with \(x\) sufficiently small, a fixed \(C>0\) and \(c>0\) give the two form inequalities
\[
 H_K+C \ \ge\ c(1+n+x^2 n^2),\qquad
 p(H_K+C)+x\partial_x H_K\ \ge\ 0,\qquad p=\tfrac12 .
\]
Here \(\partial_x\) freezes the background coefficients. For the second inequality, the leading lower diagonal is
\[
 p\nu n-2(p+1)|B|xn^{3/2}+(p+2)\alpha x^2n^2 .
\]
As a quadratic in \(\sqrt n\) and \(xn\), it has a positive margin because \((p+1)^2|B|^2<p(p+2)\nu\alpha\), with a uniform lower bound on \(\alpha\) and the displayed ratio. The leading terms of the first inequality have the same margin by \(|B|^2<\nu\alpha\). In either inequality \(x^2\beta n\) is absorbed into the linear part by taking \(x\) small. The \(O(x\sqrt{1+n})\) row error is absorbed into a remaining positive linear part and a constant using the square inequality. Truncating the shifts only improves these estimates. The derivative with respect to the smooth background coefficients at fixed \(x\) satisfies \(|\langle u,(\partial_t H_K)_{x}u\rangle|\le C_1\langle u,(H_K+C)u\rangle\). Its terms of orders \(x n^{3/2}\) and \(x^2 n^2\) are bounded by the first form.

Fix an interior anchor \(s_*\) and a finite initial sequence. For the finite-cutoff evolving vector \(u_K\), parameterize a small end interval by \(\tau\) increasing toward the endpoint. Then \(x'(\tau)\le0\). Reversing physical time reverses the sign of the generator in the state equation, while the expectation of the instantaneous Hamiltonian still differentiates only through its coefficients. Thus \(E_K=\langle u_K,(H_K+C)u_K\rangle\) obeys
\[
 E_K'\le (C_1-p x'/x)E_K .
\]
The interior common graph estimate gives bounded energy at a fixed first time of this end interval, uniformly in \(K\). Multiplying by \(x^p\) and integrating gives \(E_K\le C_2 x^{-1/2}\), with a constant independent of \(K\). Hence at time \(t\) near the endpoint, the part of \(u_K(t)\) above \(m(t)=\lfloor x(t)^{-3/5}\rfloor\) has norm \(O(x(t)^{1/20})\), by the linear lower bound for the number operator.

## Comparing with free motion close to the endpoint

Let \(U_K\) be the padded propagator and \(U_0\) the free one. Pick \(t\) near an endpoint and let \(v\) be between \(t\) and the endpoint, including the endpoint. The free evolution preserves a sequence supported up to \(m(t)\). Applying Duhamel on this part with the free factor on the right costs at most
\[
 C|v-t|\left[x(t)(m(t)+1)^{3/2}+x(t)^2(m(t)+1)^2\right].
\]
This uses monotonicity, so \(x\le x(t)\) between these times. The cost tends to zero since the two powers of \(x(t)\) are \(1/10\) and \(4/5\). The other part costs at most twice its norm by unitarity. Accordingly,
\[
 U_K(v,s_*)\psi-U_0(v,t)U_K(t,s_*)\psi\ \longrightarrow\ 0
\]
as \(t\) approaches the endpoint, uniformly in \(K\) and in \(v\) between \(t\) and the endpoint, for the fixed finite input \(\psi\).

For the inverse anchor map, apply the same Duhamel estimate to \(U_K(t,v)\) on a fixed finitely supported test \(\phi\), with its support bound independent of \(t\). The result compares \(U_K(s_*,v)\phi\) to \(U_K(s_*,t)U_0(t,v)\phi\) uniformly through the endpoint. For fixed \(t\), the free test vectors \(U_0(t,v)\phi\) range over a compact set on which strong convergence at \(t\) is uniform by the common unitary bounds.

The interior cutoff theorem applies on compact subintervals of \((a,b)\), since \(x\) is bounded away from zero there. The endpoint comparisons therefore give uniform strong convergence on \(I\) for each anchor map and its inverse, first on finite data and then on all sequences by density. Their limits are inverse to each other at every time. The uniform limits on fixed inputs are strongly continuous. The identity \(U_K(t,s)=U_K(t,s_*)U_K(s_*,s)\) gives joint uniform strong convergence on \(I\times I\): for each initial vector the range of the limiting inverse anchor map is compact, and the uniform unitary bound promotes convergence to uniform convergence on that compact range. This proves unitarity at the times where the quartic confinement vanishes. The model retains only the three selected spatial modes.


## Replay

    python3 -B ch39-radiation-triad-switched.py

The replay uses NumPy, SciPy and mpmath. It checks pinned sibling scripts for the [unswitched propagator](https://github.com/the-omega-institute/trureturing-experiments/blob/5ab3d5ffebae34a7b01a65c7f6425f7eddcccd66/experiments/quantum-geometry/radiation-triad-propagator/ch39-radiation-triad-propagator.py), [nonplanar scalar tensor](https://github.com/the-omega-institute/trureturing-experiments/blob/b954957520092aaef66e47856612e039e71251f2/experiments/quantum-geometry/marked-radiation-nonplanar-symbol/ch39-marked-radiation-nonplanar-symbol.py), and [quartic tensor](https://github.com/the-omega-institute/trureturing-experiments/blob/3d58ac4e2c2a1eed443b9520050635df0dd8044a/experiments/quantum-geometry/marked-radiation-quartic-wick/ch39-marked-radiation-quartic-wick.py). For a standalone copy, pass their paths in that order.

The fixture uses the full finite-dilation time coefficients and a smooth flat envelope. It checks the directed \(p=1/2\) form by minimizing a scalar row bound over the whole effective-coupling interval at 501 time samples and occupations up to 8192. Between cutoffs 32 and 44 the endpoint state errors are \(3.08\times10^{-12}\) and \(4.41\times10^{-12}\) in the two directions. Reversal and composition errors are below \(4.2\times10^{-12}\).
