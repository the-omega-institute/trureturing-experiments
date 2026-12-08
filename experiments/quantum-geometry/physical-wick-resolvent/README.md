# Physical Fourier cutoff resolvents for spatially weighted Wick probes

On the isotropic radiation solution, use a fixed nonzero nonnegative smooth compactly supported time window in positive proper time and a smooth spatial weight bounded below by a positive constant. In the pure Fock representation of the exact **uniform** window ground, the sharp radial Fourier cutoffs of the spatially weighted Wick square converge in strong resolvent sense to a semibounded closed-form realization. This applies to the strain square and to the sum of the horizontal curvature and strain squares. For every nonconstant such weight, the uniform vacuum belongs to the limiting form domain and is outside the operator domain. Its squared cutoff-vector norm grows as \(R^3\), even though the resolvents converge. [Research issue #1980](https://github.com/the-omega-institute/trureturing-experiments/issues/1980) · [Sharp variance estimate](https://github.com/the-omega-institute/trureturing-experiments/pull/1977)

## Weighted pairing and the common form domain

Restrict to the active horizontal-curl sector of the three-torus. The modes with \(k_h=0\) have zero readings. Let \(W\) be the positive number weight of the exact uniform reference ground, with the number normalization included. Its material entries are comparable to \(|k_h|^2|k|^4\), and its radiation entries to \(|k_h|^4|k|\). The active lattice has \(|k_h|\ge1\). Use the convention

\[
 H=d\Gamma(A)+\tfrac12\sum_{i,j}(K_{ij}a_i^\dagger a_j^\dagger+\overline K_{ij}a_i a_j),
 \qquad E=1+d\Gamma(W).
\]

Here \(A\) is the Hermitian number block and \(K\) is the symmetric pair block. Strict positivity of the spatial multiplier gives upper and lower bounds of the classical doubled quadratic form by constants times \(\operatorname{diag}(W,\overline W)\). These follow by multiplying the underlying pointwise squares by the spatial upper and lower bounds before integrating against the nonnegative time profile. In particular \(A\asymp W\). Normalize the doubled form by \(\operatorname{diag}(A,\overline A)^{-1/2}\). Its diagonal is the identity and its off-diagonal operator has norm \(q=\|A^{-1/2}K\overline A^{-1/2}\|<1\), because the normalized whole form has a positive lower bound.

The material pair coefficient is bounded at harmonic \(\ell=k+k'\) by \(C|\widehat g(\ell)|(1+|\ell|)^4\). Hence that block is bounded by the absolute Fourier sum. Its product with \(W^{-1/2}\) is Hilbert–Schmidt, because \(W_k\gtrsim |k|^4\) and \(\sum_{k_h\ne0}|k|^{-4}<\infty\) in dimension three. The radiation pair in the conformal ground decays rapidly in \(|k|+|k'|\). The passage to the exact uniform radiation ground introduces rapidly decaying Bogoliubov coefficients, and any new pairing from the number block carries at least one such coefficient and the smooth sum harmonic. Together these again give rapid decay in \(|k|+|k'|\). Thus the full pair is bounded and \(K\overline W^{-1/2}\) is Hilbert–Schmidt. The same weighted condition holds with \(A\) by form comparison. [Mixed pair formula and radiation tail](https://github.com/the-omega-institute/trureturing-experiments/pull/1977)

For a pairing \(L\) and a positive number operator \(M\), put \(x=\langle\psi,d\Gamma(M)\psi\rangle\), \(q_L=\|M^{-1/2}L\overline M^{-1/2}\|\), and \(t_L=\|L\overline M^{-1/2}\|_{\rm HS}\). In a basis of eigenmodes of \(M\), Cauchy–Schwarz pairs the vectors \(\sqrt{M_i}a_i\psi\) with the corresponding weighted sums of \(a_j^\dagger\psi\). Commuting the creation and annihilation operators contributes \(t_L^2\|\psi\|^2\), and the remaining annihilation norm is bounded by \(q_L^2 x\). Thus the absolute pair-form expectation is at most

\[
 \sqrt{x(q_L^2 x+t_L^2\|\psi\|^2)}\le q_L x+t_L\sqrt{x}\|\psi\|.
\]

The estimate extends from finite vectors to the form domain. For \(M=A\) the constant \(q_K<1\) gives coercivity after a finite scalar shift by Young's inequality. The Wick form therefore closes on \(D(E^{1/2})\). For finite matrices the proof also applies in any eigenbasis of the matrix. Here the relevant positive number forms comparable to \(W\) have compact inverse and admit an eigenbasis. [Weighted Bogoliubov form estimates, Nam–Napiórkowski–Solovej](https://arxiv.org/abs/1508.07321)

## Passage from extended forms to the physical resolvents

Let \(p_R\) be the Fourier projection onto retained modes within radius \(R\). The physical cutoff has matrices \(p_R A p_R\) and \(K_R=p_R K\overline p_R\). For the proof add the unused-mode free energy \(d\Gamma(W(1-p_R))\). The extended cutoffs have number matrix \(A_R=p_R A p_R+W(1-p_R)\), with \(A_R\asymp W\) uniformly. The fully doubled lower bound gives the same strict relative pairing bound under compression, and the weighted Hilbert–Schmidt norm is uniformly bounded. After a common finite shift by \(s>0\) the extended forms are uniformly coercive on \(D(E^{1/2})\). The limiting form obeys the same bounds.

For the number term, set \(a_R=W^{-1/2}A_RW^{-1/2}\) and \(a=W^{-1/2}AW^{-1/2}\). The operators \(a_R=p_R a p_R+(1-p_R)\) are uniformly bounded and converge strongly to \(a\). On the \(n\)-particle sector let \(E_n=1+\sum_i W^{(i)}\) and \(X_i=(W^{(i)})^{1/2}E_n^{-1/2}\). The normalized number difference is \(\sum_i X_i^*(a_R-a)^{(i)}X_i\). It converges strongly for each fixed \(n\). The bound \(\sum_i X_i^*X_i\le I\) gives a common operator-norm bound across all sectors, so the difference converges strongly on Fock space.

For the pair difference put \(L=K_R-K\). Its weighted Hilbert–Schmidt norm \(\|L\overline W^{-1/2}\|_{\rm HS}\) tends to zero by the strong convergence of the projections and commutation with \(W\). This also bounds the doubly weighted operator norm, up to the fixed norm of \(W^{-1/2}\). With \(M=W\) in the pair estimate, the bounded normalized difference of pair forms therefore tends to zero in operator norm. In all, the positive bounded form representatives

\[
 T_R=E^{-1/2}(H_R^{\rm ext}+s)E^{-1/2}
\]

converge strongly to their limiting representative \(T\), and \(T_R\ge\varepsilon I\) for a common \(\varepsilon>0\). Consequently \(T_R^{-1}\to T^{-1}\) strongly and

\[
 (H_R^{\rm ext}+s)^{-1}=E^{-1/2}T_R^{-1}E^{-1/2}\longrightarrow(H+s)^{-1}
\]

strongly. Each fixed finite-mode vector lies, once the cutoff includes its modes, in the subspace with vacuum on all omitted modes. This subspace reduces the physical and extended cutoff operators and their restrictions agree. Their resolvents therefore agree on that vector. Density and the common resolvent norm bound give strong convergence of the **physical** resolvents. Convergence at this common real resolvent point gives strong resolvent convergence.

The extended resolvents in the active sector even converge in operator norm, because \(E^{-1/2}\) is compact. The one-particle weights go to infinity and have a positive gap, so \(E\) has finite-rank bounded spectral intervals. For the physical resolvents, tensor a ground vector of the current finite cutoff with one particle beyond the cutoff. These vectors are weakly null and the physical resolvent norms on them are at least \(1/s\), since the finite cutoff ground energies are nonpositive by the uniform vacuum trial. The compact limiting resolvent sends them to zero in norm. This rules out operator-norm convergence of the physical resolvents on the active Fock space.

## Ground identification and the vacuum domain

The normalized pairing is also Hilbert–Schmidt, and \(K\overline A^{-1/2}\) is Hilbert–Schmidt. The quadratic Hamiltonian diagonalization theorem identifies \(H\) with a positive-frequency second quantization plus its finite ground energy. Its implementable real symplectic map \(\widetilde S\) can be compared with the intrinsic positive generator for the same spatial weight. If \(\widetilde S^*G\widetilde S=\widetilde D\) and \(\widetilde S\widetilde\Omega\widetilde S^*=J\), then \(O=G^{1/2}\widetilde S\widetilde D^{-1/2}\) extends orthogonally by form equality. For the bounded skew inverse \(C_0=G^{-1/2}J^{-1}G^{-1/2}\), this gives \(C_0=-O\widetilde\Omega\widetilde D^{-1}O^*\). Its polar factors are exactly those of the intrinsic construction. Hence the ground covariance agrees, and the physical limit and intrinsic generator agree up to the finite normal-ordering scalar and the unitary implementing the change of Fock coordinates. [Intrinsic spectral construction](https://github.com/the-omega-institute/trureturing-experiments/pull/1981) · [Diagonalization theorem](https://arxiv.org/abs/1508.07321)

The uniform vacuum belongs to \(D(E^{1/2})\). If it belonged to \(D(H)\), projecting \(H\Omega\) onto finite-mode two-particle vectors would recover the pair coefficients by the representation theorem for the form. Their squared sum is \(\|K\|_{\rm HS}^2/2\). A nonconstant spatial weight makes that sum diverge in the material sector by the fixed-harmonic bound. The uniform vacuum is therefore outside \(D(H)\), and its physical cutoff norm squared has the sharp order \(R^3\). The form and resolvent statements concern this positive spatially weighted quadratic. Spatial weights with zeros, local spectral commutation and nonlinear couplings remain open.

## Replay

```sh
python3 -B ch39-physical-wick-resolvent.py
```

The exact rational comparison uses a vacuum coupled with coefficient one to \(n^2\) states at shell \(n\), each of energy \(n^6\). The Schur complement reduces the resolvent on the vacuum to a one-dimensional equation with a summable tail. The squared norms of the cutoff vectors are the nonsummable sums of the shell multiplicities. This finite control illustrates the two convergence tests. The Wick bounds above use the actual material and radiation kernels.
