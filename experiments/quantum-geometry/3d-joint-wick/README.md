# A single combined curvature–strain Wick observable

One fixed, nonzero nonnegative time test uniform in space defines a combined Wick operator for the squared horizontal metric curl and squared material strain. On the marked LRS background, the combined cutoff converges in a regular pure quasifree state chosen for this test and has a positive self-adjoint realization. For the tests of the common-state obstruction, the two separate Wick probes still fail to converge together. [Research issue #1957](https://github.com/the-omega-institute/trureturing-experiments/issues/1957) · [Common-state obstruction](https://github.com/the-omega-institute/trureturing-experiments/pull/1955)

## Coercivity of the combined mode matrix

Use the three-torus and the linear horizontal-curl sector. Let \(h(t)\) be real, smooth and nonnegative with compact support inside the smooth positive-density proper-time slab. Its spatial factor is constant. For one real phase of a conjugate pair, write \(K=|k|\), \(\lambda=|k_h|>0\), and use the material canonical coordinates \(Q,p\) and normalized radiative canonical coordinates \(\xi=(X,Y)\) at \(t_0\). Their real Fourier phases can be taken so that the two spatially integrated squares are the sum of their independent real quadratic forms. In the transverse marked gauge, the amplitudes of the two fields are
\[
 F_3=-\lambda^2 F,\qquad A_3=\lambda r q,\qquad
 r=I_h\lambda^2+I_z k_z^2,\qquad q(t_0)=Q .
\]
An overall sign or exchange of the real strain phases leaves the integrated sum of squares unchanged. The curl obeys the known driven oscillator. Its homogeneous part is \(O(K^{1/2})|\xi|\). Projection into the two real phases gives leading cosine and sine profiles of frequency comparable to \(K\), with a smooth leading amplitude uniformly bounded above and below after factoring out \(K^{1/2}\). Integration with \(h\) makes their squared Gram matrix uniformly positive after the same normalization. The \(p\)-driven part is \(O(K^{-2})|p|\) by the source energy estimate. Therefore the curvature contribution is bounded below by
\[
 \int h F_3^2\,dt\ge c\lambda^4 K|\xi|^2-C\lambda^4K^{-4}p^2 .
\]

The material displacement is \(q=Q+(\theta+O(K^{-2}))p+q_{\mathrm{rad}}\), with \(\theta(t)=\int_{t_0}^t f^{-1}\). In the strain equation the homogeneous curvature enters \(q'\) with a coefficient of size \(O(K^{-2})\) and bounded time derivatives of the same order. Integrating its phase gives \(q_{\mathrm{rad}}=O(K^{-5/2})|\xi|\), uniformly including directions approaching either axis. The Gram matrix of \(1,\theta\) under \(h\) is positive definite because \(\theta\) is strictly increasing. As \(r\asymp K^2\), the strain contribution is bounded below by
\[
 \int h A_3^2\,dt\ge c\lambda^2K^4(Q^2+p^2)-C\lambda^2K^{-1}|\xi|^2 .
\]
The negative term in each bound is absorbed by the positive term in the other for sufficiently large \(K\), uniformly since \(1\le\lambda\le K\) on the cubic torus. The two contributions give a positive mode matrix \(G_k\) with the bounds
\[
 c\bigl(\lambda^2K^4(Q^2+p^2)+\lambda^4K|\xi|^2\bigr)
 \le (Q,p,\xi)^\top G_k(Q,p,\xi)
 \le C\bigl(\lambda^2K^4(Q^2+p^2)+\lambda^4K|\xi|^2\bigr).
\]
The upper bound follows from the same component estimates. At each of the finitely many remaining modes with \(\lambda>0\), both squares vanish only if \(F=q=0\) on an open interval of positive \(h\). There \(q'=s_k p\) with \(s_k>0\), so \(p=0\) and the homogeneous curl and displacement data are zero. The Gram matrix is therefore positive on each such mode. At \(\lambda=0\) both readouts vanish identically by their differential definitions. The transverse material and radiative oscillator estimates used here do not require nonzero shear. [Sourced curvature estimate](https://github.com/the-omega-institute/trureturing-experiments/pull/1945) · [Strain evolution](https://github.com/the-omega-institute/trureturing-experiments/pull/1955)

## A state for the combined time test

For a real finite-dimensional positive matrix \(G_k\) in symplectic coordinates with standard commutator \(J\), let \(B_k=G_k^{1/2}J G_k^{1/2}\). Orthogonally put this real skew matrix into rotation blocks of positive magnitudes \(\nu_{k,j}\). This is a symplectic normal form for \(G_k\). The associated oscillator vacuum covariance in the original coordinates is
\[
 \Sigma_k=\tfrac12G_k^{-1/2}|B_k|G_k^{-1/2},
 \qquad |B_k|=(-B_k^2)^{1/2}.
\]
For example, in the orthogonal basis with \(B_k=J\operatorname{diag}(\nu_{k,j},\nu_{k,j})\), multiply by \(G_k^{-1/2}\) and the square root of that diagonal to obtain a symplectic change of coordinates that reduces \(G_k\) to two positive oscillator weights. The covariance is that of a pure state. Let \(D_k=\operatorname{diag}(\lambda^2K^4 I_2,\lambda^4K I_2)\) in the stated canonical order. Since \(cD_k\preceq G_k\preceq CD_k\) and \(D_k\) commutes with \(J\), \((c/C)G_k\preceq J^\top G_kJ\preceq(C/c)G_k\). Conjugating by \(G_k^{1/2}\) and taking positive matrix square roots yields \(\sqrt{c/C}\,G_k\preceq|B_k|\preceq\sqrt{C/c}\,G_k\). Thus the oscillator covariance is uniformly comparable to the unit matrix in the normalized reference coordinates. The change to field coordinates and propagation have polynomial mode bounds. Independent oscillator vacua on these blocks and regular pure choices on the untouched blocks give a regular pure field state. [Quadratic symplectic diagonalization, Dereziński](https://arxiv.org/abs/1608.03289)

In this state the centered combined quadratic on each retained real mode is
\[
 \sum_j 2\nu_{k,j}\,a_{k,j}^{\dagger}a_{k,j}.
\]
The vacuum pair-creation parts of the curvature and strain alone may be nonzero. Their sum in each mode vanishes in the chosen state. Since the spatial test is constant, there are no cross-mode terms. The spectral cutoff converges on the finite-particle, finite-mode domain to multiplication by the sum of the corresponding positive occupation weights. That core determines a positive self-adjoint operator, and the self-adjoint mode truncations also converge in strong resolvent sense. Modes outside the readout contribute zero weight.

The state and the operator use one fixed time profile and the combined square. This construction concerns a spatially uniform test on the torus. The analysis of other tests in the same state and of corresponding local spectral projections in three dimensions remains open.

## Replay

The rational finite-mode control applies explicit symplectic shears, including correlations between material and radiation, to two positive quadratic matrices. The separate centered variances are strictly positive and their sum as an observable has zero vacuum variance in the matched covariance. The continuum construction uses the uniform mode estimates above.

~~~sh
python3 -B ch39-3d-joint-wick.py
~~~
