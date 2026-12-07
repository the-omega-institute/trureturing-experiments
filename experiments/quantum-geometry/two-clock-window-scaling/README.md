# Temporal resolution of the marked Wick density

In the projected marked linear model, translate one calibrated clock window by a separation that vanishes as the axial Fourier cutoff grows. In the balanced state at the first window, the centered integrated density difference has a critical scale \(N^{-5/2}\). At that scale its vacuum spectral law tends to a nondegenerate Gaussian. The characteristic unitaries have a weak operator limit proportional to the identity and have no strong operator limit at nonzero characteristic parameter. [Research issue #1905](https://github.com/the-omega-institute/trureturing-experiments/issues/1905) · [Exact two-clock shear](https://github.com/the-omega-institute/trureturing-experiments/tree/75af448cee6c79ef9d7a2a3fb2f865ab0d9db03f/experiments/quantum-geometry/two-clock-wick)

## Time translation of a calibrated window

Use one axial transverse polarization of the homogeneous expanding marked reference. Its calibrated clock-window measure is a smooth nonnegative density in background proper time. Take a probability bump \(\mu\) supported strictly inside a reference slab and translate it by \(\delta\) to \(\mu(t-\delta)\). Both represent compact smooth clock tests after undoing the common normalization by the spatial metric factor. Define
\[
 s_0=\int \mu(t)S_0(t)\,dt>0,\qquad
 s_1=\int \mu(t)S_1(t)\,dt ,
\]
where \(S_0,S_1\) are the material and shift coefficients of the exact axial shear. If \(F'=S_0\) and \(G'=S_1\), the two-clock coefficients are
\[
 C_\delta=\int \mu(t)[F(t+\delta)-F(t)]\,dt
          =\delta s_0+O(\delta^2),\qquad
 K_\delta=\delta s_1+O(\delta^2).
\]
On each sine and cosine mode the two strain operators differ by \(A_\delta=A_0+\lambda_{n,\delta} V\), with \(c_n=n^2/D_0\) and
\(\lambda_{n,\delta}=-(C_\delta n^2+K_\delta)/c_n=O(\delta)\) uniformly in \(n\).

## The centered cutoff difference

Use the balanced Gaussian at the first window. Normalize \(q=A_0/\sqrt{c_n}\), \(p=-V/\sqrt{c_n}\), so \([q,p]=i\) and \(a=(q+ip)/\sqrt2\) annihilates the balanced cyclic vector. On each real mode, subtract the expectation in this same state from the difference of the two squared strain and vorticity sums. The result is
\[
 X_{n,\delta}
 =c_n[-\lambda_{n,\delta}(qp+pq)
             +\lambda_{n,\delta}^2(p^2-1/2)]
 =c_n[\lambda_{n,\delta}^2a^\dagger a
             +z(a^\dagger)^2+\bar z a^2],
 \qquad z=-i\lambda_{n,\delta}-\lambda_{n,\delta}^2/2.
\]
The signs use \(p=-V/\sqrt{c_n}\). The finite-mode real quadratics are essentially self-adjoint on finite particle vectors. On any fixed particle sector a quadratic raises the maximal particle number by at most two, with norm bounded by a constant times the maximal particle number plus two. Iterating this bound gives a positive analytic-vector radius on that core, so Nelson's theorem applies. Different real modes act on distinct tensor factors. [Nelson, Analytic vectors](https://www.jstor.org/stable/1970331)

Acting on the vacuum \(\Omega\), the first power gives only \(c_n\sqrt2\,z|2\rangle\). The second gives
\[
 X_{n,\delta}^2\Omega
 =c_n^2\bigl(2|z|^2|0\rangle
       +2\sqrt2\,\lambda_{n,\delta}^2 z|2\rangle
       +\sqrt{24}\,z^2|4\rangle\bigr).
\]
The variance is \(2c_n^2|z|^2\) and the fourth moment is
\(c_n^4(28|z|^4+8\lambda_{n,\delta}^4|z|^2)\). The vacuum spectral laws of the mode operators are independent, since the cyclic vector is the tensor product of the single-mode vacua. Write \(X_{N,\delta}\) for their sum over \(1\le n\le N\) and both real phases.

## Gaussian limit and operator topology

Take any positive \(\delta_N\to0\) and set
\[
 Y_N=\frac{X_{N,\delta_N}}{\delta_N N^{5/2}}.
\]
Since \(|z|^2=\lambda_{n,\delta_N}^2+\lambda_{n,\delta_N}^4/4\), summing the variances of the normalized mode operators gives a limit
\[
 \operatorname{Var}(Y_N)\longrightarrow \sigma^2=\frac{4s_0^2}{5}.
\]
Indeed the leading expression is \(4\sum_{n\le N}(C_{\delta_N}n^2+K_{\delta_N})^2/(\delta_N^2N^5)\); the mixed \(n^2\) sum and constant sum are lower order. The fourth-power corrections are \(O(\delta_N^2)\) after normalization. The sum of normalized fourth moments is \(O(N^{-1})\) by \(c_n=O(n^2)\), \(|\lambda_{n,\delta_N}|=O(\delta_N)\) and \(\sum_{n\le N}n^8=O(N^9)\). The Lyapunov central limit theorem gives the Gaussian vacuum limit with variance \(\sigma^2\).

The same law determines the weak operator limit of \(e^{itY_N}\). On vectors excited only in finitely many modes, the fixed low-mode coefficients of \(Y_N\) tend to zero. The low-mode unitaries converge strongly to the identity there by the estimate \(\|(e^{itB}-I)\phi\|\le |t|\|B\phi\|\) on finite-particle vectors. The tail contributes its vacuum characteristic function, and removing the fixed modes leaves the same Gaussian limit. Since the unitary norms are one, finite-mode tests extend this to all matrix elements,
\[
 e^{itY_N}\ \rightharpoonup\ \exp(-\sigma^2t^2/2)\,I .
\]
At \(t\ne0\) this limit has norm strictly less than one and cannot be a strong limit of unitaries, since a strong limit preserves vector norms. Strong resolvent convergence to a self-adjoint operator would give strong convergence of the unitary groups and is therefore excluded.

For the unscaled density difference, \(\delta_NN^{5/2}\to\ell>0\) gives the same statements with variance \(\ell^2\sigma^2\), by the same array estimates. If \(\delta_NN^{5/2}\to0\), the variance tends to zero, and at each \(t\) the tail unitaries converge strongly to the identity on their vacuum vectors by the spectral estimate above. The low-mode coefficients still vanish. This yields strong unitary convergence on the full Fock space and strong resolvent convergence of \(X_{N,\delta_N}\) to zero.

## Above the critical scale

A single oscillator gives the stronger conclusion when \(\delta_NN^{5/2}\to\infty\). For \(u=tc_n\lambda_{n,\delta_N}\), conjugation by \(e^{itX_{n,\delta_N}}\) acts on \((q,p)\) by
\[
 \begin{pmatrix}e^{-2u}&\lambda_{n,\delta_N}\sinh(2u)\\
                 0&e^{2u}\end{pmatrix}.
\]
This solves the linear commutator equations of the quadratic. Its annihilation coefficient is \(\cosh(2u)-i\lambda_{n,\delta_N}\sinh(2u)/2\). For a one-mode Bogoliubov map \(a\mapsto\alpha a+\beta a^\dagger\), the modulus of the vacuum overlap is \(|\alpha|^{-1/2}\), obtained by normalizing the even occupation series for the annihilated vector. Here the overlap modulus equals
\[
 \bigl[1+(1+\lambda_{n,\delta_N}^2/4)\sinh^2(2u)\bigr]^{-1/4}.
\]
At fixed \(t\ne0\), the modes \(N/2\le n\le N\) have \(|u|\ge a_t\delta_NN^2\) for some \(a_t>0\) and sufficiently large \(N\). The negative log of the product of their overlaps is bounded below by a positive constant times \(N\min\{(\delta_NN^2)^2,\delta_NN^2\}\), using the quadratic and linear lower bounds for \(\log\cosh\) at small and large arguments. This tends to infinity when \(\delta_NN^{5/2}\to\infty\). Finite-mode matrix elements then give the weak operator limit zero of the unscaled \(e^{itX_{N,\delta_N}}\) for every \(t\ne0\).

The Laplace integral of the unitary group gives weak convergence to zero for \((X_{N,\delta_N}-z)^{-1}\) at every nonreal \(z\). The identity
\[
 \|(X_{N,\delta_N}-z)^{-1}\phi\|^2
 =\frac{\operatorname{Im}\langle\phi,(X_{N,\delta_N}-z)^{-1}\phi\rangle}
        {\operatorname{Im}z}
\]
upgrades this to strong convergence of each resolvent to the zero operator. A zero operator cannot be the resolvent of a self-adjoint operator on this nonzero Hilbert space. The conclusions concern centered integrated densities at fixed transverse projection on the marked linear background.

## Replay

The standard-library replay checks the exact single-mode Fock moments and the critical cutoff scaling using rational data.

~~~sh
python3 -B ch39-two-clock-window-scaling.py
~~~
