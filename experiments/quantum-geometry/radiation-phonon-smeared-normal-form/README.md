# Time smearing the nonresonant radiation phonon normal form

In the prescribed conformal radiation pressure model, time smearing gives the divided nonresonant cubic a Fock-vector output on every finite-mode finite-particle input. Its squared two-phonon output on \(|N e_1\rangle\) grows as \(N^6\) for a nonzero-mean test and as \(N^5\) for a nontrivial zero-mean test. [Research issue #2178](https://github.com/the-omega-institute/trureturing-experiments/issues/2178) · [Equal-time detuning and obstruction](https://github.com/the-omega-institute/trureturing-experiments/pull/2177)

## Smeared matrix law and its domain

Use the canonically normalized pressure cubic \(H_3\) of \(P(X)=\kappa X^2\) on the prescribed conformal radiation metric. The comoving modes form the nonzero integer lattice of a \(2\pi\)-periodic torus. The free generator is \(H_0=d\Gamma(\omega)\), where \(\omega_k=c|k|\), \(c=1/\sqrt3\), and \({\cal V}=(2\pi)^3\). Write \(g_3\ne0\) for the real coefficient of the normalized cubic. [Pressure cubic and signed vertices](https://github.com/the-omega-institute/trureturing-experiments/pull/2173)

Let \(f\in C^\infty_c(\mathbb R;\mathbb R)\) and use \(\widehat f(s)=\int_{\mathbb R} f(t)e^{ist}\,dt\). Between free occupation eigenstates \(u,v\), free time smearing multiplies \((H_3)_{uv}\) by \(\widehat f(E_u-E_v)\). For cutoff \(R\), retain monomials whose three mode radii are at most \(R\). Define the matrix of \(G_{f,R}\) by solving \(i[H_0,G_{f,R}]=H_{3,f,R}^{\mathrm{nr}}\), with the right-hand side projected onto unequal-energy entries and the equal-energy entries of \(G_{f,R}\) set to zero. Since \(f\) is real, this choice gives a symmetric matrix.

For a fixed occupation input, a monomial with at most one creation operator has only finitely many outputs, by momentum conservation and the finite support of the annihilated modes. With two creations and one annihilation of a fixed mode \(k\), the unbounded output tail has \(p+q=k\) and \(\omega_p+\omega_q-\omega_k\) growing linearly with \(|p|\). A triple creation has positive mismatch equal to the sum of its three created frequencies. In both tails the polynomial vertex bound and the rapid decrease of \(\widehat f\) give square summability over the outgoing momenta. Occupation factors are bounded for the fixed input, and the number of ordered triples reaching each output is bounded by a constant depending only on that input. A fixed input has finitely many pairs at bounded mismatch. Omitting the exact resonances therefore suffices for norm convergence of \(G_{f,R}\) on the dense span of finite occupation states. Its pointwise limit \(G_f\) is symmetric there and hence closable.

## Axial one-phonon output

For incoming \(k=N e_1\), put \(p=(m,\ell)\), \(q=(N-m,-\ell)\), with \(m\in\mathbb Z\), \(\ell\in\mathbb Z^2\). Let \(P=|p|\), \(Q=|q|\), \(d=P+Q-N\) and \(\Delta=cd\). Exclude the zero modes and \(d=0\). The squared two-phonon output is
\[
  \|\Pi_2 G_f|N e_1\rangle\|^2
  = 2\sum_{m,\ell}^{\mathrm{nr}}
        |A_{k;p,q}|^2\,\frac{|\widehat f(\Delta)|^2}{\Delta^2}.
\]
The two orderings give the same amplitude and \(p=q\) belongs to the excluded resonance. The ordered coefficient is
\[
 A_{k;p,q} = \frac{-i g_3}{2\sqrt{2{\cal V}}\sqrt{\omega_k\omega_p\omega_q}}
  \bigl[\omega_k\,p\cdot q+\omega_p\,k\cdot q+\omega_q\,k\cdot p
               -3\omega_k\omega_p\omega_q\bigr].
\]
In particular \(|A_{k;p,q}|\le C\sqrt{NPQ}\). For \(m/N\to x\in(0,1)\) with \(\ell=o(N)\), the three direction cosines tend to one and
\[
  N^{-3/2}|A_{k;p,q}|
    \longrightarrow C_0\sqrt{x(1-x)},\qquad
  C_0=\frac{3|g_3|c^{3/2}}{\sqrt{2{\cal V}}}.
\]
The estimates
\[
  d\ge 2\,\operatorname{dist}(m,[0,N]),\qquad
  4|\ell|^2\le d(d+2N)
\]
follow by projecting onto the axis and by the triangle inequality for \((m,\ell)+(N-m,\ell)=(N,2\ell)\), respectively.

### Nonzero mean

For each fixed \(\ell\ne0\), on compact interiors in \(x=m/N\) the square-root expansion gives \(N\Delta\to c|\ell|^2/[2x(1-x)]\). For every \(M>1\), the vertex bound, \(P,Q\le N+d\), and the two inequalities above give
\[
 N^{-6}|A_{k;p,q}|^2\,\frac{|\widehat f(\Delta)|^2}{\Delta^2}
 \le \frac{C_M}{N|\ell|^4}\bigl(1+\operatorname{dist}(m,[0,N])\bigr)^{-M}.
\]
Indeed the factor \(1/d^2\) is bounded by \((d+2N)^2/(16|\ell|^4)\) and the remaining powers of \(1+d\) are absorbed by the time transform. The total contribution outside \([0,N]\) is \(O(N^{-1})\) in the scaled sum for \(\ell\ne0\). The total from an interior layer of width \(\varepsilon N\) near the endpoints is \(O(\varepsilon+N^{-1})\). The \(\ell=0\) exterior is \(O(N^{-3})\) after scaling since \(d\) is twice the positive integer distance there. The \(\ell=0\) interior consists of exact resonances or zero modes. The \(\ell\ne0\) tail is uniformly summable. The remaining Riemann sum, using \(\int_0^1 x^3(1-x)^3\,dx=1/140\), gives
\[
 \lim_{N\to\infty}N^{-6}\|\Pi_2 G_f|N e_1\rangle\|^2
 = \frac{9g_3^2c}{35{\cal V}}\,|\widehat f(0)|^2
     \sum_{\ell\in\mathbb Z^2\setminus\{0\}}\frac{1}{|\ell|^4}.
\]

### Zero mean

When \(\widehat f(0)=0\), the primitive \(F(t)=\int_{-\infty}^t f(a)\,da\) is also smooth with compact support. Here \(|\widehat f(\Delta)|/\Delta=|\widehat F(\Delta)|\). For \(m/N\to x\in(0,1)\) and \(\ell/\sqrt N\to y\),
\[
  \Delta\longrightarrow \frac{c|y|^2}{2x(1-x)}.
\]
The grid in \((x,y)\) has cell volume \(N^{-2}\). The transverse bound implies \(|\ell|/\sqrt N\le C(1+d)\). For any \(M>2\), rapid decay of \(\widehat F\) gives
\[
 N^{-5}|A_{k;p,q}\widehat F(\Delta)|^2
 \le \frac{C_M}{N^2}
 (1+\operatorname{dist}(m,[0,N]))^{-M}(1+|\ell|/\sqrt N)^{-M}.
\]
Thus the exterior contributes \(O(N^{-1})\), the endpoint layers contribute \(O(\varepsilon+N^{-1})\), and the portion with \(|\ell|/\sqrt N>L\) has a bound \(O(L^{2-M})\) uniform in \(N\ge1\), for \(L\ge1\). The omitted resonant line has zero limiting grid measure. In the continuum integral over \(y\in\mathbb R^2\), use polar coordinates with \(s=c|y|^2/[2x(1-x)]\), giving radial measure \(2\pi x(1-x)\,ds/c\). Together with \(\int_0^1 x^2(1-x)^2\,dx=1/30\), this gives
\[
 \lim_{N\to\infty}N^{-5}\|\Pi_2 G_f|N e_1\rangle\|^2
 = \frac{3\pi g_3^2c^2}{5{\cal V}}\int_0^\infty|\widehat F(s)|^2\,ds .
\]
The integral is \(\pi\|F\|_{L^2}^2\) for real \(F\) in this Fourier convention.

On the axial one-particle inputs a bound by \(\|(1+H_0)^a\,\cdot\,\|\) would require \(a\ge3\) for nonzero mean and \(a\ge5/2\) for a nontrivial zero-mean test. These necessary exponents concern the divided cubic in the prescribed metric. Sharp bounds on its full graph, self-adjoint realization, and coupling to the nonlinear Einstein constraints remain open here.

## Replay

    python3 -B ch39-radiation-phonon-smeared-normal-form.py

The executable uses NumPy and the Schwartz Gaussian profiles \(\widehat f(s)=e^{-s^2/2}\) and \(\widehat f(s)=is e^{-s^2/2}\) as numerical fixtures for the two limits. It sums transverse integer multiplicities, checks the occupation normalization against an independent direct coordinate sum, and varies the detuning cap. With the fixture values \(g_3=0.4,\ {\cal V}=7,\ N=4096\), the scaled sums are \(0.0204451674\) and \(0.0127168876\) against the predicted \(0.0204514181\) and \(0.0127276068\), respectively. Widening the cap from \(5\) to \(8\) changes each scaled sum by less than \(1.6\times10^{-12}\) relative.
