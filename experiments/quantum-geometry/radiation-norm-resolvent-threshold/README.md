# An operator-domain and norm-resolvent obstruction at the first radiation threshold

Consider the one-standing-mode radiation quartic from the marked ADM local model. Its quartic symbol is negative elliptic for \(0<X<X_1\), and at \(X_1\) the minimal operator has deficiency indices \((2,2)\). We use a common identification of the oscillator Hilbert space and canonical quadratures along the parameter path. Assume the free oscillator frequency, positive normalization of the quartic, and the real nonzero coupling vary continuously through the first threshold, with their critical values strictly positive in magnitude. The results concern the fourth-degree Wick truncation and its positive free oscillator. [Open intervals](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md) · [Critical points](https://github.com/the-omega-institute/trureturing-experiments/blob/1f4124a64621ed9daf6dc1c24177843545fdbf56/experiments/quantum-geometry/radiation-standing-critical/README.md)

## Subcritical compactness and domains

Write \(H_X\) for the unique self-adjoint closure in the elliptic regime of the real Weyl polynomial with degree-four principal part \(P_{4,X}<0\) off the origin. Let \(\mathcal N\) be the standard occupation operator and \(W=1+\mathcal N\). On a sufficiently small compact neighborhood of any fixed \(X_0<X_1\), the anti-Wick symbol of \(-H_X\) is bounded below by \(c(q^2+\xi^2)^2-C\) with \(c>0\), uniformly in the neighborhood. The leading part is strictly positive elliptic, and commuting from Weyl to anti-Wick order changes only lower degrees. Positivity of coherent-state quantization and the anti-Wick radial fourth moment \(4(\mathcal N+1)(\mathcal N+2)\) imply a uniform quadratic form lower bound. The finite Hermite bandwidth with coefficients of order \((n+1)^2\) gives the corresponding form upper bound. After adding a sufficiently large constant \(K\),

\[
 c\|W\psi\|^2\le\langle\psi,(-H_X+K)\psi\rangle\le C\|W\psi\|^2
\]

on the finite Hermite core. The closed form has common domain \(D(W)\), and its positive operator agrees with \(-H_X+K\) by essential self-adjointness. The bounded positive form operator \(T_X=W^{-1}(-H_X+K)W^{-1}\) is norm continuous locally: each of the finitely many Wick coefficients is continuous, and each of its monomial forms is bounded after sandwiching with \(W^{-1}\). Also \(T_X\ge cI\). Hence the inverse of \(-H_X+K\) is

\[
 W^{-1}T_X^{-1}W^{-1},
\]

compact and locally norm continuous. The resolvent identity gives local norm-resolvent continuity. The same estimate gives a locally uniform upper bound on \(H_X\).

For the operator domain, the polynomial \(H_X^2\) on the core has positive degree-eight elliptic principal symbol \(P_{4,X}^2\). Its anti-Wick symbol is bounded below by a positive multiple of \((q^2+\xi^2)^4\) minus a constant. Its radial anti-Wick quantization is \(16(\mathcal N+1)(\mathcal N+2)(\mathcal N+3)(\mathcal N+4)\). Thus

\[
 \|H_X\psi\|^2+C\|\psi\|^2\ge c\|W^2\psi\|^2.
\]

The reverse bound follows from finite Hermite bandwidth. Completion of the finite Hermite span in equivalent graph norms gives the exact subcritical operator domain \(D(W^2)\).

At the critical point the finite bandwidth upper graph bound still holds. Occupation truncation of any vector in \(D(W^2)\) therefore places it in the critical minimal closure. This closure has positive deficiency indices. Its proper self-adjoint extensions all have domains strictly containing the minimal domain. In particular none can have precisely \(D(W^2)\). The unique subcritical operators and a critical self-adjoint extension cannot share a complete self-adjoint operator domain in the fixed oscillator chart.

## Critical positive test planes

Apply the single orthogonal symplectic rotation that places the critical repeated direction at \((1,0)\); use this fixed chart also for nearby parameters. At \(X_1\), the Weyl symbol is

\[
 P_4=a q^2\xi^2+bq\xi^3+c\xi^4,\quad
 P_2=dq^2+eq\xi+f\xi^2,\quad P_0=g,
 \qquad a<0,\quad d=(\omega-a)/2>0.
\]

The coefficient \(d\) follows from pure Wick quantization, which converts the quartic to Weyl symbol \(e^{-\Delta/4}P_4\), and the positive free oscillator. It is the subleading term along the repeated direction.

Take any fixed real smooth \(\chi\) compactly supported in \((1,2)\) with \(\|\chi\|_2=1\), and set \(\psi_R(q)=R^{-1/2}\chi(q/R)\). Then every \(\psi_R\) is Schwartz and belongs to the minimal domain. Under this unitary dilation a Weyl monomial \(q^j\xi^k\) scales by \(R^{j-k}\). Therefore

\[
 \langle\psi_R,H_{X_1}\psi_R\rangle
 = dR^2\int x^2|\chi(x)|^2dx+O(1)\longrightarrow+\infty.
\]

Choose finitely many increasing scales with disjoint supports. The polynomial differential operator is local, so the off-diagonal matrix elements between these vectors vanish. For any real \(E\) and integer \(m\), take \(m\) sufficiently large scales so that the resulting \(m\)-dimensional test plane has quadratic form strictly above \(E\) on all normalized vectors. The restriction to this finite-dimensional Schwartz test plane is continuous in the parameter. The strict inequality thus holds on a full left neighborhood of \(X_1\).

## Energy crossings and failure of norm-resolvent transport

For fixed real \(E\), let \(m_X(E)=\dim\operatorname{ran}\mathbf 1_{(E,\infty)}(H_X)\) for \(0<X<X_1\). It is finite because the subcritical operator has compact resolvent and is upper semibounded. The critical test planes and the variational principle yield

\[
 \lim_{X\uparrow X_1}m_X(E)=+\infty .
\]

Suppose that no eigenvalue equals \(E\) on some left terminal interval. Locally, the norm-resolvent continuity and the locally uniform upper bound make this finite count constant: use a bounded spectral interval from \(E\) up to a common upper bound lying in the real resolvent, so its spectral projection varies continuously in norm. Local constancy then implies constancy on the connected terminal interval. This contradicts the diverging counts. For every real \(E\) there is consequently a sequence \(X_j\uparrow X_1\) with \(E\in\sigma(H_{X_j})\).

If the complete left family had a norm-resolvent limit \(H_c\) that was self-adjoint, its resolvent would be compact as a norm limit of compact resolvents. Choose any real \(E\in\rho(H_c)\). Since \(I+(i-E)(H_c-i)^{-1}\) is boundedly invertible, norm convergence of the resolvents would make \(E\in\rho(H_X)\) on a left neighborhood. The energy-crossing sequences contradict this. Thus the full family has no self-adjoint left norm-resolvent limit, for any critical extension. This conclusion leaves open the existence of strong-resolvent limits, including possible subsequences of the parameter family, and strong unitary nonautonomous propagation.

## Replay

The script calls the pinned critical-sign certificate from the earlier experiment and verifies the dilation estimate for a rational-coefficient compact polynomial test profile. It computes the normalized Weyl-symbol quadratic form by exact rational integration for a representative symbol with the critical monomial structure, including terms of order \(R^0,R^{-2},R^{-4}\). The analytic argument uses the certified sign of the actual critical coefficient and positive free frequency. The replay illustrates the scaling and does not approximate the infinite operator spectrum.

```sh
python3 ch39-radiation-norm-resolvent-threshold.py
```
