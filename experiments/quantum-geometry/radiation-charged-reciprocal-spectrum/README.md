# The fixed scalar charge moves the homogeneous reciprocal spectrum

The homogeneous massless scalar adds a positive inverse-trace term to the exact reduced material-area Hamiltonian. In the logarithmic canonical chart the reciprocal coherent ordering then has a strictly positive spectral bottom at every nonzero fixed charge. The whole essential spectrum is an explicitly determined half-line. The inverse form also bounds the probability of small positive trace by the state energy and the conserved scalar charge.

## The charged homogeneous Hamiltonian

Use unit coordinate cell volume, \(R=-W>0\), \(q=\log(R/R_*)\), \(P=Ru\), and the scalar canonical pair \((\varphi,J)\). Here \(J=Vd\varphi/d\tau\) is the homogeneous conserved scalar charge, \(V=a^3e^{3u/2}\) is the spatial volume, \(a>0\) is the transverse radius, and \(\mathcal H=a'/a>0\) is the prescribed reference time expansion. The scalar rest energy per coordinate cell is \(J^2/(2V)\). There is no scalar spatial gradient or momentum density. In the homogeneous scalar constraint the coefficient of the eliminated trace is the same as in the radiation-only system. Adding the scalar energy thus adds \(3M^2J^2/(2R)\) inside the homogeneous reduced Hamiltonian bracket. With \(C=3M^2m_*>0\), \(C_s=3M^2/2>0\), the symbol at reference time \(t\) is
\[
 H_{t,J}(q,P)=\mathcal H(t)\left[R+\frac{Ca(t)^2 e^{P/R}+C_sJ^2}{R}\right].
\]
The canonical one-form is \(P\,dq+J\,d\varphi\), up to the exact differential from rewriting \(-R\,du\). The absence of \(\varphi\) in the Hamiltonian makes \(J\) conserved. [Exact homogeneous areal dynamics](https://github.com/the-omega-institute/trureturing-experiments/blob/ff40ce3cbaeef7153561a975871872c611345a4d/experiments/quantum-geometry/radiation-homogeneous-areal-boundary/README.md), [Reciprocal coherent ordering](https://github.com/the-omega-institute/trureturing-experiments/blob/6a9350b4a37145fc26ba1f180a3faa0146b39dca/experiments/quantum-geometry/radiation-areal-reciprocal-quantization/README.md)

For \(J\ne0\) the elementary square identity gives
\[
 R+C_sJ^2/R=2\sqrt{C_s}|J|+(R-\sqrt{C_s}|J|)^2/R .
\]
The infimum of \(H_{t,J}\) is \(2\mathcal H(t)\sqrt{C_s}|J|\), approached by \(R=\sqrt{C_s}|J|\) and \(P\to-\infty\).

## Exact quantum spectral threshold

Fix \(t,J\), abbreviate \(h=\mathcal H(t)>0\), and take the normalized oscillator coherent-state isometry \(\mathcal C_\hbar:L^2(\mathbb R,dq)\to L^2(\mathbb R^2,dq_0\,dP_0/(2\pi\hbar))\), \(\hbar>0\). Define
\[
 b(q,P)=(1+H_{t,J}(q,P))^{-1},\qquad
 B=\mathcal C_\hbar^*b\mathcal C_\hbar,\qquad K=B^{-1}-1 .
\]
As \(0<b<1\), \(B\) is positive, injective and bounded by one. Its spectral inverse gives a densely defined self-adjoint \(K\ge0\).

The limiting symbol as \(P\to-\infty\) is
\[
 b_\infty(q)=\frac1{1+h(R+C_sJ^2/R)} .
\]
The coherent operator of a bounded function of \(q\) alone is multiplication by its convolution with the centered Gaussian probability density of variance \(\hbar/2\). This follows by Fourier Plancherel in the coherent center momentum. Explicitly, the squared position profile of the normalized coherent vector is \(g_\hbar(x-q_0)=(\pi\hbar)^{-1/2}e^{-(x-q_0)^2/\hbar}\). Applying the coherent quadratic form to a bounded symbol independent of \(P_0\) gives multiplication by \(\widetilde b_\infty=g_\hbar*b_\infty\). Let \(m=\sup_x\widetilde b_\infty(x)\). The strict symbol inequality \(0<b<b_\infty\) implies
\[
                     0<B<M_{\widetilde b_\infty}\le m\,1
\]
where the middle strict order means a strictly positive difference on every nonzero vector. Thus \(m\) cannot be an eigenvalue of \(B\).

For \(J\ne0\), \(b_\infty\) is positive, continuous and decays to zero at both spatial infinities. Its Gaussian convolution shares these properties, attains its maximum and has range closure \([0,m]\). To see that this entire interval lies in the essential spectrum of \(B\), use the momentum translations \(U_n f(x)=e^{-inx/\hbar}f(x)\). Coherent covariance gives
\[
 U_n^*BU_n=\mathcal C_\hbar^* b(q,P-n)\mathcal C_\hbar
   \longrightarrow M_{\widetilde b_\infty}\quad\text{strongly}.
\]
The convergence follows by dominated convergence of the symbols in the coherent transform. For any \(\lambda\in[0,m]\), select normalized \(f_j\) supported where \(|\widetilde b_\infty-\lambda|<1/j\). Those sets have positive measure, including at the endpoints of the range closure. Take a countable dense family of test vectors in \(L^2\). One may choose \(n_j\) sufficiently large so that the above strong approximation on \(f_j\) has norm error below \(1/j\), and all inner products of \(U_{n_j}f_j\) with the first \(j\) test vectors have modulus below \(1/j\). The latter choice follows from the Riemann–Lebesgue lemma, since for each fixed \(f_j\) the product with any fixed test vector is integrable. Now \(U_{n_j}f_j\) is a weakly null singular sequence for \(B-\lambda\). The Weyl criterion and the positive operator upper bound give
\[
 \sigma(B)=\sigma_{\mathrm{ess}}(B)=[0,m],\qquad
 \sigma(K)=\sigma_{\mathrm{ess}}(K)=[m^{-1}-1,\infty).
 \tag{1}
\]
The inverse spectral mapping for every positive spectral value follows from \(B=(1+K)^{-1}\). Isolated finite multiplicity points correspond under this map. The spectral type in the interior remains open.

The maximum of the convolution is explicit. Put \(q_\star=\log(\sqrt{C_s}|J|/R_*)\). Then
\[
 b_\infty(q_\star+x)=\frac1{1+d\cosh x},\qquad
 d=2h\sqrt{C_s}|J|.
\]
A centered Gaussian convolved with an even strictly decreasing function of \(|x|\) attains its maximum at zero. Indeed use the layer-cake representation of the latter by centered interval indicators. The Gaussian probability of an interval of fixed positive length is maximized when it is centered, by differentiation in the center. Consequently the exact threshold is
\[
 E_{\rm gap}(d,\hbar)=
    \left[\mathbb E\frac1{1+d\cosh Z}\right]^{-1}-1,\qquad
                         Z\sim N(0,\hbar/2).
 \tag{2}
\]
Since \(\cosh Z>1\) almost surely, \(E_{\rm gap}>d\) for \(d,\hbar>0\). Jensen's inequality for \(x\mapsto (1+dx)^{-1}\) gives \(E_{\rm gap}<d\,e^{\hbar/4}\). Dominated convergence applied to \((1-(1+d\cosh Z)^{-1})/d\) gives
\[
              E_{\rm gap}/d\ \longrightarrow e^{\hbar/4}
                             \quad (d\downarrow0).
\]
For \(d\to\infty\), \(d/(1+d\cosh Z)\uparrow\operatorname{sech} Z\), giving
\[
              E_{\rm gap}/d\ \longrightarrow
                          (\mathbb E\operatorname{sech} Z)^{-1}.
\]
The bottom closes continuously and linearly in the charge at fixed coherent width. The uncharged result is consistent with (1) by using \(b_\infty=(1+hR)^{-1}\), whose convolution has range closure \([0,1]\) and supremum one. Its spectral bottom is zero. The threshold is invariant under changes of the reference \(R_*\), which merely translate \(q_\star\).

## Energy bound on the trace

Let \(J\ne0\). The symbol bound \(b(q,P)\le R(q)/(h C_sJ^2)\) follows from the inverse-trace term. The coherent operator defined by the positive unbounded right hand symbol acts in extended form sense as multiplication by \(e^{\hbar/4} R/(h C_sJ^2)\). This is the same momentum Plancherel identity with nonnegative integrands and truncation. For a positive injective bounded \(B\), the spectral variational identity
\[
 \langle\psi,(1+K)\psi\rangle
 =\sup_\phi\{2\operatorname{Re}\langle\psi,\phi\rangle-\langle\phi,B\phi\rangle\}
\]
is valid as an extended inverse quadratic form. Restrict the test vectors on the right to those supported in bounded \(q\)-intervals and use the multiplication upper bound on \(B\). Completing the square in each interval and increasing the intervals to the line yields
\[
 \langle\psi,(1+K)\psi\rangle
       \ \ge\ h C_s J^2 e^{-\hbar/4}\int_{\mathbb R}
                         \frac{|\psi(q)|^2}{R(q)}\,dq .
 \tag{3}
\]
Analogously \(b\le1/(hR)\) gives the bound \(\langle 1+K\rangle_\psi\ge h e^{-\hbar/4}\langle R\rangle_\psi\). They give a quantitative control on both tails of the positive multiplication trace. In a normalized form-finite state, let \(\mathbb P_\psi\) denote its trace measurement law. For every \(\epsilon>0\),
\[
      \mathbb P_\psi(R\le\epsilon)
             \ \le\frac{\epsilon e^{\hbar/4}}{h C_s J^2}
                           \langle\psi,(1+K)\psi\rangle .
 \tag{4}
\]

For a compact smooth positive expanding reference interval, the symbol is a positive sum of terms whose logarithmic time derivatives are bounded on that interval by a constant independent of \(J,q,P\). Therefore \(1+H_{t,J}\) at two times satisfies the same uniform relative comparison as the radiation model. Inverse form order gives a common dense form domain in each \(J\) fiber and the stated frozen-product unitary evolution, with energy bound \(\langle 1+K_{t,J}\rangle\le e^{L|t-t_0|}\langle 1+K_{t_0,J}\rangle\) for some finite \(L\) uniform in \(J\). Equations (3)–(4) then hold uniformly in time on this interval using its positive minimum of \(h\) and the propagated budget.

One may also use the real scalar coordinate with charge represented as multiplication by \(J\) on \(L^2(\mathbb R,dJ;L^2(dq))\). The fiber reciprocal operators are strongly continuous in \(J\) by dominated convergence, and the inverses and frozen unitaries are strongly measurable by spectral calculus. Their strong product limits therefore give a measurable family of propagators and a unitary direct-integral evolution. It preserves the charge probability distribution. For total initial finite form energy budget \(\mathcal E_0=\int\langle 1+K_{t_0,J}\rangle_{\psi_J}\,dJ\), normalized joint states satisfy
\[
 \mathbb P_t(R\le\epsilon)
 \le \mathbb P_{t_0}(|J|\le\eta)+
   \frac{\epsilon e^{\hbar/4} e^{L|t-t_0|}}{h(t)C_s\eta^2}\mathcal E_0
 \qquad(\eta>0).
 \tag{5}
\]
Indeed integrate (4) over \(|J|>\eta\) and use the fiber norm bound on the other charges. If the charge probability density is bounded near zero, choosing \(\eta=\epsilon^{1/3}\) in fixed units gives \(O(\epsilon^{1/3})\) uniformly on the reference interval. For arbitrary real-scalar charge probability densities the right side can be made small by choosing \(\eta\to0\) and \(\epsilon/\eta^2\to0\). No spectral atom at zero is present in the real-scalar representation.

Equations (1)–(5) hold for the fixed logarithmic canonical chart reciprocal ordering on positive reference-time intervals. The self-consistent quantum spacetime limit at the zero-area endpoint of the coupled classical geometry requires additional analysis.

## Replay

The standard-library companion checks two pinned source documents, the classical square identity, the Gaussian convolution threshold and its charge limits, the momentum-escape limit in the symbol, and inverse-form trace bounds on finite matrix examples.

~~~sh
python3 -B ch39-radiation-charged-reciprocal-spectrum.py
~~~
