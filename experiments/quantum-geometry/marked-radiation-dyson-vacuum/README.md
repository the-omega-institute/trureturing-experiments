# The second Dyson vacuum phase of the marked scalar cubic

A real compact smooth time window gives the marked three-scalar cubic a square-summable first-order vacuum output. The second time-ordered vacuum coefficient has a divergent imaginary part under a sharp spatial cutoff. Its leading term is positive and grows as \(R^{18}\). [Research issue #2212](https://github.com/the-omega-institute/trureturing-experiments/issues/2212) · [The marked cubic and its first-order graph](https://github.com/the-omega-institute/trureturing-experiments/pull/2201)

## The all-creation symbol

Use the expanding marked ADM radiation barotrope with fixed material density, homogeneous log-volume clock, and the fixed linear scalar curvature chart. The free frequencies are \(\omega_k=c|k|\) on nonzero torus modes, with \(c=1/\sqrt3\). Write \(t=\eta-\eta_{\rm B}>0\), \(a=a_{\rm rad}t\), \(H=1/t\), \(L=(3M c a_{\rm rad})^{-1}\), and \({\cal V}=(2\pi)^3\), where \(M=M_P\). Set
\[
 P_*=\frac{M^2a_{\rm rad}^2L^3}{4c^{7/2}\sqrt{2{\cal V}}}.
\]
Restrict all three interaction momenta to length at most \(R\), and insert a fixed real nonzero window \(f\in C_c^\infty((0,\infty))\). The second vacuum coefficient can be defined in a finite mode and occupation projection containing the vacuum and the three-particle intermediate states.

Let the three created momenta sum to zero, and call their lengths \(K,P,Q\). Write \(S_0=K+P+Q\), \(\Omega=c S_0\), and \(C=|p\times q|^2\); it is the same squared area for each pair. Traces of the same scalar polarizations and the same ordered connection identity apply to these three signed vectors. In the all-creation row the temporal multipliers are \(\lambda=(icK,icP,icQ)\). If \(\sigma_j\) are their elementary symmetric functions, then
\[
 \sum_a r_a^2(\lambda_b-2H)(\lambda_c-2H)
 =-\frac{\sigma_1\sigma_3}{c^2}
   +\frac{2H}{c^2}(\sigma_1\sigma_2-3\sigma_3)
   +4H^2\sum_a r_a^2 ,
\]
with \(r=(K,P,Q)\) and \(b,c\) the remaining legs. Here \(\sigma_1\sigma_3=c^4 S_0 KPQ\). The first term is \(-c^2 S_0 KPQ\) and enters the normalized raw bracket with factor \(-C/(72H^3)\). The geometric momentum term has one lower degree and the remaining terms have at most six powers before oscillator normalization. [Exact scalar angular terms](https://github.com/the-omega-institute/trureturing-experiments/pull/2199)

In the bracket convention of the scalar calculation, the full polarized coefficient is twice the ordered coefficient since the latter divides the six assignments by two. For distinct created modes, the vacuum matrix element before the free phase is
\[
 A_{\{k,p,q\}}(t)=\frac{P_* c^2}{36}\,t^5 C S_0 \sqrt{KPQ}
                     +O(S_0^{11/2}).
\]
The leading term is real. The amplitude and any fixed number of its time derivatives are \(O(S_0^{13/2})\) on the support of \(f\). These estimates are uniform even when one leg is small. The two larger radii are comparable by the triangle inequality, the smallest is at least one, and the triangle together with that lower bound gives \(\sum r_a^2\lesssim KPQ\). Pairwise products have the same bound. The lower-order trace terms are therefore \(O(KPQ)\); multiplying by the squared area and dividing by \(\sqrt{KPQ}\) gives at most \(O(S_0^{11/2})\). The geometric term has the same bound and the other remainder is smaller.

For a repeated mode \(v\) of multiplicity \(m_v\), divide the full labeled coefficient by \(\sqrt{\prod_v m_v!}\) to obtain the normalized vacuum matrix element. In a sum over triples this gives exactly \(1/6\) of the ordered sum of squares of full labeled amplitudes, since the number of orderings is \(6/\prod_v m_v!\). The leading area term vanishes on repeated-mode triples.

## Time ordering and the sharp cutoff

Put \(b_\tau(t)=f(t)A_\tau(t)\) for each normalized unordered vacuum triple \(\tau\) inside the cutoff. Its interaction-picture creation amplitude includes the phase \(e^{i\Omega_\tau t}\). Thus the second coefficient of the vacuum survival amplitude is
\[
 d_R=-\sum_\tau\int_{s<t}\overline{b_\tau(t)}\,b_\tau(s)
                     e^{-i\Omega_\tau(t-s)}\,ds\,dt .
\]
Adding this expression to its conjugate joins the two complementary regions of the time square. In particular,
\[
 \operatorname{Re} d_R=-\frac12
     \sum_\tau\left|\int b_\tau(t)e^{i\Omega_\tau t}\,dt\right|^2 .
\]
The sum converges as \(R\to\infty\), by smooth time decay at the positive sum frequency and polynomial symbol growth.

For the imaginary part, integrate the inner integral by parts in \(s\). Its boundary at \(s=t\) gives \(b_\tau(t)/(i\Omega_\tau)\). The lower boundary is zero. A second integration by parts bounds the remaining term by \(O(S_0^{13/2}/\Omega_\tau^2)\) uniformly on the time interval. Hence
\[
 d_R=i\sum_\tau\frac{1}{\Omega_\tau}\int |b_\tau(t)|^2dt+O(R^{17}).
\]
For each triple the integration error is \(O(S_0^{11})\), and there are \(O(R^6)\) triples. Replacing the unphased amplitude by its leading term gives the same error. The sign in the displayed diagonal term comes from \(-1/i=i\).

Define the compact region \(\mathscr D=\{(p,q)\in\mathbb R^6: |p|,|q|,|p+q|\le1\}\). In the continuum integral let \(P=|p|\), \(Q=|q|\), \(K=|p+q|\), \(S_0=K+P+Q\). Then
\[
 \operatorname{Im}d_R =
 R^{18}\,\frac{P_*^2c^3}{7776}
 \left(\int_0^\infty t^{10} f(t)^2dt\right)
 \left(\int_{\mathscr D}|p\times q|^4 S_0 KPQ\,dp\,dq\right)
 +O(R^{17}).
\]
Indeed the integrand is homogeneous of degree twelve, and the ordered pairs form a six-dimensional Riemann sum. The integrand is Lipschitz on the compact cutoff. A layer of thickness \(R^{-1}\) around the boundary has volume \(O(R^{-1})\) by applying the shell volume bound for each of \(|p|,|q|,|p+q|\) in turn. This gives the displayed Riemann error. Both integrals in the coefficient are strictly positive. The factor \(7776=6\cdot36^2\) includes the unordered triple count.

Multiplication of the finite-cutoff vacuum amplitude by \(e^{-i\lambda^2\operatorname{Im}d_R}\), for coupling parameter \(\lambda\), makes its second coefficient converge to the real expression above. This describes the scalar phase of the vacuum through second order in the given readout. Other second-order matrix elements and a renormalized nonlinear propagator remain open.

## Replay

    python3 -B ch39-marked-radiation-dyson-vacuum.py

The replay uses NumPy, SciPy and mpmath and reads the adjacent pinned nonplanar tensor script, optionally supplied by path. It checks the polarized tensor polynomial and repeated-mode weights. Independent quadrature at \(\Omega\approx504.6\) puts the time-ordered imaginary term within \(0.009\%\) of its equal-time approximation. The lattice sum with cutoff \(R=24\) is within \(1.35\%\) of the continuum leading coefficient.
