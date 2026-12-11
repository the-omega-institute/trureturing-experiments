# Radiation-density clock drift on the exact infrared background

Use the exact flat continuum radiation solution \(a_0=A\eta\) with the incoming conformal vacuum and the positive Gaussian velocity spectrum. Fix a strictly positive classical radiation constant \(C_{\rm r}=a^4\rho_{\rm r}\) and zero incoming metric perturbation. For a compact source with zero growing projection, let \(W(t)=\eta^{-1/2}(u''+2u'/\eta)\), \(t=A\eta^2/2\), where \(u\) is the relative scale-factor perturbation. The exact compatible tail is \(W(t)=a_{\rm tail}t^{-9/4}+O(t^{-11/4})\). [Infrared compatible decay](https://github.com/the-omega-institute/trureturing-experiments/blob/e3228a8056b1700c8f1a2552bb62d8f82befc645/experiments/quantum-geometry/radiation-exact-compatible-decay/README.md)

## Elapsed time and expansion at fixed density

Use the scalar clock \(T=\sqrt{C_{\rm r}/\rho_{\rm r}}/(2A)=a^2/(2A)\). Write \(\Delta(T)=\delta[\tau(T)-(T-t_i)]\) for the first variation of the proper time elapsed from the incoming reading \(t_i\). Let \(\delta H|_T\) be the first variation of the physical Hubble rate at that same density reading. The fixed-density identities are
\[
 \Delta(T)=Q[M_{5/4}(T)-T M_{1/4}(T)],\qquad
 \delta H|_T=\frac{Q}{2T}M_{1/4}(T),\qquad
 Q=\frac{(2/A)^{1/4}}{A},
 \quad M_j(T)=\int_{t_i}^T q^j W(q)\,dq .
\]
They follow from \(dT/d\tau=2TH\) and the zero-history integral for \(u\), which gives \(u+2t\partial_tu=Q M_{1/4}(t)\). These are kinematic identities on the perturbed fluid line. [Density-clock identities](https://github.com/the-omega-institute/trureturing-experiments/blob/87ce36bd950db60d52813c6447f4136235b05c62/experiments/quantum-geometry/radiation-compatible-clock/README.md)

Write \(M=M_{1/4}(\infty)\) and define the finite integral
\[
 K=\int_{t_i}^\infty\left[q^{5/4}W(q)-\frac{a_{\rm tail}}q\right]dq .
\]
Then \(M_{1/4}(T)=M-a_{\rm tail}/T+O(T^{-3/2})\) and \(M_{5/4}(T)=a_{\rm tail}\log(T/t_i)+K+O(T^{-1/2})\). In particular,
\[
 \Delta(T)=-Q M T+Q a_{\rm tail}\log(T/t_i)+Q(K+a_{\rm tail})+O(T^{-1/2}),
 \qquad
 \delta H|_T=\frac{Q M}{2T}-\frac{Q a_{\rm tail}}{2T^2}+O(T^{-5/2}).
\]
For \(M=0\) and \(a_{\rm tail}\ne0\), the elapsed-time drift is logarithmic. Its difference between \(T\) and \(bT\) at fixed \(b>1\) tends to \(Q a_{\rm tail}\log b\). The associated Hubble variation has order \(T^{-2}\). These quantities are first variations evaluated at scalar density readings.

## Independent control by compact sources

The compatible equation imposes the moment \(L(W)=\int(2Cq^{1/4}+b_0(q))W(q)\,dq=0\) and gives \(a_{\rm tail}=-(2C)^{-1}\int b_2(q)W(q)\,dq\). Here \(b_0,b_2\) are the separated infrared kernel weights from the decay calculation and \(C>0\). As \(q\to\infty\), \(b_0(q)\sim d_0 q^{-1/4}\), \(b_2(q)\sim d_2 q^{3/4}\), with \(d_0d_2\ne0\). Consequently the three functions \(2Cq^{1/4}+b_0(q)\), \(q^{1/4}\), \(b_2(q)\) are linearly independent on every sufficiently late tail. Indeed a linear identity first forces the coefficient of \(b_2\) to vanish. The \(q^{1/4}\) term then forces the two remaining coefficients into the proportion leaving only a multiple of \(b_0\), which is nonzero.

Choose three evaluation points on that tail giving an invertible three-by-three matrix. Replace point evaluations with narrow nonnegative unit-integral smooth bumps about those points. Continuity keeps the moment matrix invertible. Two compact trial responses satisfying \(L=0\) then give independent output pairs \((M,a_{\rm tail})\). For each trial response the corresponding induced source may have a tail. The truncation and growing-projection compensation of the compatible decay proof replace it by a compact compatible source and preserve convergence of both moments. The two resulting pairs remain independent for sufficiently late cutoffs. Linear combinations of these signed compact sources realize any prescribed pair \((M,a_{\rm tail})\). In particular a source can give pure logarithmic late drift or a nonzero linear term with vanishing logarithmic coefficient.

## Replay

The replay verifies the independent moment rows in rational arithmetic and checks the logarithmic and expansion coefficients on a compatible power-tail fixture. The source construction above gives those coefficients for causal solutions with smooth compact forcing.

~~~sh
python3 -B ch39-radiation-infrared-density-clock.py
~~~
