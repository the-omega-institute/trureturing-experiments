# Compact retuning of the first-order outgoing tensor wave

Use the expanding radiation branch with one massless conformal scalar, fixed incoming conformal vacuum, and a classical tensor perturbation \(h_0\) driven from zero data and compactly supported in \([a,b]\times\overline B_R\), with \(0<a<b\). Assume \(h_0\) is real, smooth, transverse and trace free (TT). Let \(W=\partial_t^2-\Delta\), \(P=W^2h_0\), \(a_0(t)=At\), \(A>0\), and \(C=32\pi G_{\rm N}b_0/A^2\), with \(b_0=1/(1920\pi^2)\). The normalized first-order wave \(w_1=t h_1\) is sourced by the local terms and by \(-C(K_{\mu,|q|}*P)(t,q)/(2t)\), using the causal conformal logarithm. Let \(v_{\rm sc}\) be its unique late free wave in the class of spatial \(L^2\) half-wave coefficients. [First-order scattering equation](https://github.com/the-omega-institute/trureturing-experiments/blob/517e98774af5bb334c96e7881104873268f0d2e4/experiments/quantum-geometry/radiation-first-order-scattering/README.md) · [Anderson, Molina-París and Mottola, Eqs. (3.5)–(3.7) and Appendix A](https://arxiv.org/abs/0907.0823)

There exists a smooth real TT order-one external stress supported in the **same** \([a,b]\times\overline B_R\) that cancels \(v_{\rm sc}\) if and only if
\[
 B(\omega,q)=iC\int_a^b\frac{\sin(\omega u)}{u}P_x(u,q)\,du
       =0\qquad\text{at all }(\omega,q)\text{ with }\omega=\pm|q|,\ q\ne0.
 \tag{1}
\]
Here a subscript \(x\) denotes the unitary spatial Fourier transform and a hat denotes the additional time transform with phase \(e^{-i\omega u}\). The adjustment cancels the outgoing free component. The late forced remainder computed from \(h_0\) persists for every nonzero compact history because an order-one compact external source changes the free wave only after its support.

## Necessity from the branch at zero frequency

For zero incoming wave data, the \(e^{ikt}\) free coefficient of \(w_1\), \(k=|q|>0\), is \(\widehat F_1(k,q)/(2ik)\). The \(e^{-ikt}\) coefficient is \(-\widehat F_1(-k,q)/(2ik)\). A compact correction to the mixed external stress adds a compact normalized source \(16\pi G_{\rm N}t a_0(t)^2\Pi_1(t,x)\). Its null transform on \(q=z\theta,\ \omega=z\) for any unit \(\theta\) extends to an entire function of \(z\). Every local term has the same property, since it acts on the compact history or compact external force. The nonlocal term restricted to any finite interval has bounded spatial support by finite speed of the wave cosine; its finite part acts locally at zero lag by subtraction. Its transform on such a complex line is therefore entire as well.

Fix \(c>b\) and integrate the nonlocal late source over \(t\ge c\). Initially take \(z>0\) and \(q=z\theta\). On the signed null line
\[
 e^{-izt}\cos(z(t-u))
   =\tfrac12 e^{-izu}\big(1+e^{-2iz(t-u)}\big).
\]
The first term multiplies a convergent integral with no \(z\) dependence. The second uses
\[
 \int_{c-u}^\infty \frac{e^{-2izs}}{s(s+u)}\,ds
 =\frac{E_1(2iz(c-u))-e^{2izu}E_1(2izc)}u.
 \tag{2}
\]
This formula follows by partial fractions for \({\rm Im}\,z<0\) and extends to the real ray by continuity of the original integral. The principal exponential integral has the expansion
\[
 E_1(w)=-\gamma_{\rm E}-\log w
       +\int_0^1 \frac{1-e^{-wr}}r\,dr .
\]
The last term is entire. Its use in (2), with \(a>0\) and \(c-b>0\), shows that the full numerator on the ray is analytic at zero plus \(B(z,z\theta)\log(2iz)\), with the same \(B\) as in (1). The choice of units inside the logarithm changes only the analytic part. If \(B(z,z\theta)\) is nonzero, its first nonzero Taylor coefficient produces a power times \(\log z\) along the positive ray. Such a term cannot be canceled by the analytic transform of a compact correction. Continuity of the forcing transforms at every \(q\ne0\) permits this ray argument even if free cancellation is posed in \(L^2\). When the positive sheet vanishes for every \(q\ne0\), reality gives the negative sheet by conjugacy and \(q\mapsto-q\). [NIST DLMF, principal exponential integral](https://dlmf.nist.gov/6.2)

## Sufficiency with the original time band and spatial ball

Construct a source in physical space that has the same on-shell transform as the normalized nonlocal source. For \(v>0\), set
\[
 \begin{split}
 S_+(v,x)={}& C\big(\log(\mu v)+\gamma_{\rm E}\big)\frac{P(v,x)}v\\
 &+\frac{C}{2}\int_0^\infty\left[
       \frac{P(v-2r,x)}{v-r}-\frac{P(v,x)}{v+r}
       \right]\frac{dr}{r}.
 \end{split}
 \tag{3}
\]
Extend the shifted term by zero when \(v-2r\) is outside the positive support. On the shifted term's support \(v-r=(v+(v-2r))/2\ge a\). Set \(S_+=0\) at \(v\le0\). This construction keeps the spatial support in the original ball and is real and TT. It is smooth. The difference at \(r=0\) removes the \(1/r\) singularity, large \(r\) gives an integrable \(r^{-2}\) term on bounded \(v\) intervals, and all derivatives on a bounded positive-time interval follow by the same subtraction. It vanishes for \(v<a\).

To verify its on-shell transform, first cut the retarded convolution at lag \(r=\delta>0\) and retain its local counterterm \(C(\log(\mu\delta)+\gamma_{\rm E})P(v)/v\). On either real null sheet the cosine, combined with the temporal Fourier phase, gives two terms with phases \(e^{-i\omega u}\) and \(e^{-i\omega(u+2r)}\). Move these two contributions to \(v=u\) and \(v=u+2r\), respectively. The finite cutoff version of (3) then has \(\log(\mu(v+\delta))\) in the local term and lower integral limit \(\delta\). The elementary integral \(\int_\delta^\infty dr/[r(v+r)]=v^{-1}\log((v+\delta)/\delta)\) gives this regrouping. The cutoff expressions converge in time \(L^1\) at fixed real \(q\) on both sides. Their small-lag removed part is \(O(\delta)\) on a fixed time band by the first-order difference estimate, and their other terms already converge. Thus (3) has the required equal null transforms.

For \(v>b\), substitution \(u=v-2r\) in (3) gives the exact tail
\[
 S_+(v,x)=C\int_a^b \frac{P(u,x)}{v^2-u^2}\,du .
 \tag{4}
\]
Define the smooth compact real TT source \(D\) by its time distribution formula
\[
 D(v,x)=\frac C2\int_a^b \frac{P(u,x)}u
                 [\delta_{-u}(v)-\delta_u(v)]\,du .
\]
Its transform is \(B\). By (1) the retarded solution \(H\) of \(WH=D\) has both free coefficients zero, so \(H\) has compact support in \([-b,b]\) in time. It is smooth, real and TT by wave uniqueness and has bounded spatial support by finite propagation. It stays in the original ball. In each exterior half-space, the partial Fourier transform in time and the two tangential variables reduces \(WH=0\) to a constant-coefficient normal ODE. It vanishes for large normal coordinate, so uniqueness gives zero throughout the half-space. Intersecting these bounds yields the ball. [Compact TT wave division](https://github.com/the-omega-institute/trureturing-experiments/blob/cf60affd619e4aee3dc2e179611fe3be0d62c84b/experiments/quantum-geometry/conformal-tt-null-tail/README.md)

Take \(J(v,x)=-{\rm pv}\int H(u,x)/(v-u)\,du\). The principal value of this compact smooth input is smooth, as seen by a symmetric subtraction at zero lag and shifting each time derivative to \(H\). It preserves the spatial support and TT conditions, and commutes with \(W\). For \(v>b\) this gives
\[
 WJ=-\int\frac{D(u,x)}{v-u}\,du
     = C\int_a^b\frac{P(u,x)}{v^2-u^2}\,du .
\]
Choose a smooth \(\chi\) with \(\chi=0\) for \(v\le a\) and \(\chi=1\) for \(v\ge b\). Then \(S_+-W(\chi J)\) is smooth and supported inside the original cylinder. The subtracted term has zero null transform. At a fixed nonzero null frequency, integration by parts leaves only the boundary \(e^{-i\omega v}[(\chi J)' + i\omega(\chi J)]\), which vanishes by the past cutoff and the future decay \(J=O(v^{-1})\), \(J'=O(v^{-2})\). The source \(W(\chi J)\) itself is integrable in time by (4) and boundedness on finite intervals.

Add the original compact local sources to \(S_+-W(\chi J)\). Negating the result and dividing by \(16\pi G_{\rm N}v a_0(v)^2\) on the positive-time band gives the desired external mixed TT correction. The construction applies to the closed cylinder, including a history whose support reaches \(b\).

## Both behaviors occur at every tail order

On the real positive null sheet, with \(k=|q|\), the witness also has the form
\[
 B(k,q)=\frac{iC}{2}k^5\int_{-1}^1(1-y^2)^2\widehat h_0(ky,q)\,dy .
\]
For any \(m\ge0\), let \(f\) be a compact product bump acted on by the homogeneous degree-four TT symbol of the compact-history experiment, and let \(h_0=W^m f\). Choose a ray \(q=k\theta\) where that symbol is nonzero. If both bumps have nonzero integral, the coefficient of \(k^{2m+9}\) in \(B(k,k\theta)\) is nonzero. It is proportional to the TT symbol and the positive integral \(\int_{-1}^1(1-y^2)^{m+2}\,dy\). Thus every compact-history tail order has an example that forbids compact retuning.

In the other direction, choose compact real TT \(g\) with nonzero zeroth null trace, for example from those same bumps, and set
\[
 h_0=W^m\big[W(ug)-(2m+6)\partial_u g\big].
\]
With \(p=|q|^2-\omega^2\), one has \(p^2\widehat h_0=i\partial_\omega(p^{m+3}\widehat g)\). Its integral from \(-|q|\) to \(|q|\) vanishes and hence \(B\) vanishes on both sheets. The simple roots of \(p\), and the nonzero \(\pm |q|\) factor of the derivative term where \(g\) has nonzero null restriction, give \(h_0\) exact null vanishing order \(m\). These are retunable examples of every order in the same support. The witness resolves cancellation of the first-order free outgoing wave. The finite-coupling evolution remains open.

## Replay

Run the following from this directory.

    python3 ch39-radiation-compact-retuning.py

The script computes rational enclosures of the sine-weighted branch witness for both signs of the frequency and the first four cancellation orders. Each pair contains a nonzero witness and an exact zero consistent with the analytic retunable family. A second check verifies the late shifted kernel and the reflected source identity.
