# Compact-return rigidity on the pure exact radiation state

Take the pure quasifree Hadamard state realizing spatially flat radiation \(a_0(t)=At\) with a real massless minimally coupled scalar, \(\gamma=\hbar/(1440\pi^2)>0\), and late Wick profile \(Dt-\gamma/t^2\). For a positive conformal factor \(a=At(1+u)\) with \(u\in C_c^\infty((a_1,b)\times U)\), \(\eta_0<a_1<b\), transport the same incoming state on \(a\) and \(a_0\). Use the same local stress prescription and compare the two states on the common late geometry. If either the spatially integrated comoving energy difference or the spatially integrated stress trace difference vanishes on a sequence of late times tending to infinity, then \(a=At\) everywhere. [Pure radiation state](https://github.com/the-omega-institute/trureturing-experiments/blob/4524362b2971de8ba6f0ac5e77aae3be58abdd20/experiments/quantum-geometry/radiation-pure-infrared-anomaly/README.md) · [Mixed-state transport argument](https://github.com/the-omega-institute/trureturing-experiments/blob/61ac6cbb46fb731054926422b89a728d1b716a46/experiments/quantum-geometry/radiation-reciprocal-integrated-tail/README.md)

## The extra stationary covariance

Put \(\mathfrak h=\hbar/(4\pi^2)\). In the radiation construction, the two radial variances of the conformal Cauchy position and velocity divided by \(r\) are \(A_f(r)\) and \(A_f(r)+f(r)/r^2\). This splits the two-point function into the vacuum, the added velocity covariance used in the mixed-state argument, and an additional stationary covariance with signed weight
\[
 w(r)=A_f(r)-\mathfrak h r,\qquad
 A_f(r)=\frac{2\mathfrak h^2r^4}
              {\sqrt{f(r)^2+4\mathfrak h^2r^6}+f(r)}.
\]
The stationary contribution is the sum of the propagated \(\cos(rs)e^{ir\omega\cdot x}\) and \(\sin(rs)e^{ir\omega\cdot x}\) covariances, each with weight \(w(r)\,dr\,d\omega/(4\pi)\).

Write \(Q=(\partial_t^2-\Delta)a/a\). For either incoming mode, its disturbance data at \(b\) are obtained by the \(Q\)-source Duhamel integrals against \(\sin(r(b-s))/r\) and \(\cos(r(b-s))\). Compare the two quadratic evolutions using free terms, cross terms and disturbance squares. The constant cross terms converge under radial integration, since \(w(r)=O(r)\) near zero and has every moment at high radius. For the squares, the position and velocity disturbance data are smooth with bounded spatial support independent of the incoming radius. Their Fourier transforms and fixed derivative norms are Schwartz with at most polynomial growth in the incoming radius. Spatial Plancherel cancels the outgoing \(r^{-2}\) in the sine-propagator square. The two oscillatory radial amplitudes then extend to the full real line as an even cosine amplitude and odd sine amplitude. They are Fourier transforms of compact distributions because they are products of Fourier transforms of compact data with polynomial factors. Incoming integration preserves the common support and finite order by the moment bounds. Thus the time-dependent part of these squares is zero at sufficiently late \(t\). The square constant is finite by the same Schwartz bounds.

For the cross term, let \(d_1^{\cos},d_2^{\cos},d_1^{\sin},d_2^{\sin}\) be the incoming cosine and sine disturbance data evaluated at the matching outgoing momentum \(r\omega\). Angle averaging gives the same value with or without real parts, since \(\omega\mapsto-\omega\) conjugates each Fourier coefficient. The coefficient of \(e^{-2irt}\) inside the real-part integral for the summed cross terms is
\[
 w(r)e^{ibr}\int\left[
    d_1^{\cos}+\frac{i}{r}d_2^{\cos}
    +i\left(d_1^{\sin}+\frac{i}{r}d_2^{\sin}\right)
   \right]\frac{d\omega}{4\pi}.
\]
This follows by expanding the cross products \(2\cos(rt)\cos(r(t-b))\), \(2\cos(rt)\sin(r(t-b))\), \(2\sin(rt)\cos(r(t-b))\) and \(2\sin(rt)\sin(r(t-b))\). The source combination is the propagated incoming mode \(P_+\) with data \(e^{irs+ir\omega\cdot x}\). Using \(\sin v+i\cos v=i e^{-iv}\), this coefficient is \(i c(r)H_+(r)\), with \(c(r)=w(r)/r\). Here \(H_\pm\) are the signed averaged amplitudes
\[
 H_\pm(r)=\int \frac{d\omega}{4\pi}\,ds\,dx\,
 e^{ir(s-\omega\cdot x)}Q(s,x)P_\pm(s,x;r,\omega)
\]
from the mixed-state argument, with incoming \(P_\pm=e^{\pm irs+ir\omega\cdot x}\).

## Real-axis continuation of the amplitude

The exact velocity spectrum on positive radius extends to the entire function \(f_{\rm ent}(z)=f_{\rm even}(z)-8\gamma z^3\), where \(f_{\rm even}\) is even and real on the real axis. The pure state's tuning of the coefficient of \(r^2f_0(r)\) changes the even part. Real \(f_{\rm ent}\) satisfies \(f_{\rm ent}(0)>0\) and \(f_{\rm ent}(-r)=f(r)+16\gamma r^3\) for \(r>0\). Therefore
\[
 c(r)=
 \frac{2\mathfrak h^2 r^3}
      {\sqrt{f_{\rm ent}(r)^2+4\mathfrak h^2r^6}+f_{\rm ent}(r)}
       -\mathfrak h
 \tag{1}
\]
is real analytic on the full real line. The radicand and denominator are strictly positive at every real \(r\), including zero. For \(r>0\), \(c(r)\) and \(c(-r)\) are bounded. For \(c(r)\) this follows from \(0\le A_f\le\mathfrak h r\). For \(c(-r)\) use \(f_{\rm ent}(-r)\ge16\gamma r^3\) in (1).

The summed positive-radius oscillatory amplitude \(G(r)\) includes the vacuum, the velocity cross term and \(i c(r)H_+(r)\). The first two extend to entire functions. The additional term extends real analytically along the real line by (1). The amplitudes and every fixed real derivative decay rapidly as \(r\to+\infty\). For the vacuum this is the positive-radius radial scattering estimate. For the velocity part the compact-mode amplitudes and their fixed radial derivatives have polynomial bounds by the same Duhamel and Cauchy estimates. The velocity spectrum and its real derivatives are rapidly decreasing there. For the inverse cosine correction this follows distributionally by differentiating in the frequency: the \(j\)-th derivative is the Fourier transform of a multiple of \(s^j F''(s)\). Sufficiently many ordinary time derivatives of this smooth function are integrable, since on the tails \(F''=-6\gamma/s^4\). Away from zero frequency their transforms give arbitrary inverse powers. The positive envelopes and their derivatives obey the same rapid bounds from their scaled bump series. For \(c(r)\) at large positive \(r\), use the equivalent expression \(\sqrt{\mathfrak h^2+v^2}-v-\mathfrak h\), \(v=f(r)/(2r^3)\), which gives bounded fixed derivatives. The derivatives of \(H_+\) are rapidly decreasing: differentiate its finite-time transport expansion and use compact time integration by parts in \(e^{2irs}\), increasing the transport order to absorb any polynomial loss in the differentiated remainder. Equivalently \(H_+\) is the direct vacuum pairing amplitude before normalization, with the established radial estimates. Near zero the Gaussian velocity cross term remains smooth because the \(q=0\) mode returns and its angle-averaged real data are even with a double zero. [Vacuum radial estimates](https://github.com/the-omega-institute/trureturing-experiments/blob/8760914cba050d78d61b8476d2273240a6ef49e0/experiments/quantum-geometry/radiation-vacuum-nonlinear-trace/README.md)

## All reciprocal-time coefficients and the stress readings

For sufficiently late \(t\) the full Wick difference has the form
\[
 Z(t)=Z_\infty+\operatorname{Re}\int_0^\infty e^{-2irt}G(r)\,dr .
\]
The free square evolution and all the identities above apply on any fixed smooth compact pulse. Repeated integration by parts on the half-line gives a complete asymptotic expansion with coefficient of \(t^{-n-1}\) equal to
\[
 2^{-n-1}\operatorname{Re}\big(i^{-n-1}G^{(n)}(0)\big).
\]
Doing the same on the amplitudes \((-2ir)^jG(r)\), \(j=1,2\), gives the termwise first and second time derivatives to every fixed order. Their remainders follow from the \(L^1\) derivative bounds on the positive line. In particular \(Z_\infty\) is the constant Wick limit. For each coefficient \(z_m\) of \(t^{-m}\) in \(Z\), the two exact identities give \((m+1)z_m/2\) at \(t^{-m-2}\) in \(E-E_\infty\) and \((m+1)(m+2)z_m/2\) at \(t^{-m}\) in \(K\). None of these multipliers vanishes for \(m\ge0\).

A nonzero leading term of any order would make the corresponding real stress reading nonzero for all sufficiently late times. Zeros on an unbounded sequence therefore give \(z_m=0\) for every \(m\) for either reading, and also \(E_\infty=0\) if the energy is the chosen reading. In particular the Wick expansion requires
\[
 G^{(n)}(0)=(-1)^n\overline{G^{(n)}(0)} \qquad(n\ge0).
\]
Real analyticity propagates \(G(-r)=\overline{G(r)}\) from zero to the full real axis. This argument needs no convergence of the reciprocal-time expansion.

The angle-averaged quadratic vacuum amplitude and even-spectrum cross contribution already have this parity. The remaining mixed-state part has the form \(i[(\mathfrak h-4\gamma)H_++4\gamma H_-]\), and the stationary correction adds \(i c(r)H_+\). Since \(H_\pm(-r)=\overline{H_\pm(r)}\) from real \(Q\), the parity identity is
\[
 \left[\mathfrak h-4\gamma+\frac{c(r)+c(-r)}2\right]H_+(r)
       +4\gamma H_-(r)=0\qquad(r>0).
\]
The bounded coefficient and \(H_+(r)=O(r^{-2})\) force \(H_-(r)=O(r^{-2})\). The same first forward transport coefficient as in the mixed state is \(-1/4\) times the integral of the squared real light-ray integrals of \(Q\). It must vanish. The light-ray Fourier slice and compact time support then give \(Q=0\). Free Cauchy uniqueness with \(a=At\) on the shared incoming region gives \(a=At\) everywhere.

## Replay

The companion checks the pure covariance split, the signed root, the stationary cross phase, and the parity relation on an explicit rational fixture. It uses the pure reference construction and the mixed-state result as pinned inputs.

    python3 ch39-pure-radiation-compact-return.py pure.md mixed.md
