# Finite-energy reconstruction from late radiation stress snapshots

Let \(g_0=(At)^2(-dt^2+dx^2)\), with \(A>0\), and use the massless minimally coupled scalar. Compare either the incoming conformal vacuum or the Gaussian velocity state that supports the specified exact semiclassical radiation background. Take a real conformal direction \(u\in C_c^\infty((a,b);H^2(\mathbb R^3))\). Its spatial derivatives through order two are square integrable. The observation is the renormalized first variation of either the stress trace or the comoving energy on each of a common set of late all-space slices. The result uses \(T>b\) for the vacuum and \(T\ge b+\eta_0\), \(\eta_0<a\), for the exact state. An infinite set of distinct times determines \(u\) from either observable. At a finite set of times the compactly supported examples that annul both observables through any fixed finite time-jet order still apply. [Vacuum compact construction](https://github.com/the-omega-institute/trureturing-experiments/blob/daec6a1ca35dbf50120d623ab9f2d68031ceaf6d/experiments/quantum-geometry/radiation-snapshot-kernel/README.md) · [Exact-state compact construction](https://github.com/the-omega-institute/trureturing-experiments/blob/df0752e3e7bc30b9a03ebecd9e9d01ccc7b3fd6a/experiments/quantum-geometry/radiation-exact-spatial-energy/README.md)

## Fourier amplitudes in reciprocal time

Write \(V=s^{-1}(\partial_s^2-\Delta)(su)\), \(\kappa=|k|\), and \(w(s,k)=\widehat V(s,k)\). Plancherel gives \(w\in L^2(ds\,dk)\) with a common compact support in \(s\) strictly inside \((a,b)\). For each fixed late time the Fourier responses are obtained by multiplying \(w\) by the retarded kernels and integrating in \(s\). On each bounded annulus \(0<\epsilon\le |k|\le R\) the kernels and their required time derivatives are bounded. These formulas extend there from smooth data by \(L^2\) continuity. They define spatially distributional observations, including for \(H^2\) inputs. For almost every \(k\), \(w(\cdot,k)\) is compactly supported and integrable by Cauchy–Schwarz on \((a,b)\). Choose a countably infinite subsequence of observation times. All zero observations on it give the same full-measure set of spatial frequencies by taking a countable intersection on a countable annular cover.

For \(\kappa>0\) put \(q=1/t\), \(r=t-s\), and \(R_s(q)=q/(1-sq)=r^{-1}\). The vacuum Wick kernel is \((\mathfrak h/2)\cos(\kappa r)/r\). The Gaussian state's Wick contribution is a multiple of \(\operatorname{sinc}(\kappa r)\) with coefficient \(2[(L-\gamma/s+\gamma/t)-\gamma/r]\). Its additional \(2Dsr\,\operatorname{sinc}(\kappa r)\) term gives the retarded free solution \(2Dtu\) and vanishes at late times. The exact energy uses the same sine and cosine, because the smooth-state energy formula has only the multipliers
\[
 M=\frac{R_s(q)}{\kappa}\sin(\kappa r),\qquad
 M'=R_s(q)\cos(\kappa r)-\frac{R_s(q)^2}{\kappa}\sin(\kappa r)
\]
times coefficients made from
\[
 \begin{aligned}
 C&=Ds+(L-\gamma/s+\gamma q)R_s(q)-\gamma R_s(q)^2,\\
 J(r)-J(t)&=-Ds-\gamma R_s(q)^2+\gamma q^2,\qquad
 J'(s)=D+2\gamma/s^3.
 \end{aligned}
\]
Here \(\gamma=\mathfrak h/360\) for the exact state and the vacuum corresponds to \(D=L=\gamma=0\). The radial formulas use no spatial derivatives of \(w\). Each rational coefficient is holomorphic at \(q=0\) with uniform series on the compact \(s\) support for \(|q|\) sufficiently small. After writing the oscillatory factors as \(e^{\pm i\kappa t}e^{\mp i\kappa s}\), integration preserves holomorphy. Taking the trace uses \((\partial_t^2+\kappa^2)(\widehat F/t)\) where \(\widehat F\) is the normalized Wick response. Vacuum energy adds polynomial-in-\(q\) factors and a first time derivative to its own Wick response. Both operations preserve the two-amplitude representation since
\[
 \partial_t(e^{\pm i\kappa t}A(q))
   =e^{\pm i\kappa t}\big(\pm i\kappa A(q)-q^2 A'(q)\big).
\]
Consequently each stress reading, up to a nonzero late normalization, has the form \(e^{i\kappa t}A_k(1/t)+e^{-i\kappa t}B_k(1/t)\), with both amplitudes holomorphic near zero. [Vacuum stress kernels](https://github.com/the-omega-institute/trureturing-experiments/blob/af357c7056087a3f74aa5fb062b4603c4fdb3b46/experiments/quantum-geometry/radiation-spatial-trace-return/README.md) · [Exact-state Wick kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/4d91467efe6d4688bd782aace1e0a4f703bd8cbf/experiments/quantum-geometry/radiation-exact-spatial-return/README.md)

## An unbounded sequence

From an unbounded time set choose \(T_n\to\infty\) with \(T_{n+1}-T_n\ge n\). At a fixed frequency where the reading vanishes on this sequence, either both amplitudes vanish identically near zero or both are nonzero with the same order of vanishing there. Indeed \(|A_k(1/T_n)|=|B_k(1/T_n)|\), and a nonzero holomorphic function has a finite leading order and no accumulating zeros near zero. In the latter case
\[
 e^{2i\kappa T_n}=-B_k(1/T_n)/A_k(1/T_n)
\]
converges to the negative ratio of the two leading coefficients.

The measurable set of frequencies \(\kappa>0\) with this phase convergence is Lebesgue null. Let \(E\) be its intersection with \((0,R)\). Dominated convergence gives
\[
 \int_E |e^{2i\kappa T_{n+1}}-e^{2i\kappa T_n}|^2\,d\kappa\ \longrightarrow\ 0.
\]
The same integral is \(2|E|-2\operatorname{Re}\int_E e^{2i\kappa(T_{n+1}-T_n)}\,d\kappa\). The second term tends to zero by the Riemann–Lebesgue lemma applied to the integrable indicator of \(E\). Thus \(|E|=0\) for every finite \(R\). Polar integration gives the corresponding null set of spatial frequencies. Almost everywhere in \(k\), the amplitudes are both zero and the full reading vanishes identically at sufficiently late times. [Riemann–Lebesgue lemma for integrable functions](https://www2.math.upenn.edu/~gressman/analysis/14-fourier.html)

If the observation times instead have a finite accumulation point, the fixed-\(k\) kernel is holomorphic at that point and the identity theorem applies directly. For vacuum samples accumulating at \(b\), the common support of \(w\) ends strictly before \(b\). For exact-state samples accumulating at \(b+\eta_0\), the rational late formula likewise extends to a neighborhood of that point.

## Source recovery by the jump

The Wick transform is analytic on \(\mathbb C\setminus([a,b]\cup\{0\})\). Modulo holomorphic terms near \([a,b]\), it equals \(c_*\int w(s,k)/(t-s)\,ds\), with \(c_*=\mathfrak h/2-2\gamma\), which is strictly positive in both states. The upper-minus-lower boundary jump on the source interval is \(-2\pi i c_*w\), also for \(L^2\) source densities. Indeed the difference of the two simple kernels at imaginary offsets \(\pm\varepsilon\) is \(-2\pi i\) times the Poisson approximate identity, which converges in distributions. Division by \(t\) and the trace differential operator on these boundary distributions give the trace jump \(-2\pi i c_*(\partial_s^2+\kappa^2)(w/s)\). A zero trace response on the analytic domain thus makes \(w/s\) solve the homogeneous second-order equation in distributions. Such a solution is smooth and its compact temporal support forces it to vanish. One can see smoothness by factoring the operator into \((\partial_s-i\kappa)(\partial_s+i\kappa)\) and using the integrating factor for each first-order equation.

For energy the simple and double Cauchy terms have coefficients \(d/t^2-d\kappa^2/3\) and \(d/t\), respectively, with \(d=\mathfrak h/4-\gamma>0\). Integration by parts in \(s\) makes the jump of the double kernel \(+2\pi i w'\) in distributions. Vanishing energy therefore gives \(w'=(1/s-\kappa^2s/3)w\) on \((a,b)\). Dividing by \(s e^{-\kappa^2s^2/6}\) gives a constant distribution, and compact support gives zero. In both cases Plancherel now gives \(V=0\), and free Cauchy uniqueness with zero incoming data gives \(u=0\). [Energy jump](https://github.com/the-omega-institute/trureturing-experiments/blob/df0752e3e7bc30b9a03ebecd9e9d01ccc7b3fd6a/experiments/quantum-geometry/radiation-exact-spatial-energy/README.md#the-jump-of-the-full-energy)

## A smooth spatially decaying counterexample with singular spectrum

Fix \(\kappa_0>0\). Take a nonzero real \(f\in C_c^\infty((a,b))\) and multiply it by the real smooth radial function \(j(x)=\operatorname{sinc}(\kappa_0|x|)\). The spatial factor \(j\) is the spherical average of plane waves of modulus \(\kappa_0\), so the response is \(j(x)\) times the scalar temporal response at \(\kappa_0\). The source time profile is \(s^{-1}(\partial_s^2+\kappa_0^2)(sf)\), which is nonzero by compact support and homogeneous ODE uniqueness. Its single-frequency trace or energy response cannot vanish identically late by the respective jump equation.

For each chosen state and each chosen observable the response is real. Its two-amplitude representation may be taken with \(B(q)=\overline{A(\bar q)}\), by forming the amplitudes directly from real cosine and sine coefficients. It consequently has leading form
\[
 2t^{-m}\operatorname{Re}(a_0e^{i\kappa_0 t})+O(t^{-m-1}),
 \qquad a_0\ne0 .
\]
At times separated by \(\pi/\kappa_0\) where the leading real part has alternating maximal signs, all sufficiently late responses alternate signs. By continuity, there is an exact zero between each consecutive pair. These form infinitely many distinct all-space zero slices for this observable. The observation sequence can depend on the pulse and the chosen observable. Although \(j(x)=O(|x|^{-1})\) and \(j\in L^p\) for \(p>3\), its Fourier distribution is supported on a single sphere and it is outside \(L^2\). In particular pointwise spatial decay alone allows this failure.

## Replay

The standard-library replay evaluates the phase-distance integral on a bounded interval and compares its mass limit with its closed form. It evaluates both stress responses from a smooth compact time profile in a fixed nonzero spatial mode, using the reciprocal-time form of the kernels. Each response exhibits four bracketed late zeros. The exact-state coefficients in the replay are a finite algebraic fixture. The analytic argument above uses the physical state's constants and all admissible observation sequences.

Supply the exact-state trace, exact-state energy, and vacuum stress READMEs from the pinned links, in that order.

```sh
python3 ch39-radiation-finite-energy-snapshot.py trace.md energy.md vacuum.md
```
