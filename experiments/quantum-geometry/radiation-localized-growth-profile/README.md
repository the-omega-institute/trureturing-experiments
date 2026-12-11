# Spatial profile of growth in the frozen radiation response

Use the Lorentz-invariant frozen scalar response with parameters \(C,\mu>0\) and positive growth rate \(m\), defined by \(m^2\log(m/\mu)=C\). Its retarded inverse is \(aK_{-m^2}\) plus a stable signed Klein–Gordon integral, where \(a=2/[1+\log(m^2/\mu^2)]>0\). A compact smooth spacetime forcing \(f\) is compatible with bounded response exactly when it is of the form \((\partial_t^2-\Delta-m^2)v\) for compact smooth spacetime \(v\). Here we determine the leading growth for any incompatible \(f\). [Causal frozen response and source compatibility](https://github.com/the-omega-institute/trureturing-experiments/blob/bd1ae287aa6e6e34d92c2ce9c34e5ec9ffd6dd8a/experiments/quantum-geometry/radiation-frozen-spacetime-response/README.md)

Use the spatial Fourier transform \(\widehat f(t,k)=\int e^{-ik\cdot x}f(t,x)\,dx\), with inverse factor \((2\pi)^{-3}\). For \(|k|<m\) write \(\lambda(k)=\sqrt{m^2-|k|^2}\). The growing amplitude of \(K_{-m^2}*f\) after the source is
\[
 A(k)=\frac{1}{2\lambda(k)}\int e^{-\lambda(k)s}\widehat f(s,k)\,ds .
\]
It is real analytic throughout the open ball because the source has compact spacetime support and \(\lambda>0\) on the ball. If every Taylor coefficient at zero vanished, analytic continuation on the connected ball would give \(A=0\). Compatibility of the compact source would follow. Thus an incompatible source has some finite order \(q\ge0\) at zero. Let \(P_q(k)\) be its first nonzero homogeneous Taylor polynomial.

Writing \(W\) for the full frozen response, one has
\[
  t^{(3+q)/2}e^{-mt} W(t,\sqrt t\,x)
  \ \longrightarrow\
  a\,{\cal F}^{-1}\!\left[P_q(v)e^{-|v|^2/(2m)}\right](x)
  \quad\text{in }L^\infty_x\text{ and }L^2_x. \tag{1}
\]
The limit is a nonzero differential operator applied to a Gaussian. The full response therefore has a supremum norm asymptotic to \(t^{-(3+q)/2}e^{mt}\) times the supremum norm of the limit in (1). Its spatial \(L^2\) norm is asymptotic to \(t^{-3/4-q/2}e^{mt}\) times the \(L^2\) norm of that limit.

## Proof of rescaled convergence

The stable spectral integral has uniform \(L^\infty_x\) and \(L^2_x\) bounds for compact smooth forcing. Both bounds tend to zero after the scaling in (1). Fix \(0<\delta<m\). On \(|k|<\delta\) and after the source, the negative squared-mass term is the sum of \(A(k)e^{t\lambda(k)}\) and a decaying branch with bounded coefficient. Its decaying branch has uniformly bounded Fourier \(L^1\) and \(L^2\) norms. For \(|k|\ge\delta\), set \(\lambda_\delta=\sqrt{m^2-\delta^2}<m\). On mode time lag \(u\ge0\) the stable \(\sin(u\omega)/\omega\) and unstable \(\sinh(u\lambda)/\lambda\) responses are both bounded in modulus by \(u e^{u\lambda_\delta}\), including the threshold \(|k|=m\) by continuity. Integrating this bound against the time-compact source yields Fourier \(L^1\) and \(L^2\) norms \(O((1+t)e^{t\lambda_\delta})\). Those terms vanish in both scaled norms in (1). This estimate keeps the two exponentials together at the stability threshold.

On the remaining ball use \(v=\sqrt t\,k\). The growing Fourier integrand after removing the common prefactors is
\[
 {\bf1}_{|v|<\delta\sqrt t}\,t^{q/2} A(v/\sqrt t)\,
     e^{t(\lambda(v/\sqrt t)-m)} .
\]
For each fixed \(v\) it converges to \(P_q(v)e^{-|v|^2/(2m)}\). On the compact momentum ball \(|A(k)|\le C_0|k|^q\), by its vanishing Taylor terms. The identity \(m-\lambda(k)=|k|^2/(m+\lambda(k))\ge |k|^2/(2m)\) then bounds the rescaled integrand in modulus by \(C_0|v|^q e^{-|v|^2/(2m)}\), integrable in both required Fourier norms. Dominated convergence, Fourier inversion and Plancherel give (1). Fourier injectivity and \(P_q\ne0\) give the nonzero limit. The \(L^2\) asymptotic for the original coordinates uses \(\|u(\sqrt t\,\cdot)\|_2=t^{-3/4}\|u\|_2\).

## Two localized source profiles

For \(f(t,x)=b(t)h(x)\) with nonzero nonnegative compact smooth \(b,h\), one has
\[
 A(0)=\frac{1}{2m}\left[\int e^{-ms} b(s)\,ds\right]\left[\int h(x)\,dx\right]>0.
\]
The leading profile in (1) is \(aA(0)(m/(2\pi))^{3/2}\exp[-m|x|^2/2]\). For \(f=b\,\partial_{x_1}h\), the amplitude is multiplied by \(ik_1\). The zero-momentum amplitude vanishes and the leading polynomial is \(iA(0)k_1\). The leading spatial profile is the \(x_1\) derivative of the previous Gaussian, and its supremum grows as \(e^{mt}t^{-2}\) instead of \(e^{mt}t^{-3/2}\). The homogeneous readout misses this derivative source because its spatial integral vanishes for every \(t\).

## Replay

Run `python3 -B ch39-radiation-localized-growth-profile.py`. The companion compares a localized source and its spatial derivative with the respective Gaussian asymptotics. Supply the immutable spacetime-response README if the neighboring revision has changed.
