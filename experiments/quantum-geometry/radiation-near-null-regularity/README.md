# Sharp regularity of the frozen retarded radiation inverse near the null cone

Use the Lorentz-invariant frozen scalar response
\[
 H(z)=\big[\tfrac12 z\operatorname{Log}(z/\mu^2)-C\big]^{-1},\qquad C,\mu>0,
\]
whose positive pole is \(z=m^2\). Fix a Laplace rate \(a>m\), put \(z=(a+i\tau)^2+|k|^2\), and write \(\langle\zeta\rangle=(1+\tau^2+|k|^2)^{1/2}\) for the spacetime frequency \(\zeta=(\tau,k)\). Define \(H_a^{s,b}\) by taking the Fourier transform of \(e^{-at}u\) and applying the norm
\[
 \|u\|_{H_a^{s,b}}=
 \|\langle\zeta\rangle^s\log^b(e+\langle\zeta\rangle)\widehat{(e^{-at}u)}(\zeta)\|_2 .
\]
The causal inverse maps \(H_a^{s,b}\) to \(H_a^{s+1,b+1}\). The global one-derivative and one-logarithm gain is sharp for smooth compact spacetime sources near the null directions. Off the null cone the inverse gains two derivatives and one logarithm. These conclusions concern the frozen scalar multiplier and its normalized scalar response. [Causal inverse and signed spectral representation](https://github.com/the-omega-institute/trureturing-experiments/blob/55e51aa64641bc93ef715344ac8fd2655d914a32/experiments/quantum-geometry/radiation-frozen-spacetime-response/README.md)

## Exact Fourier norm and derivative gains

For a compact smooth source \(f\), the retarded response \(u\) obeys \(\widehat{(e^{-at}u)}=H(z)\widehat{(e^{-at}f)}\) with the Fourier convention \(e^{-i(t\tau+x\cdot k)}\). The same multiplier gives the bounded extension to the weighted completions. At a fixed \(a>m\) the surface of possible \(z\) avoids the pole and the cut. In fact \(\operatorname{Im}z=2a\tau\), so \(z\) is real only when \(\tau=0\), and then \(z=a^2+|k|^2>m^2\).

The size of \(z\) obeys
\[
 c_a\langle\zeta\rangle\le |z|\le C_a\langle\zeta\rangle^2 .
\]
At large \(|\zeta|\), if \(|\tau|\ge|\zeta|/4\), use \(|\operatorname{Im}z|=2a|\tau|\). Otherwise \(|k|^2-\tau^2=|\zeta|^2-2\tau^2\ge(7/8)|\zeta|^2\). On a compact frequency ball the lower bound follows by continuity and nonvanishing of \(z\).

For large \(|z|\) the principal phase is bounded by \(\pi\), so \(|\operatorname{Log}(z/\mu^2)|\asymp \log(e+|z|)\), with the positive real part eventually giving the lower bound. The constant \(C\) in the denominator is absorbed in this regime. Since \(\log(e+|z|)\asymp\log(e+\langle\zeta\rangle)\) on the surface, and the multiplier is nonzero and finite on every compact portion, globally
\[
 |H(z)|\asymp
  \frac{1}{(1+|z|)\log(e+\langle\zeta\rangle)} .
 \tag{1}
\]
Here and below comparison constants may depend on \(a,C,\mu\). In particular the exact equivalent norm is
\[
 \big\|(1+|z|)\langle\zeta\rangle^s
       \log^{b+1}(e+\langle\zeta\rangle)\widehat{(e^{-at}u)}\big\|_2
 \asymp \|f\|_{H_a^{s,b}} .
\]
This proves the global estimate. On the frequency region \(\left||k|^2-\tau^2\right|\ge\delta\langle\zeta\rangle^2\) with fixed \(\delta>0\), one has \(|z|\asymp\langle\zeta\rangle^2\) at sufficiently large \(|\zeta|\). The compact portion contributes a bounded multiplier, giving two derivatives and a logarithm on this region.

For the wave-transformed response \(v=(\partial_t^2-\Delta)u\), the weighted multiplier is \(zH(z)\). Equation (1) and the global positive lower bound on \(|z|\) give
\[
 |zH(z)|\asymp[\log(e+\langle\zeta\rangle)]^{-1}.
\]
Thus this response gains one log weight with no positive isotropic derivative gain. In particular a perturbation acting through this wave factor cannot be treated as a bounded source of extra Sobolev derivatives using the frozen inverse alone.

## Sharpness on compact sources

Take \(f_N(t,x)=e^{iN(t+x_1)}\varphi(t,x)\) with fixed nonzero compact smooth \(\varphi\). Its weighted Fourier transform is the translate of the Schwartz function \(\widehat{(e^{-at}\varphi)}\) to \(\zeta_N=(N,Ne_1)\). For fixed real \(s,b\) the source norm is bounded above by a constant times \(N^s(\log N)^b\). Indeed the weights are comparable on the part where the translate is at distance at most \(N/2\) from \(\zeta_N\). Beyond that distance the Schwartz tail absorbs every fixed power or log of \(N\) and of the shifted frequency, including for negative \(s\) or \(b\).

Choose a fixed offset ball containing positive Fourier \(L^2\) mass for this amplitude. When \(\zeta=\zeta_N+\zeta'\) with \(\zeta'\) in that ball, \(|z|\asymp N\). The real part is \(O(N)\) because the leading quadratic difference cancels, and the imaginary part is \(2aN+O(1)\). Equation (1) gives \(|H(z)|\asymp (N\log N)^{-1}\) uniformly there. Therefore for proposed gains \(d,\ell\), the ratio of the output \(H_a^{s+d,b+\ell}\) norm to the input \(H_a^{s,b}\) norm is bounded below by a constant times
\[
 N^{d-1}(\log N)^{\ell-1}.
\]
It diverges for \(d>1\) at every fixed \(\ell\), or for \(d=1,\ell>1\). Counterexamples for real-valued sources follow by taking real \(\varphi\) and cosine modulation. On the positive translated ball its negative-frequency packet contributes only a Schwartz error. Modulation along the non-null time direction \((N,0)\) gives the same argument with \(|z|\asymp N^2\) and shows sharpness of the off-cone estimate. For \(zH(z)\) the same test gives a lower bound proportional to \(N^d(\log N)^{\ell-1}\).

## Replay

The Python companion evaluates both frequency scalings, the equivalent multiplier norm, and the loss caused by the wave factor. It uses the pinned frozen-spacetime README as its optional argument.
