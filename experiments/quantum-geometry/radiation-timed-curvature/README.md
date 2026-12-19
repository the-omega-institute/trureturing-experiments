# Curvature stability in a fixed radiation time band

Consider a real smooth compact metric direction on the flat radiation background. Let \(D\) denote the joint norm of the first-order vacuum pair amplitude and the complex one-particle scattered amplitude with a fixed relative energy cap \(\Lambda>1\). If the interaction takes place in a fixed time band, these measurements control the laboratory-frame linearized Weyl tensor in \(L^2_t H^{-1}_x\). A positive spatial Sobolev prior of order \(s\) gives an unweighted estimate with exponent \(s/(s+1)\). The spatial derivative loss and the exponent are both sharp. [Crossed scattering and the sharp null-cone weight](https://github.com/the-omega-institute/trureturing-experiments/blob/67b4694197a610078c144732c80c49f224904ade/experiments/quantum-geometry/radiation-crossed-curvature/README.md)

## The time-band estimate

Let \(f\) be a laboratory component of the linearized Weyl tensor, and extend it by zero outside the interaction band of length \(T>0\). Apply the spatial Fourier transform first. At each fixed \(q\), let \(F_q(\tau)\) be the unitary temporal Fourier transform of the resulting function \(f_q(t)\). Cauchy–Schwarz and Plancherel give

\[
 |F_q(\tau)|^2\le\frac{T}{2\pi}\|f_q\|_2^2=\frac{T}{2\pi}\|F_q\|_2^2.
\]

The union of the two windows \(|\tau-|q||<\delta\) and \(|\tau+|q||<\delta\) has length at most \(4\delta\), including when the windows overlap. For \(\delta=\pi/(4T)\) the union therefore contains at most half of the Fourier mass.

Outside those windows, set \(a=|\tau|\), \(b=|q|\), and \(d=|a-b|\ge\delta\). The multiplier \(w=|\tau^2-|q|^2|/(\tau^2+|q|^2)\) satisfies

\[
 w\ge\frac{d}{a+b}\ge\frac{d}{d+2b}\ge\frac{\delta}{\delta+2b}.
\]

The first step uses \(a^2+b^2\le (a+b)^2\), and the second uses \(a+b\le d+2b\). Integrating the lower bound on the complement of the windows gives

\[
 \|wF_q\|_2^2\ge\frac{\delta^2}{2(\delta+2|q|)^2}\|F_q\|_2^2.
\]

Now \(\delta+2|q|\le\sqrt{\delta^2+4}\sqrt{1+|q|^2}\). Integrate over \(q\), sum the squared component estimates and apply the crossed scattering bound. The result is \(\|C'_{\rm lab}\|_{L^2_t H^{-1}_x}\le C(T,\Lambda)D\). The constant uses the length of the common time band and the relative energy cap. The estimate also applies to the difference of two Born directions in the same time band.

For \(s>0\), Hölder's inequality in the Fourier integral gives

\[
 \|C'_{\rm lab}\|_{L^2_{t,x}}
 \le\|C'_{\rm lab}\|_{L^2_tH^{-1}_x}^{s/(s+1)}
     \|C'_{\rm lab}\|_{L^2_tH^s_x}^{1/(s+1)} .
\]

On a curvature ball of radius \(R\) in \(L^2_tH^s_x\), the unweighted norm is bounded by \(C(T,\Lambda)^{s/(s+1)}R^{1/(s+1)}D^{s/(s+1)}\).

## Sharpness

Let \(h_{11}=-h_{22}=N^{-2}\psi\cos N(t-x_3)\) with all other entries zero. Here \(\psi\) is one fixed nonzero real smooth function supported in a compact subset of the time band and a bounded spatial region. The crossed scattering calculation gives \(D=O(N^{-1})\). On a fixed bounded frequency neighborhood translated by \(N(1,e_3)\), the spatial frequency is comparable to \(N\) and \(\widehat C'_{0101}\) tends uniformly to \(\widehat\psi/4\). Choosing this neighborhood where the envelope is nonzero gives \(\|C'_{\rm lab}\|_{L^2_tH^{-\alpha}_x}\gtrsim N^{-\alpha}\) for every \(0\le\alpha<1\). No uniform bound with that smaller derivative loss is possible.

Each Weyl component is a sum of compact smooth envelopes times the carrier and its conjugate, with coefficients bounded as \(N\) increases. Consequently \(\|C'_{\rm lab}\|_{L^2_tH^s_x}=O(N^s)\). Multiply the metric direction by \(cN^{-s}\) with one fixed \(c>0\) small enough to fit the prescribed radius. The rescaled data are \(O(N^{-s-1})\), while the unweighted Weyl norm is bounded below by a positive constant times \(N^{-s}\). Hence every exponent larger than \(s/(s+1)\) fails on that ball.

## Replay

The companion checks the explicit multiplier lower bound and integrates a time-band profile to illustrate the two-window concentration estimate. It checks the order of the multiplier at frequency shifts on both sides of the null cone.

    python3 ch39-radiation-timed-curvature.py
