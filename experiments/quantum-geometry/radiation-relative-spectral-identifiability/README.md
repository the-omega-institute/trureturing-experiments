# The relative spectral threshold for finite radiation identifiability

Fix the spatially flat exact semiclassical radiation model with a minimally coupled massless scalar. Use the covariance reconstruction class and assume that the two centered homogeneous isotropic quasifree Hadamard states have the same late Wick profile and the same radiation normalization. Write \(\Delta A,\Delta U,\Delta E\) for differences of the radial position, cross covariance and energy densities, with \(E=k^2(A+B-2\mathfrak h k)\). For \(p>0\) define
\[
 \Phi_p(k)=\frac{k}{\log^p(e+k)} .
\]
Assume that for some \(a>0\)
\[
 \int_0^\infty e^{a\Phi_p(k)}
   \bigl(|\Delta A(k)|+k|\Delta U(k)|+|\Delta E(k)|\bigr)\,dk<\infty. \tag{1}
\]
For \(0<p\le1\), observation through any deadline \(T>s_*\) identifies the states. For every \(p>1\) and every finite deadline there are distinct pure states satisfying (1) whose observations agree. Here the observations can be the Weyl restriction to the causal observation cone or the finite source-driven metric readout under the reconstruction hypotheses. [Finite-horizon covariance reconstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/55624f248e8ab2ec8903c8f88cabdb82b920e873/experiments/quantum-geometry/radiation-covariance-reconstruction/README.md) · [Equivalence with causal Weyl observations](https://github.com/the-omega-institute/trureturing-experiments/blob/5506ac4fd1383770671a20622a3280fcf7836800/experiments/quantum-geometry/radiation-causal-weyl-observation/README.md)

## \(0<p\le1\) gives uniqueness in the observed windows

An elementary reduction applies Ingham's theorem to bounded Fourier profiles represented by weighted integrable densities. Suppose \(P(t)=\int_{\mathbb R}e^{it\xi}d(\xi)\,d\xi\) where \(\int e^{c\Phi_p(|\xi|)}|d(\xi)|\,d\xi<\infty\). If \(P=0\) on an open real interval then \(P=0\) everywhere. Indeed \(Q(t)=P(t)/(1+t^2)\) is continuous and integrable. Its Fourier transform in the convention \(e^{-it\xi}\) is the convolution of \(d\) with \(\pi e^{-|\xi|}\). In the part \(|\eta|\ge|\xi|/2\) of this convolution, use the weighted tail bound and \(\Phi_p(|\xi|/2)\ge\Phi_p(|\xi|)/2\). Monotonicity of \(\Phi_p\) holds for \(0<p\le1\) by differentiation. On the complement use \(|\xi-\eta|\ge|\xi|/2\) and integrability of \(d\). Thus \(|\widehat Q(\xi)|\le C e^{-c'\Phi_p(|\xi|)}\) for some \(c'>0\). The threshold criterion is
\[
 \int_1^\infty\frac{dx}{x\log^p(e+x)}=\infty
 \quad(0<p\le1).
\]
Ingham's open-interval uniqueness theorem gives \(Q=0\) almost everywhere, and continuity gives \(P=0\) everywhere. An ordinary exponential moment also suffices by weakening it to \(p=1\). [Ingham's theorem in the open-set form, Theorem 2.2(a)](https://arxiv.org/pdf/1605.09616#page=4)

For the lag profile \(F\) of the reconstruction,
\[
 F''(t)=-2\int_0^\infty\Delta E(k)\cos(2kt)\,dk .
\]
Identical observations give \(F=0\) on an open interval of length \(T-s_*>0\). The density of \(F''\) on the signed line after \(\xi=2k\) has a weighted moment of the required type, with a smaller positive weight coefficient. The reduction forces \(F''=0\) and cosine uniqueness gives \(\Delta E=0\) almost everywhere. Then the sum profile \(G\) has derivative
\[
 G'(t)=2\int_0^\infty k\bigl[-\Delta A(k)\sin(2kt)+
                                   \Delta U(k)\cos(2kt)\bigr]dk .
\]
The extra factor of \(k\) on \(\Delta A\) is absorbed by decreasing the positive weight coefficient because \(\Phi_p(k)/\log k\to\infty\). Again \(G'\) vanishes on the interior of the observed sum window, and the same reduction forces \(G'=0\) on the line. Its even and odd parts give separate cosine and sine uniqueness, recovering \(\Delta U=\Delta A=0\) almost everywhere. The fixed energy density then gives \(\Delta B=0\). In the quasifree model the common two-point function identifies the state on the Weyl algebra.

## \(p>1\) permits pure pairs invisible through any finite deadline

We need a nonzero smooth odd function with compact support and Fourier decay on the other side of the threshold. Here is an explicit construction. Fix arbitrarily small \(b>0\) and choose \(a_b>0\) small enough that
\[
 \sum_{j\ge1}a_j < b,\qquad
 a_j=\frac{a_b}{j\log^p(e+j)}.
\]
The infinite convolution of uniform probability measures on \([-a_j,a_j]\) is the law of their independent sum, which converges absolutely and is bounded in magnitude by \(\sum_j a_j\). The law is even and its Fourier transform is \(\prod_{j\ge1}\operatorname{sinc}(a_j \xi)\). For \(r=|\xi|\) large, put \(N=\lfloor c_b \Phi_p(r)\rfloor\) with \(0<c_b\le\min(1,a_b/2)\). Then \(N\le r\), and \(a_j r\ge2\) for every \(j\le N\) by the bound \(j\log^p(e+j)\le c_b r\). The first \(N\) factors have modulus at most \(1/2\), and all other factors have modulus at most one. The Fourier transform therefore has modulus at most \(C e^{-c_1\Phi_p(r)}\). Since all polynomial multiples of this bound are integrable, Fourier inversion gives an even nonnegative smooth probability density supported in \((-b,b)\). Its derivative \(w\) is odd and nonzero, and its Fourier transform has the same form of bound with a smaller positive coefficient.

In the all-pass pure-pair construction choose this \(w\) as the compact time difference input, with \(b-M<\min(\eta_0,2s_*-T)\). The construction works for every nonzero smooth odd \(w\) in that support. In radial frequency its pairing difference has modulus
\[
 |C_+(k)-C_-(k)|=2|\epsilon|\,(1+4\ell^2k^2)^n\,|z(k)|,
 \qquad \widehat w(2k)=i\pi z(k)/2 ,
\]
where \(\ell=M/(2n)\) and the phase has modulus one. For each finite \(n\) the polynomial multiplier and the factor \(k\) on the cross entry in (1) are both absorbed by reducing the weight coefficient. The energy difference is zero and the common half-trace cancels in the position and cross differences. Thus (1) holds. These states are distinct, have the same exact late profile, and have \(G=0\) on the measured sum window. This supplies the pure counterexample for all \(p>1\). The weight in (1) controls differences between the two states. The existence question for the corresponding absolute vacuum-subtracted spectral moments imposes additional conditions on the common covariance. [Pure phase construction and late normalization](https://github.com/the-omega-institute/trureturing-experiments/blob/329be39f19c6e937cbc2a7ff0adf209e36c7f883/experiments/quantum-geometry/radiation-pure-arbitrary-horizon/README.md)

## Replay

Run `python3 -B ch39-radiation-relative-spectral-identifiability.py`. The companion verifies the logarithmic cutoff count, attenuation from finite uniform convolutions, and preservation of a nonzero weighted difference by finite all-pass multiplication. Supply the covariance reconstruction, pure phase and causal Weyl READMEs in that order if the neighboring files have changed.
