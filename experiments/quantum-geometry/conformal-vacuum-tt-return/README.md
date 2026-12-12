# Compact tensor returns in conformal-vacuum linear response

Fix the incoming state of a real massless conformally coupled scalar to be the conformal vacuum. Consider the full one-loop retarded linear tensor response about Minkowski spacetime or a spatially flat FLRW comparison metric. A smooth transverse trace-free metric direction of compact conformal-time support leaves a nonzero retarded stress on every open time interval after the pulse unless the direction vanishes. This holds for each spatial Fourier mode, including the homogeneous mode when admitted. In the semiclassical tensor equation, a nonzero perturbation and its external source therefore cannot both have compact time support under these assumptions. [Anderson, Molina-París and Mottola, equations (2.19a), (3.6)–(3.8) and Appendix A](https://arxiv.org/abs/0907.0823)

## The response after the pulse

Write the physical metric variation as \(a^2(t)h_{ij}(t,x)\) with \(h_{0\mu}=0\), zero spatial divergence and zero trace. Let \(k=|q|\), and fix one spatial Fourier component \(h=h(t,q)\). The corresponding flat variation is four-dimensionally transverse and trace-free. Put \(P_k=(\partial_t^2+k^2)^2h\). In natural units the flat-space renormalized conformal-vacuum response contains the term

\[
 -b\bigl(k^2-\omega^2\bigr)^2
 \log\!\left(\frac{k^2-(\omega+i0)^2}{\mu^2}\right)\widehat h(\omega),
 \qquad b=\frac1{1920\pi^2}.
\]

The inverse transform convention uses \(e^{-i\omega t}\). The log has imaginary part \(-\pi\operatorname{sgn}\omega\) on \(|\omega|>k\) and zero imaginary part on \(|\omega|<k\). The log's real part is even, and its imaginary part is odd. For time separation \(s>0\) the corresponding retarded log kernel is \(-2\cos(ks)/s\). Changing the subtraction scale adds a local term proportional to \(P_k\).

After the time support of \(h\), all curvature contact terms vanish, including the local terms from the conformal transformation. The remaining mixed-index stress variation in the FLRW metric is

\[
 2b\,a(t)^{-4}\int_{t_a}^{t_b}\frac{\cos(k(t-u))}{t-u}P_k(u)\,du ,\qquad t>t_b,
\]

where \([t_a,t_b]\) contains the support. The conformal transformation multiplies the covariant spatial response by \(a^{-2}\) and the mixed response by \(a^{-4}\). Its variation of the inverse metric contributes only a contact term. There is no independent perturbation of the incoming state.

## The Cauchy jump detects the history

For complex \(z\) off \([t_a,t_b]\), define

\[
 G(z)=\int_{t_a}^{t_b} P_k(u)\frac{\cos(k(z-u))}{z-u}\,du .
\]

This is holomorphic on the connected complement of the support interval. Splitting the numerator as \(1+(\cos(k(z-u))-1)\) expresses \(G\) as the Cauchy transform of \(P_k\) plus an entire function. The entire part follows from the removable singularity of \((\cos(kz)-1)/z\) and the bounded integration interval.

If the stress vanishes on any open interval after the pulse, \(G\) is zero there and hence on the complement. The boundary jump \(G(x+i0)-G(x-i0)=-2\pi i P_k(x)\) follows by integrating the difference of the Cauchy kernels. Their difference is \(-2i\varepsilon/((x-u)^2+\varepsilon^2)\), whose factor divided by \(-2\pi i\) is the Poisson approximate identity. The entire part has zero jump. Thus \(P_k=0\) on the whole interval. The fourth-order constant-coefficient equation with zero Cauchy data before the support gives \(h=0\). For \(k=0\) the same argument applies to \(P_0=\partial_t^4h\) with the Cauchy kernel alone.

A second sector whose late response is entire in \(z\) after multiplication by \(a^4\) cannot cancel this jump. One example is a separately conserved massless collisionless species with zero incoming distribution perturbation. Its rescaled late stress is the integral of a bounded-frequency density against \(e^{ik\mu z}\). If the sum vanishes on an open late interval, analyticity and the jump calculation still give \(P_k=0\). [Collisionless radiation memory](https://github.com/the-omega-institute/trureturing-experiments/blob/371c50cc597e8f27d39197a5319971853e65eed9/experiments/quantum-geometry/radiation-collisionless-return/README.md)

## Backgrounds and scope

The Minkowski vacuum with zero renormalized vacuum stress and cosmological constant supplies a background solution. The conformal vacuum on the flat patch of de Sitter gives an expanding example when equation (5.3a) of the reference is satisfied. The time support must end before the upper endpoint of the patch so that a late comparison interval exists. In either background the linearized local Einstein terms also vanish outside the metric support. The argument only uses the late equation and compact history. It does not require an initial-value prescription for the higher-derivative equation.

For the prescribed exact radiation scale factor \(a(t)=At\), the same conformal transformation gives the tail. The background trace equation imposes a separate condition. Here \(R=0\), \(C=0\), and the four-dimensional Euler density is \(E=-24/(A^4t^8)\). The conformal scalar has a nonzero Euler trace anomaly. Traceless classical radiation and finite local \(R^2\) terms cannot supply that background trace. An exact radiation comparison with this quantum field would require a balancing background sector, or a different scale factor that solves the background equations. The calculation holds the incoming quantum state fixed and retains the full retarded logarithmic operator. [Self-consistent de Sitter background and trace anomaly](https://arxiv.org/abs/0907.0823)

## Replay

At \(k=0\) use \(h(u)=u^5(1-u)^5\) on \([0,1]\) with a \(C^4\) zero extension. Integration by parts four times at \(t=2\) gives \(G(2)=24\int_0^1 h(u)/(2-u)^5\,du>0\). The companion verifies the endpoint vanishing and gives exact nonzero rational bounds for this tail. It also checks the even and odd parts used in the real retarded spectral convention.

    python3 ch39-conformal-vacuum-tt-return.py
