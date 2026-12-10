# Integrable critical normal energy in the four-standing incoming evolution

For the actual four-standing radiation Hamiltonian, let \(c\) be the first critical reading in the positive analytic drift clock and \(p_c\) the nonnegative quartic principal symbol of the reversed generator at \(c\). If \(f\) belongs to the common strictly precritical oscillator graph and \(\psi(t)=U(t,t_0)f\), then
\[
 \int_{t_0}^c (c-t)^2
    \langle\psi(t),\operatorname{AW}(p_c)\psi(t)\rangle\,dt<\infty . \tag{1}
\]
Here \(\operatorname{AW}\) denotes anti-Wick quantization in the fixed physical oscillator coordinates. The estimate controls the normal directions to the two critical rays on the full precritical trajectory.

The proof uses the actual quartic with two projective critical lines, their definite normal Hessians, and the exact positive discounted drift. It also uses the fixed-input outer bounds of the four-standing localization theorem. [Four-standing critical geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/ba984e518a7933e2f796dbdcb5178b16e52adfd8/experiments/quantum-geometry/radiation-four-standing-threshold/README.md)

## A physical dilation observable

Write \(h=c-t\) and \(\sigma=-\log h\), so \(\partial_\sigma=h\partial_t\). Write \(A(t)\) for the full forward generator, including all lower Weyl coefficients and the real scalar added in the drift construction. Its quartic symbol at \(c\) is \(-p_c\). In each fixed linear symplectic ray chart use \(x,\eta\) for the longitudinal pair and \(U\) for the transverse canonical variables. Put \(\zeta=(\eta,U)\). The Hessian completion makes
\[
 p_c=x^2\big(a\eta^2+B_+(U)\big)+x Q_3(\zeta)+Q_4(\zeta),
 \quad a>0,\quad B_+>0 ,                                         \tag{2}
\]
with real homogeneous normal rows of the indicated degrees. On every sufficiently narrow cone \(p_c\) is comparable to \(x^2|\zeta|^2\). Define \(m_0=x\eta\), \(e=p_c/x^4\). The Poisson convention is \(\{x,\eta\}=1\), agreeing with \(i[A^w,m^w]\) to principal order \(\{m,A\}^w\).

By the exact longitudinal dilation identity,
\[
 \{m_0,-p_c\}=2x^2 B_+(U)+O(|x||\zeta|^3+|\zeta|^4).
\]
Indeed the operator on symbols is \(\eta\partial_\eta-x\partial_x\), which annihilates \(x^2\eta^2\). On narrow cones the bracket is at most \((2+\varepsilon_0)p_c\), with \(\varepsilon_0>0\) chosen arbitrarily small. Also
\[
 \{e,-p_c\}=4e\,\partial_\eta p_c/x,\qquad
 |m_0\{e,-p_c\}|\le C e\,p_c .
\]
For the latter inequality use \(|\partial_\eta p_c|\le Cx^2|\zeta|\) and \(p_c\ge c x^2|\zeta|^2\).

Choose two nested fixed narrow cones about each oriented half-line, with the outer cones mutually disjoint. Use a smooth cutoff \(\chi(e)\) equal to one on a still smaller angular neighborhood, zero before the boundary of the outer cone, and with \(|e\chi'(e)|\le\varepsilon_1\) for an arbitrarily small fixed \(\varepsilon_1>0\). Such a cutoff is a smooth fixed transition in \(\log e\), of sufficiently long finite width, extended by one near zero. On the cone boundary \(e\) is separated from zero, so the function can be extended by zero there. Multiply by a radial cutoff vanishing near the phase origin, and sum \(m_0\chi(e)\) over the four oriented cones. This gives a real smooth order-two symbol \(m\), with global estimates \(|\partial_z^\alpha m|\le C_\alpha\langle z\rangle^{2-|\alpha|}\). It equals \(x\eta\) well inside each ray cone at large radius. The upper bracket estimate and choice of cutoffs give
\[
               \{m,-p_c\}\le(2+\varepsilon)p_c+C
      \quad\text{with a fixed }0<\varepsilon<1/4 .              \tag{3}
\]
Indeed the angular cutoff error is at most \(C\varepsilon_1 p_c\), and radial transitions have bounded phase support. Also \(|m|\le C\sqrt{p_c}\) by (2), wherever a summand is supported.

## Cancellation and quantitative global sign

Consider the self-adjoint form observable
\[
                        D_h=-h^3 A(t)+h^2m^w .
\]
The exact log-time derivative of its expectation on the precritical graph orbit has Weyl symbol
\[
 G_h=3h^3 A-h^4 A'-2h^2m+h^3\{m,A\}+h^3 r(t,z).                \tag{4}
\]
Here \(A,A'\) also denote the symbols, and \(r\) is the bounded order-zero Weyl correction. In fact the polynomial commutator with \(m\) has only the first and third orders. The third derivatives of \(A\) have growth at most \(\langle z\rangle\), while those of \(m\) decay as \(\langle z\rangle^{-1}\). The corresponding symbol derivatives are bounded. The derivative of the \(-h^3 A\) contribution uses its exact commutation with the generator.

The principal fixed-time critical part of \(3A+\{m,A\}\) is \(-3p_c+\{m,-p_c\}\), bounded above by \(-(1-\varepsilon)p_c+C\) by (3). The additional pure longitudinal terms cancel inside each cone where \(m=x\eta\). Explicitly, their quartic opening is \(-\kappa h x^4+O(h^2 x^4)\), \(\kappa>0\), and their cubic row is \(C_3 x^3+O(h x^3)\), with either sign of \(C_3\). In (4) the order \(h^4x^4\) contributions are \(-3\kappa,-\kappa,+4\kappa\), and the order \(h^3 x^3\) ones are \(3C_3,-3C_3\). The \(A'\) row contributes the middle quartic coefficient and lower-degree terms one power of \(h\) smaller.

The remaining terms near these inner cones can be bounded upper by an arbitrarily small fixed multiple of \(h^3p_c\), plus a constant times
\[
                      h^5\langle z\rangle^4
                         +h^3\langle z\rangle^2+h .             \tag{5}
\]
For detail the quartic differences with at least one normal letter, including their derivatives in \(A'\), have magnitude at most \(C h^4 |x|^3|\zeta|\), because their coefficients changed by \(O(h)\) before factoring out \(h^3\). The cubic terms with at least one normal letter have magnitude at most \(C h^3|x|^2|\zeta|\). The dilation bracket multiplies these monomials by fixed numbers. Young's inequality using \(p_c\ge c x^2|\zeta|^2\) bounds the two respective terms by a small multiple of \(h^3p_c\) plus \(C(h^5 |x|^4+h^3|x|^2)\). Taylor remainders in the pure quartic are \(O(h^5 |x|^4)\). The changed cubic and its \(A'\) row cost \(O(h^4 |x|^3)\), bounded by \(C(h^5|x|^4+h^3|x|^2)\). All other terms before the \(m\) derivative have degree at most two. The derivative term \(2h^2|m|\le C h^2\sqrt{p_c}\) costs a small multiple of \(h^3p_c\) plus \(C h\).

Away from the inner cones and at large radius there is a fixed angular gap \(p_c\ge c|z|^4\). There the quartic variation and the \(A'\) term are \(O(h^4 |z|^4)\), and all cubic terms are \(O(h^3 |z|^3)\), including after taking the bracket with \(m\). The former are absorbed by small \(h\). For the latter use \(C|z|^3\le \varepsilon' |z|^4+C_{\varepsilon'}\). On bounded phase sets all terms are bounded by \(C h\). This proves the global symbol upper bound
\[
 G_h\le -c_1 h^3p_c+
              C_1\big(h^5\langle z\rangle^4+
                              h^3\langle z\rangle^2+h\big) .     \tag{6}
\]
The constants depend on the fixed cutoffs and analytic clock. The full lower Weyl rows have been included by their actual polynomial degrees.

## Form inequality and integration

Passing from the symbol sign to the Weyl form loses at most \(C(h^3\langle W\rangle+h^2)\). Here \(W=1+\sum_{j=1}^4 N_j\). For the order-four part of (4), the Weyl minus anti-Wick error is of order two with factor \(h^3\). For the term \(h^2 m\) it is order zero with factor \(h^2\). This follows by centered coherent-state Gaussian Taylor expansion at second order. All differentiated errors have the indicated symbol orders, using the global symbol bounds of the cutoffs and finite polynomial coefficients. An order-two symbol defines a form bounded by \(C\langle W\rangle\), by conjugation with \(W^{-1/2}\) in the global Weyl calculus, or the harmonic oscillator inverse symbol estimates. Thus (6) gives an upper form bound with the principal negative term \(-c_1 h^3\operatorname{AW}(p_c)\) and positive error forms bounded by \(C(h^5 W^2+h^3W+h)\). The positive polynomial symbols \(\langle z\rangle^4,\langle z\rangle^2\) have anti-Wick operators bounded by \(CW^2,CW\) by their radial Gamma moments. [Harmonic oscillator inverse symbol estimates](https://arxiv.org/abs/1306.6866)

For a graph datum \(f\), the established fixed-input estimate \(h^4\|W\psi(t)\|^2\le C_f\) therefore bounds the expected positive error by \(C_f h\). For the expectation derivative, on any compact strict interval \(A(t)\) and its coefficient derivatives map \(D(W^2)\) continuously into the Hilbert space. The observable \(m^w\) maps \(D(W)\) to the Hilbert space. The graph-continuous orbit and its Hilbert derivative give the product rule first as the pairings of \(A(t)\psi\) with \(m^w\psi\), without assuming \(A(t)^2\psi\) exists as a Hilbert vector. The Weyl form identities follow from the core by graph density. In particular
\[
  \frac{d}{d\sigma}\langle\psi,D_h\psi\rangle
                  \le -c_1 h^3\langle\psi,\operatorname{AW}(p_c)\psi\rangle
                                                      +C_f h . \tag{7}
\]
The outer energy proof bounds \(-h^3 A\) below by a fixed scalar. The form \(|m^w|\) is bounded by \(C W\) in the sense of absolute expectations. Its expected contribution \(h^2\langle m^w\rangle\) is bounded uniformly for this orbit by the same fixed-input moment. Thus the expectation on the left of (7) is bounded below. Integrate on \([\sigma_0,\sigma]\) and let \(\sigma\to\infty\). The error \(h=e^{-\sigma}\) is integrable and \(d\sigma=dt/h\), giving (1).

For every fixed \(L>0\) and every Hilbert datum \(f\), the consequent logarithmic-time average holds for the physical coherent-state measure \(\mu_{\psi(t)}\):
\[
 \lim_{\sigma_0\to\infty}\int_{\sigma_0}^{\sigma_0+1}
                    \mu_{\psi(c-e^{-\sigma})}\{h^3 p_c>L\}\,d\sigma=0 . \tag{8}
\]
For graph data this follows by the Markov bound and the vanishing tail of the integrable normal expectation. For arbitrary fixed data approximate by graph data and use unitarity and the bounded coherent-state restrictions, uniformly over the interval of length one. On the part of a ray cone where \(|hx|\ge a_*>0\), the region \(|\sqrt h\,\zeta|\ge b_*>0\) lies in a set of the form in (8), by (2). Thus the outer normal scale improves from tightness to vanishing on every such logarithmic interval. Equation (8) gives an averaged estimate for all fixed Hilbert inputs, including the entire weak endpoint kernel. Pointwise concentration and exhaustion by the constructed incoming states remain open.

## Replay

The standard-library replay verifies the critical and drift Gram bounds using the pinned localization verifier. The separate rational calculation checks both leading cancellation rows, the exact longitudinal and transverse dilation brackets, and the Young exponents for each remaining cubic and quartic block. Use the published sibling paths or give the pinned localization script followed by its source arguments.

```sh
python ch39-radiation-four-standing-normal-integral.py \
  --localization ../radiation-four-standing-precritical-localization/ch39-radiation-four-standing-precritical-localization.py
```
