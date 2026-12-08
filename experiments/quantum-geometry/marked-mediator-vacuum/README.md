# The equal-time mediator contribution to the marked density vacuum norm

On the regular aligned expanding radiation slice, use the product Gaussian representation whose transverse mediator frequencies match the homogeneous quadratic mediator energy. For a nonconstant spatial test in \(H^2\), the squared norm of the two-transverse-mediator component of the cutoff quadratic marked density applied to the vacuum grows linearly with the cutoff radius. The exact coefficient is proportional to the squared spatial Laplacian norm of the test. [Regular Legendre chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2027) · [Adapted linear representation](https://github.com/the-omega-institute/trureturing-experiments/pull/2031) · [Normalized mediator coefficient](https://github.com/the-omega-institute/trureturing-experiments/pull/2036)

[Research issue #2040](https://github.com/the-omega-institute/trureturing-experiments/issues/2040)

## The projected pair kernel

Work at one fixed slice on the coordinate torus \((\mathbb R/2\pi\mathbb Z)^3\) of volume \(V\). Use the metric scale \(\ell>0\), expansion \(h>0\), and one polar mediator with mass \(M>0\), speed \(c_X>0\), and acceleration coupling \(\beta\) as in #2036. Write \(c=c_X/\ell\), \(\mu^2=M^2+\beta^2\). The restriction of the normalized quadratic marked density to transverse mediator data is
\[
F_f=\frac{1}{4h}\int f(x)\left(
  |p_b|^2/\ell+c_X^2|\operatorname{curl}b|^2/\ell+\ell\mu^2 |b|^2
  \right)\,dx .
\]
The linear mediator divergence vanishes on transverse data. The acceleration coupling shifts the æther momentum, contributing the positive \(\beta^2\) term by the Legendre square at fixed æther momentum. The momentum norm in the pressure equation starts at fourth order on these data. With the other variations held at zero, this is the same pressure root and density normalization as in #2036, now with arbitrary transverse wave vectors.

The adapted linear canonical chart leaves this mediator pair fixed. In a product Gaussian representation, project the output on the two-particle sector of its transverse modes, with the remaining fields in their vacua. A mixed quadratic term cannot contribute to that projection. We omit the spatial zero mode in this sector, use orthonormal plane waves \(e^{ikx}/\sqrt V\), and write \(\widehat f(t)=V^{-1}\int f(x)e^{-it\cdot x}dx\). A real unit polarization \(e\in k^\perp\) has creation coefficients \(\sqrt{\hbar/(2\ell\omega_k)}\,e\) in \(b\) and \(i\sqrt{\hbar\ell\omega_k/2}\,e\) in \(p_b\), with \(\omega_k=(c^2|k|^2+\mu^2)^{1/2}\).

Let \(\Pi_k\) project orthogonally onto \(k^\perp\), and put \(t=k+q\). The ordered two-creation coefficient as a matrix from \(q^\perp\) to \(k^\perp\) is
\[
 \frac{\hbar}{8h}\,\widehat f(t)\,
       \frac{B(k,q)}{\sqrt{\omega_k\omega_q}},
 \qquad
 B(k,q)=\Pi_k\bigl(a(k,q)I+c^2 t\otimes t\bigr)\Pi_q ,
\]
\[
 a(k,q)=\mu^2-\omega_k\omega_q-c^2k\cdot q
       =-\tfrac12\bigl(c^2|t|^2-(\omega_k-\omega_q)^2\bigr).
\]
In fact the two momentum creation coefficients have negative product. The curl term uses
\((k\times e)\cdot(q\times e')=(k\cdot q)(e\cdot e')-(k\cdot e')(q\cdot e)\).
Transversality turns the last term into \((t\cdot e')(t\cdot e)\). The equal-time pair kernel is zero for a constant test. A scalar normal-ordering subtraction affects the vacuum component only.

## The radial lattice limit

At fixed \(t\) let \(r=|k|\) and \(u=k/r\). Uniformly in \(u\) as \(r\to\infty\),
\[
\frac{\omega_k\omega_{t-k}}{r^2}\longrightarrow c^2,\qquad
\omega_k-\omega_{t-k}=c\,u\cdot t+O_t(r^{-1}),\qquad
\Pi_{t-k}=\Pi_u+O_t(r^{-1}).
\]
Writing \(t_\perp=\Pi_u t\), the limit of \(B(k,t-k)\) on \(u^\perp\) is
\(c^2(t_\perp\otimes t_\perp-|t_\perp|^2 I_{u^\perp}/2)\).
Its two eigenvalues have opposite signs and magnitude \(c^2|t_\perp|^2/2\). Thus the leading summand in
\[
 S_R(t)=\sum_{\substack{0<|k|\le R\\0<|t-k|\le R}}
       \frac{\|B(k,t-k)\|_{\rm HS}^2}{\omega_k\omega_{t-k}}
\]
is \(c^2|\Pi_u t|^4/(2r^2)\), with error \(O_t(r^{-3})\). In the radial lattice average, dropping the second cutoff at fixed \(t\) changes only a shell of bounded thickness at radius \(R\). The shell has \(O_t(R^2)\) lattice points by covering each point with its unit cube, and each summand there is \(O_t(R^{-2})\). The normalized error tends to zero. The sum of the asymptotic \(O_t(r^{-3})\) error is \(O_t(1+\log R)\).

On \(\epsilon R\le |k|\le R\) the remaining sum divided by \(R\) is the Riemann sum for the homogeneous degree-minus-two leading term on the rescaled annulus. The omitted inner ball contributes at most \(O_t(\epsilon+1/R)\) by the unit-cube shell estimate. Sending \(\epsilon\downarrow0\) gives the angular integral
\[
  \lim_{R\to\infty}\frac{S_R(t)}{R}
     =\frac{c^2}{2}\int_{S^2}|\Pi_u t|^4\,d\Omega(u)
     =\frac{16\pi c^2}{15}|t|^4 .
\]

For all \(t\), \(|\omega_k-\omega_{t-k}|\le c|t|\) by the Lipschitz bound for the even dispersion. Hence \(\|B\|_{\rm HS}\le Cc^2 |t|^2\). Cauchy–Schwarz in the intersecting balls gives
\(\sum_k(\omega_k\omega_{t-k})^{-1}\le\sum_{|k|\le R}\omega_k^{-2}=O(1+R)\).
For \(f\in H^2\), dominated convergence applies to the sum over \(t\). Boson symmetry gives twice the squared ordered Hilbert–Schmidt norm, so with \(E_{2,X}\) the transverse two-particle projection and \(\Omega\) the product vacuum,
\[
 \lim_{R\to\infty}\frac{\|E_{2,X}\widehat F_{f,R}\Omega\|^2}{R}
   = \frac{\pi\hbar^2c^2}{30h^2}
       \sum_{t\in\mathbb Z^3}|\widehat f(t)|^2|t|^4.
\]
The right side is positive for every nonconstant \(H^2\) \(f\). This rules out convergence on the vacuum of the equal-time cutoff quadratic rows in this representation, even with scalar counterterms. The constant test result concerns the displayed projection. Form limits, other covariance classes and time-smeared rows pose distinct operator questions. Time averaging for free scalar stress tensors has a related domain motivation. [Fewster and Ford, free-field time averaging](https://arxiv.org/abs/1508.02359)

## Changing the product frequencies

Replace \(\omega_k\) by positive scalar transverse frequencies \(v_k=v_{-k}\), using identical choices for the two polarizations and no coordinate–momentum tilt. Suppose the projected homogeneous quadratic row applied to this vacuum converges. At \(q=-k\) its pair coefficient is proportional to \((\omega_k^2-v_k^2)/v_k\). Square summability then forces \(\delta_k=v_k-\omega_k\) to belong to \(\ell^2\), since the absolute coefficient is \(|\delta_k|(1+\omega_k/v_k)\). In particular \(v_k\) and \(\omega_k\) are comparable uniformly in \(k\).

For any \(H^2\) weight the difference of the pair matrices in their respective mode labels is Hilbert–Schmidt without a cutoff. The change of the normalized numerator from the altered kinetic product is bounded by
\[
 C\bigl(|\delta_k|\sqrt{\omega_q/\omega_k}
      +|\delta_q|\sqrt{\omega_k/\omega_q}\bigr).
\]
Both frequency ratios are at most \(1+c|t|/\mu\). The change of normalization multiplying the old \(B\) is bounded by \(C|t|^2(|\delta_k|+|\delta_q|)\), using \(\|B\|\le C|t|^2\), comparability, and the positive lower bound \(\mu\) for \(\omega\). After multiplying by \(\widehat f(t)\), both estimates are square summable by first summing over \(k\) at fixed \(t\). The bounded difference preserves the linear coefficient of the squared norm, because the original norm is \(O(\sqrt R)\). No representation in this scalar product class admits cutoff vacuum-vector convergence both for the homogeneous row and for any row with a nonconstant \(H^2\) weight.

## Replay

    python3 -B ch39-marked-mediator-vacuum.py

The replay checks the two eigenpolarization overlaps and the radial coefficient for two harmonics with different lengths. It uses the full intersection of the two cutoff balls and reports the result divided by the derived angular coefficient.
