# Rescaled integrated late trace after a finite vacuum pulse

Let \(g_0=(At)^2(-dt^2+dx^2)\) in three spatial dimensions, where \(A>0\) and \(t>0\) is conformal time. Use a real massless minimally coupled scalar and its incoming conformal vacuum. Let \(g=a(t,x)^2(-dt^2+dx^2)\), where \(a>0\) is smooth and \(a-At\) is compactly supported in \((t_a,t_b)\times\mathbb R^3\), \(0<t_a<t_b\). Transport the common vacuum using these two metrics with the same local stress prescription. Write \(\Delta\Theta(t,x)\) for the renormalized stress trace difference on the common late geometry. Then
\[
 \lim_{t\to\infty}t^2\int_{\mathbb R^3}(At)^4\Delta\Theta(t,x)\,dx
   =\hbar\int_{\mathbb R^3}\int_{\mathbb R^3}
     \frac{|\beta(p,k)|^2}{|p|}\,dk\,dp .
\]
Here \(\beta\) is the outgoing particle-creation block of the conformally scaled scalar. The limit is finite and strictly positive for every nonzero pulse. Thus if the integrated trace difference vanishes along any unbounded sequence of late times, the metric was unperturbed. [Finite vacuum scattering and outgoing energy](https://github.com/the-omega-institute/trureturing-experiments/blob/ff4ae06da9c2cccb24a121501a71d016e7884b9a/experiments/quantum-geometry/radiation-vacuum-nonlinear-return/README.md)

## Reduction to the outgoing Wick square

The late geometries coincide, so their common local terms cancel. For a smooth state difference of a minimal massless scalar on this geometry the trace is \(-\Box_{g_0}\Delta\langle\phi^2\rangle/2\). This follows from the field equation applied in the two slots of the smooth bisolution difference. Put \(\chi=a\phi\) in the scattering calculation and \(Z(t)=\int\Delta\langle\chi(t,x)^2\rangle\,dx\) in the late region. The smooth diagonal differences and their derivatives have bounded spatial support on every bounded late time interval by finite propagation. Consequently the spatial Laplacian integrates to zero, and one obtains
\[
 \int (At)^4\Delta\Theta(t,x)\,dx
   =\tfrac12\left[Z''(t)-\frac{2}{t}Z'(t)+\frac{2}{t^2}Z(t)\right].
\]
Indeed \(\Delta\langle\phi^2\rangle=(At)^{-2}\Delta\langle\chi^2\rangle\) and \(\Box_{g_0}=-(At)^{-2}(\partial_t^2+2t^{-1}\partial_t-\Delta)\). [Off-pulse trace convention](https://github.com/the-omega-institute/trureturing-experiments/blob/af357c7056087a3f74aa5fb062b4603c4fdb3b46/experiments/quantum-geometry/radiation-spatial-trace-return/README.md)

Write \(n=\beta\beta^*\) and \(m=\alpha\beta^{\mathsf T}\) for the outgoing normal and anomalous covariance kernels in the transported incoming vacuum. In the normalization of the vacuum scattering calculation,
\[
 Z(t)=Z_\infty+\hbar\operatorname{Re}\int_0^\infty e^{-2irt}G(r)\,dr,\qquad
 Z_\infty=\hbar\int_{\mathbb R^3}\frac{n(p,p)}{|p|}\,dp,\qquad
 G(r)=r\int_{\mathbb S^2}m(r\theta,-r\theta)\,d\theta.
\]
The diagonal restriction of the normal kernel is integrable with this weight by the infrared and ultraviolet estimates. The anomaly term can be differentiated in \(t\) twice by absolute convergence. The same spatial Gaussian cutoff used for \(Z\) justifies spatial integration for its derivatives, since the additional factors of momenta preserve the integrable bounds.

## Radial regularity of the pairing term

For radii \(r,q>0\) and directions \(\theta,\omega\), strip the factor \((rq)^{-1/2}\) from the integral kernels of \(\beta\) and \(\alpha-I\). Use \(B(r,\theta;q,\omega)\) and \(C(r,\theta;q,\omega)\) for the resulting kernels. They have one-sided smooth radial extensions at \(r=0\) and \(q=0\). For each finite radial derivative order, their bounds are rapid decay in \(1+r+q\) for \(B\) and in \(1+|r-q|\) for \(C\), uniformly in the two directions.

To see these extensions, use the compact Duhamel pairing before normalization. Differentiating the outgoing radial exponential multiplies the integrand by a polynomial in \(t-\theta\cdot x\), bounded with all fixed derivatives on the support of the interaction. For a bounded incoming radial variable the Cauchy problem for the unnormalized plane mode on a fixed finite causal cylinder depends smoothly on that variable, also at zero. For large incoming frequency, differentiate the finite-order transport parametrix used in the vacuum energy proof. Derivatives of powers of \(q\) and of the incoming plane exponential preserve the form of the amplitude expansion and its arbitrary-order control, since the residual and its derivatives are compactly supported over the interaction time band. A radial derivative of the remainder satisfies the inhomogeneous wave equation with the corresponding derivative of the residual and zero incoming data. Its fixed derivative norms lose at most a fixed polynomial power of \(q\), compensated by choosing the order of the parametrix larger. On the leading transport terms, time integration by parts uses the phases of frequencies \(r+q\) and \(r-q\), respectively. For the remainder use the large-incoming estimate directly when \(r\le2q\). When \(r>2q\), integrate the separated outgoing exponential by parts and use the corresponding time derivative estimate of the remainder. This gives the same radial decay estimates after any fixed number of derivatives.

The \(\alpha=I+(\alpha-I)\) decomposition writes the corresponding unnormalized anomalous kernel as a direct \(B\) term plus an integral of products \(CB\) with weight \(|k|^{-1}\,dk\). Complex conjugations or momentum reflections only change the directions in these estimates. In \(r\,m(r\theta,-r\theta)\) the two external normalization factors cancel. The derivatives of the integral are dominated uniformly near zero by the locally integrable measure \(|k|^{-1}\,dk\), with rapid decay at large \(|k|\) supplied by the \(B\) factor. For large external radii, use \(1+r\le(1+|r-q|)(1+q)\) with the rapid \(B\) bound to obtain arbitrary decay. Thus \(G\) is smooth on \([0,\infty)\), with rapidly decreasing derivatives of every fixed order.

## The positive limit

The functions \(rG(r)\) and \(r^2G(r)\) vanish to at least orders one and two at the origin. Integration by parts on the radial half-line gives
\[
 Z(t)-Z_\infty=O(t^{-1}),\qquad
 Z'(t)=O(t^{-2}),\qquad Z''(t)=O(t^{-3}).
\]
For example, the two derivatives bring factors \(-2ir\) and \(-4r^2\). Their first one or two boundary values, respectively, vanish at zero. The first surviving boundary term and the remaining integrals satisfy the bounds above. It follows that the rescaled integrated trace tends to \(Z_\infty\). This limit can vanish only if \(\beta=0\) almost everywhere because the weights and \(\hbar\) are positive. The finite scattering argument for the energy theorem then gives \(a=At\). No expansion in metric amplitude is involved.

For two semiclassical solutions with these vacuum and geometric hypotheses, if the total classical stress difference is traceless on an unbounded set of late slices, the trace constraint forces the quantum trace difference to vanish there as well. This rules out a nonzero compact conformal return in that comparison. The unadjusted incoming vacuum on the radiation background need not solve the unforced semiclassical equation, and the formula above only compares incoming vacua on the two metrics.

## Replay

The companion verifies the scaling formula and the momentum weights for an explicit decaying radial pairing. It checks the asymptotic limit at increasing times with a nonzero normal term. The radial profile exercises the Fourier half-line estimates for the outgoing covariance. The analytic estimates above give the decay for the actual compact-pulse scattering kernels.

Supply the pinned vacuum energy and linear stress READMEs in that order.

```sh
python3 ch39-radiation-vacuum-nonlinear-trace.py vacuum-energy.md linear-stress.md
```
