# The positive weak lapse resolvent of a volume-clock transport equation

On a smooth fixed-volume marked ADM trace graph, the clock-preserving lapse satisfies
\[
       L^*N=f,\qquad L=a+b\cdot\nabla,\qquad
       L^*N=aN-\operatorname{div}(bN).
\]
The clock rate is \(f\). Assume that the damping \(a\) and the drift \(b\) are real \(C^1\) functions on the compact spatial torus, with \(a\ge a_0>0\). These assumptions allow substantial compression from the drift. Under them every finite signed source measure has a unique finite signed lapse measure. For nonnegative sources the solution is nonnegative, and a source density gives an integrable lapse density. We derive conditions for its boundedness and integrability exponents and exhibit a smooth drift with an unbounded lapse despite strictly positive damping. [Local volume-clock equation](https://github.com/the-omega-institute/trureturing-experiments/pull/2136) · [Planar lapse thresholds](https://github.com/the-omega-institute/trureturing-experiments/pull/2411)

## Discounted transport of measures

Let \(\Phi_s\) denote the flow of \(b\), defined globally on the torus. For a continuous test function \(\phi\), define
\[
 S_s\phi(x)=\exp\left[-\int_0^s a(\Phi_{-r}x)\,dr\right]
                     \phi(\Phi_{-s}x),\qquad s\ge0.
\]
These positive operators form a semigroup, and \(\|S_s\|_{\infty\to\infty}\le e^{-a_0s}\). For \(\phi\in C^1\) differentiation along the flow gives \(\partial_s S_s\phi=-L S_s\phi=-S_s L\phi\). Define a measure by its pairings with continuous tests,
\[
             \langle\phi,\mu\rangle=
                     \int_0^\infty \langle S_s\phi,\nu\rangle\,ds .
\]
This is a bounded linear functional of norm at most \(\|\nu\|_{\rm TV}/a_0\), and thus defines one finite signed measure. It is nonnegative if the source \(\nu\) is nonnegative. By integration of the derivative of \(S_s\phi\),
\[
    \langle L\phi,\mu\rangle
     =-\int_0^\infty\frac{d}{ds}\langle S_s\phi,\nu\rangle\,ds
     =\langle\phi,\nu\rangle.
\]
It solves the adjoint equation in distributions. The test \(\phi=1\) gives the exact mass identity \(\int a\,d\mu=\nu(\mathbb T^d)\).

For uniqueness, let \(\sigma\) be a finite signed measure satisfying \(L^*\sigma=0\). The equality extends from smooth tests to \(C^1\) tests by approximation in the \(C^1\) norm. If \(\phi\in C^1\), then \(S_s\phi\in C^1\), and \(\langle S_s\phi,\sigma\rangle\) is independent of \(s\) by the differential identity. Its norm bound tends to zero as \(s\to\infty\), so \(\sigma\) annihilates every \(C^1\) test. Hence \(\sigma=0\).

## The lapse density and compression

For \(\nu=f\,dx\) with \(f\in L^1\), change variables along the flow. The finite-time adjoint contribution has density
\[
  (S_s^*f)(x)=
        f(\Phi_s x)\exp\left[-\int_0^s(a-\operatorname{div}b)(\Phi_r x)\,dr\right].
\]
Each flow is a \(C^1\) diffeomorphism, with the Jacobian given by the exponential of the integrated divergence. The total \(L^1\) norm of these contributions is integrable over time by the \(a_0\) estimate. They therefore produce an \(L^1\) density
\[
                         N(x)=\int_0^\infty S_s^*f(x)\,ds.
\]
The integral holds almost everywhere and can diverge at particular spatial points. It is nonnegative for \(f\ge0\). If the clock-rate density has a positive lower bound \(f_0\), let \(C=\sup(a-\operatorname{div}b)>0\). Integrating the lower estimate gives \(N\ge f_0/C\) almost everywhere.

For \(f\in L^\infty\), an integrated compression bound
\[
          \int_0^s (a-\operatorname{div}b)(\Phi_r x)\,dr\ge\epsilon s-C_0
\]
for all \(x,s\) and some \(\epsilon>0\) ensures
\(\|N\|_\infty\le e^{C_0}\|f\|_\infty/\epsilon\). For continuous \(f\) this also gives continuity by dominated convergence. The pointwise positive damping condition \(a-\operatorname{div}b\ge\epsilon\) is its simple sufficient special case.

For \(1\le p<\infty\) a related sufficient condition is \(a-(1-1/p)\operatorname{div}b\ge\epsilon_p>0\). Indeed after the same change of variables \(y=\Phi_s x\), the \(p\)-th power of the finite-time \(L^p\) norm contains the multiplier
\[
   \exp\left[-p\int_0^s
              (a-(1-1/p)\operatorname{div}b)(\Phi_{-r}y)\,dr\right].
\]
It yields \(\|S_s^*f\|_p\le e^{-\epsilon_p s}\|f\|_p\). Integration gives \(\|N\|_p\le\|f\|_p/\epsilon_p\). This estimate permits weaker spatial regularity of the adjoint when compression invalidates the \(L^\infty\) estimate.

## A smooth periodic contracting example

On the circle take \(a>0\) constant, \(b(\theta)=-\kappa\sin\theta\) with \(\kappa>0\), and \(f=L_0>0\) constant. The damped backward drift moves inside the positive half-cycle toward \(\pi\). Put \(r=a/\kappa>0\) and \(q=\kappa\sin\theta\,N\) for \(0<\theta<\pi\). The equation becomes
\[
                 q'+(r/\sin\theta)q=L_0.
\]
The integrating factor \(\tan^r(\theta/2)\) gives its unique integrable lapse solution
\[
     N(\theta)=
         \frac{L_0\tan^{-r}(\theta/2)}{\kappa\sin\theta}
                    \int_0^\theta\tan^r(u/2)\,du .
\]
An additional homogeneous term would give a lapse of order \(\theta^{-1-r}\) near zero and is excluded by integrability. The displayed solution tends to \(L_0/(a+\kappa)\) there. At the opposite endpoint set \(d=\pi-\theta\). The solution satisfies
\[
 N(\pi-d)\sim
 \begin{cases}
       L_0/[\kappa(r-1)] ,&r>1,\\
       (L_0/\kappa)\log(1/d),&r=1,\\
       \displaystyle\frac{\pi L_0}{\kappa\,2^r\cos(\pi r/2)}
                      d^{r-1},&0<r<1.
 \end{cases}
\]
For the last coefficient, use the convergent beta integral
\(\int_0^\pi \tan^r(u/2)du=\pi/\cos(\pi r/2)\) for \(0<r<1\).
The flux vanishes at both endpoints. Reflect the solution to the circle, giving a distributional solution with total mass \(2\pi L_0/a\) as predicted by the general theorem. Uniqueness gives the same solution as the measure resolvent.

The density is bounded exactly for \(r>1\), despite positive \(a\) for every \(r>0\). At \(r=1\) it belongs to all finite \(L^p\) spaces. At \(0<r<1\) it belongs to \(L^p\) precisely when \(p(1-r)<1\). The exponent is the same singular transport exponent as at the negative reflection point of the exact planar radiation lapse. This example of the adjoint transport equation demonstrates the role of compression. A nonnegative measure or integrable lapse alone does not guarantee a regular spacetime time gauge.

## Replay

    python3 -B ch39-clock-lapse-measure.py

The SciPy quadrature evaluates the explicit integrating-factor formula for \(\kappa=L_0=1\) and \(r=0.6,1,1.5\). It checks the mass identity and the finite endpoint prediction for \(r=1.5\), and prints suitably scaled values of the divergent densities at distances \(10^{-2},10^{-3},10^{-4}\) from the endpoint. The normalized mass balance is numerically one in all three cases. The analytic expression gives the sharp endpoint classification.
