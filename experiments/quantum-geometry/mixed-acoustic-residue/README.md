# The logarithmic residue of two acoustic spectator lines

At a flat periodic mediator vacuum, the product of two undifferentiated time-ordered spectator contractions has an exact local logarithmic residue. For the canonical fields with speeds \(c,d>0\), its Euclidean value is \(1/[4\pi^2cd(c+d)]\). The time-ordered distribution with no extra factor of \(i\) has Lorentzian residue \(-i/[4\pi^2cd(c+d)]\), with the sign fixed by the retarded-minus-advanced convention and positive-frequency state. [Finite-mediator Peierls pairing](https://github.com/the-omega-institute/trureturing-experiments/pull/1726) · [Multispeed wavefront relation](https://github.com/the-omega-institute/trureturing-experiments/pull/1747) · [Research issue #1750](https://github.com/the-omega-institute/trureturing-experiments/issues/1750)

## The contraction in a local chart

Take two independent polar mediator species with zero background, zero acceleration coupling, positive masses and submetric speeds. Fix one orthonormal spatial component of each at the flat æther vacuum. These linear components are invariant under infinitesimal diffeomorphisms since the full background fields of both species vanish. The quadratic action has one canonical scalar wave equation for each component, with principal dispersion \(\omega_c=c|\mathbf k|\) or \(\omega_d=d|\mathbf k|\). Use the product of the species' quasifree Hadamard states. The contraction between two Wick bilinears \({:}\!Y_c Y_d\!{:}\) is the product of the two time-ordered lines, with unit combinatorial factor.

Write \(r=|\mathbf x|\) in flat relative coordinates and time order with no extra propagator factor. The massless tangent distribution is
\[
F_c(t,\mathbf x)=\frac{1}{4\pi^2c}\frac{1}{r^2-c^2t^2+i0}.
\]
For \(t>0\), integrating the positive-frequency mode kernel \(e^{-ic|\mathbf k|t+i\mathbf k\cdot\mathbf x}/(2c|\mathbf k|)\) with positive damping gives \(r^2-c^2(t-i0)^2\) in the denominator. For \(t<0\) use \(|t|\) in place of \(t\); the two boundary values give the common \(+i0\) convention on the punctured chart. At equal times away from the diagonal both are smooth.

The product \(F_cF_d\) is well defined there. Away from equal time, any singular covectors of the two factors have the same sign in the relative time variable. This includes \(c=d\), where the product is the second power of a single boundary value. Distinct speeds give distinct characteristic cones near coincidence, and the same sign also handles periodic intersections on larger time intervals. The torus has no additional image singularity in a sufficiently small neighborhood of coincidence. Masses and smooth Hadamard state changes do not change the leading homogeneous term. For example the local four-dimensional massive line has a logarithmic correction to the massless leading singularity, giving degree strictly below four when multiplied by a second leading line. [Brunetti and Fredenhagen, scaling-degree extension](https://arxiv.org/abs/math-ph/9903028)

## The logarithmic coefficient

For \(r>0\), change variables \(t=ru\) and \(\mathbf x=r\mathbf n\). The volume is \(r^3\,dr\,du\,d\Omega(\mathbf n)\), and the product contributes \(r^{-4}\) times the one-dimensional distribution
\[
\frac{1}{16\pi^4cd}\frac{1}{(1-c^2u^2+i0)(1-d^2u^2+i0)}.
\]
Keeping \(r\) between a cutoff \(\varepsilon\) and a fixed radius gives a logarithmic term after integrating the ratio \(u\). The Lorentzian boundary prescription places the positive real pole of either factor above the integration line and the negative pole below. Deform the positive half-line to the negative imaginary axis and the negative half-line to the positive imaginary axis. Neither of the swept quadrants has a pole. The large arcs vanish by the fourth-power decay. Thus the contour yields \(-i\) times the Euclidean integral
\[
\int_{\mathbb R}\frac{du}{(1+c^2u^2)(1+d^2u^2)}=\frac{\pi}{c+d}.
\]
For unequal speeds the identity follows by partial fractions. Its coincident-speed value follows by continuity or the integral of the squared factor.

Let \(T=F_cF_d\), \(E=t\partial_t+\mathbf x\cdot\nabla_{\mathbf x}\), and \(\kappa=-i/[4\pi^2cd(c+d)]\), with the sphere factor \(4\pi\) included. For a smooth compact test \(\phi\), let \(A_\phi(r)\) be the pairing of the angular distribution above with \(\phi(ru,r\mathbf n)\), integrated over \(\mathbf n\). It has \(A_\phi(r)=\kappa\phi(0)+O(r)\). For bounded \(u\) this follows from smooth Taylor estimates through the derivatives in the finite-order boundary values. The \(|u|^{-4}\) tail has finite first absolute moment and gives the same estimate. The limit
\[
T_{\rm ext}[\phi]=\lim_{\varepsilon\downarrow0}
\left(\int_\varepsilon^\infty A_\phi(r)\,\frac{dr}{r}
       -\kappa\,\phi(0)\log(1/\varepsilon)\right)
\]
extends the punctured product and has scaling degree four. Evaluating \((E+4)T_{\rm ext}\) gives \(-T_{\rm ext}[E\phi]\). In the angular coordinates \(A_{E\phi}(r)=r A_\phi'(r)\), and integration in \(r\) gives the exact distributional identity
\[
(E+4)T_{\rm ext}=\kappa\,\delta^{(4)}.
\]
Any other extension with scaling degree at most four differs by a multiple of the delta distribution. Since \((E+4)\delta^{(4)}=0\), this finite contact freedom cannot change \(\kappa\). The coefficient fixes the logarithmic scaling of the tangent contraction. It permits a finite local normalization, and higher-vertex normalization and interacting gauge identities remain open.

## Replay

The rational replay checks the partial-fraction residue, the universal normalization relative to the unit-speed case, the coincident-speed limit, and rational examples with a strict difference from either one-speed control.

~~~text
python3 ch39-mixed-acoustic-residue.py
~~~
