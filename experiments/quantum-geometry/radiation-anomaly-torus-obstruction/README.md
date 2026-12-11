# Fixed-torus obstruction to infrared cancellation of the radiation trace anomaly

Work on \(a(\eta)=A\eta\), \(\eta>0\), with fixed \(A>0\), a massless minimally coupled scalar, vanishing renormalized cosmological constant, the same local stress prescription as in the continuum calculation, and conserved classical radiation. On the exact radiation scale factor the curvature-squared terms vanish, and the geometric scalar trace vanishes. Put \(J=a^2\langle\phi^2\rangle_{\rm ren}\). For a spatially homogeneous state, vanishing total trace requires
\[
 J(\eta)=C_2\eta^2+C_1\eta-\gamma/\eta^2,\qquad
 \gamma=\hbar/(1440\pi^2)>0 .
 \tag{1}
\]
For any state on a compact flat spatial torus, this is also necessary for the spatial average of \(J\), because the averaged spatial Laplacian vanishes. [Continuum state construction and trace equation](https://github.com/the-omega-institute/trureturing-experiments/blob/d45b8533c2d4410edc9fe54a7bcf8af01b9a731b/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

## The obstruction at fixed volume

In conformal variables \(\chi=a\phi\) the modes obey the ordinary flat wave equation. Choose the Hadamard reference with nonzero modes in the flat conformal ground state and a fixed Gaussian covariance for the free zero mode. The renormalized reference conformal Wick square has a constant nonzero-mode Casimir contribution and a zero-mode contribution that is a polynomial of degree at most two in \(\eta\). To see the constant, use the equal-conformal-time point split. The flat-torus nonzero-mode two-point kernel is time-translation invariant. Its difference from the local flat-space singularity is smooth near coincidence and gives a time-independent constant. Dividing by \(a^2\) maps this splitting to the radiation Hadamard subtraction with vanishing local finite contribution to the conformal Wick square: \(a''/a=0\). The zero-mode evolution is affine in time, so its diagonal covariance supplies the stated polynomial.

For any other Hadamard state, the difference of the conformal two-point functions is a smooth bisolution. Expand its four blocks of conformal Cauchy data in double spatial Fourier series at a fixed positive time. Smoothness on the compact double torus gives faster than inverse-polynomial decay in the Fourier indices. Under propagation, each nonzero mode carries only sine and cosine factors and inverse powers of its nonzero frequency. Spatial averaging of the diagonal pairs opposite indices. All terms involving one zero and one nonzero mode drop out. Thus the averaged \(J\) has the form
\[
 J_{\rm av}(\eta)=P_2(\eta)+B(\eta)
\]
with a real polynomial of degree at most two and a uniformly absolutely convergent trigonometric series \(B\) of nonzero frequencies. In particular \(B\) is Bohr almost periodic. If a bounded absolutely convergent trigonometric series has a finite limit at \(+\infty\), each nonzero frequency coefficient vanishes. Average the series against the corresponding exponential over \([0,S]\), then send \(S\to\infty\). Absolute convergence permits taking the limit termwise, and the difference from the finite limit contributes zero.

If (1) holds on an infinite future half-line, boundedness matches the two polynomial growth coefficients. The residual trigonometric series then has a finite limit and must be constant, which cannot supply \(-\gamma/\eta^2\). No Hadamard state on a fixed flat three-torus, including one with a free zero mode, supplies the required trace on a future half-line. The argument applies even if the state is inhomogeneous and only the spatially averaged trace equation is imposed. [Bohr and Besicovitch on almost periodic series](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/5478-11511_2006_Article_BF02403047.pdf)

## Joint scaling of the discretized continuum state

Let \(L\) be the coordinate side length of a cubic torus and \(\alpha=2\pi/L\). Sample the continuum velocity spectrum \(f(k)\,dk\) from the state construction, omit the zero mode from the added covariance, and retain the fixed reference. The difference of the conformal Wick squares is
\[
 J_L(\eta)=\frac{\alpha^3}{4\pi}\sum_{n\in\mathbb Z^3\setminus\{0\}}
       f(\alpha|n|)\frac{\sin^2(\alpha|n|\eta)}{(\alpha|n|)^4}.
 \tag{2}
\]
Here \(f\) is bounded, continuous at zero and \(f(0)>0\). The sampled weight is the continuum radial density \(f(k)/(4\pi k^2)\) in three momentum dimensions, times the reciprocal-cell volume and the squared sine propagator. For each fixed \(\eta\), (2) tends to the continuum result by the same cell approximation as below.

When \(L,\eta\to\infty\) with \(\eta/L\to x\in(0,\infty)\), dominated convergence against \(\sum |n|^{-4}<\infty\) gives
\[
 \frac{J_L(\eta)}{L}\longrightarrow 2\pi^2 f(0)F(x),
 \qquad F(x)=\sum_{n\ne0}\frac{\sin^2(2\pi x|n|)}{(2\pi|n|)^4}.
 \tag{3}
\]
This is a bounded continuous almost-periodic function of \(x\), with mean over \([0,S]\) as \(S\to\infty\) equal to \(\frac12\sum_{n\ne0}(2\pi|n|)^{-4}\). This follows by uniform convergence and the time average of each squared sine.

When \(\eta/L\to0\) and \(L,\eta\to\infty\), put \(h=2\pi\eta/L\). The ratio \(J_L/\eta\) is a lattice Riemann sum of mesh \(h\) for
\[
 f(|y|/\eta)\frac{\sin^2|y|}{4\pi |y|^4}\,d^3y .
\]
The near-zero part \(|y|<\delta\) is \(O(\delta)\) uniformly in small \(h\) by the bound \(\sin^2|y|\le |y|^2\) and dyadic shell counts. The tail past radius \(R\) is \(O(R^{-1})\). On a fixed annulus \(f(|y|/\eta)\to f(0)\) uniformly. The limit is therefore \(f(0)\int_0^\infty \sin^2 u/u^2\,du=\pi f(0)/2\), the continuum growth slope. If \(\eta/L\to\infty\), (2) gives a uniform bound on \(J_L/L\) and hence \(J_L/\eta\to0\).

## A finite sum for the recurrent profile

Let \(G\) be the real mean-zero Green function of \(-\Delta\) on the unit cubic torus. Its periodic lift satisfies \(-\Delta G=\sum_{m\in\mathbb Z^3}\delta_m-1\). Define \(c_G=\lim_{y\to0}[G(y)-1/(4\pi|y|)]\). Newton's spherical mean formula and the radial equation for the constant right-hand side give the spherical average at radius \(r>0\),
\[
 M(r)=\frac1{4\pi r}+c_G+\frac{r^2}{6}
       -\frac1{4\pi}\sum_{0<|m|<r}\left(\frac1{|m|}-\frac1r\right).
\]
One justification is to subtract the Coulomb singularities inside a ball whose boundary avoids the lattice. The remaining smooth function has Laplacian one, and its spherical mean is its central value plus \(r^2/6\). The Coulomb averages about the other centers are \(1/(4\pi\max(r,|m|))\), so the same formula extends continuously across shell radii.

For heat-regularized Fourier series, the spherical average of a mode is \(\sin(2\pi|n|r)/(2\pi|n|r)\). Differentiating the regularized (3) gives \(F'(x)=2xM(2x)\) after removing the heat cutoff. This passage can be made in distributions on \(x>0\): pairing the means with compact radial test functions away from zero is pairing the regularized Green functions with smooth radial densities, and the regularized \(F\) converges uniformly. The explicit \(M\) is continuous, so the resulting derivative is continuous. Integration with \(F(0)=0\) yields
\[
 F(x)=\frac{x}{4\pi}+c_Gx^2+\frac{x^4}{3}
      -\sum_{m\ne0}\frac{(x-|m|/2)_+^2}{4\pi|m|},\qquad x\ge0.
 \tag{4}
\]
Only finitely many lattice points enter at any fixed \(x\). Between the discrete shell arrivals \(|m|/2\), (4) is polynomial. At each arrival its second derivative changes by minus the shell multiplicity divided by \(2\pi|m|\). The first term in (4) matches the continuum slope in the short-time-to-size regime.

## Trace at the time-to-length scale

Let \(T_L^{\rm add}\) denote the stress trace contributed by the sampled velocity covariance. The local trace difference is
\[
 T_L^{\rm add}=\frac{J_L''-2J_L'/\eta+2J_L/\eta^2}{2A^4\eta^4}.
\]
Uniform summability in (3) gives locally uniform convergence of \(J_L(Lx)/L\). Differentiating in distributions on \(x>0\) therefore yields
\[
 L^5 A^4 T_L^{\rm add}(Lx)\ \longrightarrow\
 \frac{\pi^2 f(0)}{x^4}
 \left(2x^2-\sum_{0<|m|<2x}\frac{|m|}{8\pi x^2}\right).
 \tag{5}
\]
The differential expression in parentheses follows from (4). The \(x\) and \(x^2\) terms cancel, and \(F'\) is continuous across the shell arrivals. Thus its second distributional derivative adds no masses at the shell radii. The geometric anomaly itself is \(O(L^{-8})\) at fixed \(x>0\). Equation (5) concerns the stress from the added state covariance.

For the spectrum of the continuum construction, (5) also holds pointwise away from the shell radii. Extend \(F\) evenly to the real line and let \(K\) be the inverse Fourier transform of the even \(f\). The positive envelope and its \(k^2\) multiple have compactly supported inverse transforms. The remaining inverse transform is proportional to \(F_{\rm cut}''(y/2)\), where \(F_{\rm cut}\) is the Gevrey cutoff of \(-\gamma/\eta^2\) used in the continuum construction. Hence \(K\) is smooth with \(O(|y|^{-4})\) tail and finite absolute second moment. Put \(K_L(x)=2L K(2Lx)\) and \(q_n=2\pi|n|\). The convolution multiplies each cosine of angular frequency \(2q_n\) by \(f(q_n/L)\), and its constant coefficient by \(f(0)\). Hence
\[
 \frac{J_L(Lx)}{2\pi^2 L}
   =(K_L*F)(x)+\frac12\sum_{n\ne0}\frac{f(q_n/L)-f(0)}{q_n^4}.
\]
The added constant tends to zero by absolute summability and does not affect the derivatives. The second derivative of the even \(F\) consists of an atom at zero and a piecewise continuous function of at most quadratic growth, by the shell formula and the lattice count \(O(R^3)\). The atom contributes \(O(L^{-3})\) at fixed \(x>0\). The integral of the piecewise continuous part against \(K_L\) converges to \(f(0)F''(x)\) at each continuity point, by the second-moment bound and the approximate identity on a neighborhood of \(x\). The same argument applies to the first derivative. Thus the continuum cancellation of the inverse-power anomaly gives rise to a generally larger, recurrent-size contribution at the scale \(\eta\sim L\).

## Replay

The companion compares the independent radial Fourier lattice sum and finite shell formula, checks the long-time mean and verifies the density conversion in (2). The analytical estimates control the omitted lattice tails.

~~~sh
python3 -B ch39-radiation-anomaly-torus-obstruction.py
~~~
