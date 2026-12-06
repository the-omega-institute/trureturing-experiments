# A free centered scalar disperses on the open lattice

On the infinite spatial lattice, a free scalar with spatially square-summable data cannot sustain a nonzero static point-split stress. The stress tends uniformly to zero over all sites while each spatial and temporal parity retains its own conserved total energy. The result holds up to equality in the global stability bound. [Research issue #1340](https://github.com/the-omega-institute/trureturing-experiments/issues/1340) · [Point-split source](../scalar-spin2-source/README.md)

## Uniform decay for arbitrary square-summable data

Let the time step be \(\tau>0\), the three spatial steps \(a_i>0\), the mass \(m\ge0\) and \(c_i=(\tau/a_i)^2\). Assume \(\tau^2m^2+\sum_i c_i\le1\). Prescribe four consecutive spatial \(\ell^2\) slices of a real scalar field or a finite-dimensional Hermitian matrix field. Centered second differences preserve time parity and every spatial parity, so each of the sixteen sectors obeys the same equation on a copy of \(\mathbb Z^3\). Label consecutive times in one sector by \(j\), with actual time step \(2\tau\), and use spatial Fourier angles \(k_i\in(-\pi,\pi]\) in the grid of steps \(2a_i\).

Write \(v_j\) for the sector field, \(S(k)=\tau^2m^2+\sum_i c_i\sin^2(k_i/2)\), \(C(k)=1-2S(k)\) and \(\theta(k)=2\arcsin\sqrt{S(k)}\). The centered Klein–Gordon equation gives
\[
 \widehat v_{j+1}=2C\widehat v_j-\widehat v_{j-1},\qquad
 \widehat v_j=A\cos(j\theta)+B\sin(j\theta),
\]
where \(A=\widehat v_0\) and \(B=(\widehat v_1-C\widehat v_0)/\sin\theta\) away from \(\sin\theta=0\). The recurrence with bounded multiplier \(C\) defines every time slice in \(\ell^2\). The trigonometric formula holds almost everywhere for each such slice.

The reciprocal of \(\sin\theta=2\sqrt{S(1-S)}\) is square integrable in three dimensions. If \(m=0\), the only lower endpoint on the Fourier torus is \(k=0\), near which \(S\) is comparable to \(|k|^2\). At equality in the global bound, the only upper endpoint on the torus is \(k=(\pi,\pi,\pi)\), near which \(1-S\) is comparable to the squared torus distance to that point. All \(c_i\) are positive, and the reciprocal is bounded away from neighborhoods of these two points. Locally the squared singularity is bounded by a constant times \(r^{-2}\), whose integral in three dimensions is finite. Cauchy–Schwarz now gives \(A,B\in L^1\) on the Fourier torus.

Fourier inversion reduces decay to integrals of \(L^1\) amplitudes against \(e^{i(k\cdot x\pm j\theta(k))}\), with \(x\in\mathbb Z^3\) the coarse index. For almost every fixed \(k_2,k_3\), the amplitude is integrable in \(k_1\) and \(0<S<1\) for the entire \(k_1\)-circle. On that circle \(k_1\mapsto\theta(k)\) is analytic, periodic and nonconstant. Its second derivative has only finitely many zeros, because an identically zero second derivative would give a constant periodic phase.

On this circle, approximate the \(L^1\) slice amplitude by a smooth one supported on finitely many intervals separated from the zeros of \(\theta''\). The absolute contribution of the approximation error is at most its \(L^1\) norm, uniformly in \(j,x_1\). For the smooth part on each interval, \(\psi(k_1)=x_1k_1\pm j\theta(k)\) has \(|\psi''|\ge\kappa |j|\) for some \(\kappa>0\). The interval on which \(|\psi'|\le\sqrt{|j|}\) has length at most \(2/(\kappa\sqrt{|j|})\). On the remaining intervals, integration by parts with \(1/(i\psi')\) bounds the integral by a constant times \(|j|^{-1/2}\), using monotonicity of \(\psi'\). The constant for each chosen approximation is independent of \(x_1\). The original slice therefore tends to zero uniformly in \(x_1\). The supremum is bounded by that slice's \(L^1\) norm. Integrating this bound in \(k_2,k_3\) and using dominated convergence proves \(\sup_x\|v_j(x)\|\to0\) as \(j\to\pm\infty\).

The point-split stress is a finite sum of Jordan products of fixed space-time translates of the field. Uniform decay passes to each stress component as \(|n|\to\infty\) in the original time index \(n\), also after taking the expectation in a fixed state. A time-independent stress from these data must vanish identically.

## Conserved energy on each parity

The \(00\) component of the point-split source is
\[
 T_{00}(n,x)=
 \frac{\phi(n,x)^2-\phi(n+2,x)\circ\phi(n-2,x)}{8\tau^2}
 +\frac14\sum_{i=1}^3 D_i^2\bigl(\phi(n,\cdot)^2\bigr)(x).
\]
The temporal part of the improvement cancels in \(D_0^2-\eta_{00}\Box\). The remaining spatial differences sum to zero over one spatial parity. This summation is absolutely convergent by the \(\ell^2\) assumption and Cauchy–Schwarz. With a fixed density matrix \(\rho\), equip Hermitian matrices with the real form \((U,V)_\rho=\operatorname{tr}(\rho(U\circ V))\) and extend it to the complex Fourier Hilbert space after quotienting its nullspace. For real scalars use ordinary multiplication.

Let \(E_j=(a_1a_2a_3)\sum_x\langle T_{00}\rangle_\rho\) in a single spatial and temporal parity. Plancherel and the recurrence give the exact formula, with normalized Fourier measure,
\[
 E_j=\frac{a_1a_2a_3}{8\tau^2}
 \int \left(
       \|\widehat v_0\|_\rho^2+\|\widehat v_1\|_\rho^2
       -2C(k)\operatorname{Re}\langle\widehat v_0,\widehat v_1\rangle_\rho
       \right)\,dk .
\]
Indeed the spatial sum of the first term in \(T_{00}\) gives \(\|v_j\|_\rho^2-(v_{j+1},v_{j-1})_\rho\). In the Fourier basis substitute the recurrence for \(v_{j-1}\). This gives the displayed quadratic form with \(v_j,v_{j+1}\) in place of \(v_0,v_1\). Pointwise in \(k\), the recurrence preserves that form. Substituting \(\widehat v_{j+1}=2C\widehat v_j-\widehat v_{j-1}\) gives the same quadratic form evaluated on \(\widehat v_{j-1},\widehat v_j\).

Since \(|C|<1\) almost everywhere, the integral is positive whenever at least one of the two initial slices has positive \(\rho\)-norm. It vanishes exactly when both data slices vanish in that norm. Thus each parity can carry finite nonzero energy while the expectation in every fixed finite region tends to zero. The open-lattice static response to a prescribed nonzero source requires a matter input outside these free localized data.

At a spectral endpoint a field can spread while its \(\ell^2\) norm grows. For a scalar example, choose \(\widehat v_0=0\) and \(\widehat v_1=|k-k_*|^{-1}\) in a small ball around the lower or upper endpoint \(k_*\), and zero outside. Use torus distance so these Fourier data are real and even. They are square integrable in three dimensions. On a ball of radius proportional to \(1/|j|\) around the endpoint, \(|\sin(j\theta)/\sin\theta|\) is bounded below by a constant times \(|j|\). The integral of \(|\widehat v_j|^2\) over this ball grows at least linearly in \(|j|\). The same data have the conserved energy above and uniform decay in position space.

## Exact replay

The replay evolves compactly supported scalar data with rational arithmetic on the open coarse grid. It checks nonzero pointwise transients in the energy density and energy current, exact conservation of the integrated point-split energy and agreement with the initial quadratic form. The two fixtures use a massless strict CFL case and a positive-mass equality case.

~~~sh
python3 experiments/quantum-geometry/open-scalar-local-decay/ch39-open-scalar-local-decay.py
~~~
