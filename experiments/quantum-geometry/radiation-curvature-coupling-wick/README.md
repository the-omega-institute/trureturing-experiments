# Curvature coupling determines the ambiguity of a one-event Wick detector

On the four-dimensional spatially flat radiation background \(g_0=(At)^2(-dt^2+dx^2)\), compare two centered quasifree Hadamard states of a massless scalar satisfying \((-\Box_g+\xi R_g)\phi=0\), where \(\xi\in\mathbb R\). Choose the curvature sign \(R_g=6a^{-3}P_0 a\) on \(g=a^2(-dt^2+dx^2)\), where \(P_0=\partial_t^2-\Delta\). The scaled field \(\chi=a\phi\) satisfies
\[
 (P_0-Q)\chi=0,\qquad Q=\beta\,P_0a/a,\qquad\beta=1-6\xi .
\]
This follows from \(-\Box_g(a^{-1}\chi)=a^{-3}(P_0\chi-\chi P_0a/a)\). On the common background \(P_0(At)=0\), so the smooth symmetric conformal covariance difference \(C\) solves the free wave equation in both slots for every \(\xi\). [Conformal invariance of massless fields in expanding metrics](https://arxiv.org/abs/1205.5616)

Fix \(X=(T,0)\), \(0<s_*<T\) and the truncated past cone \(\mathcal D=\{(s,y):s_*<s\le T,\ |y|\le T-s\}\). Use all prescribed compact conformal directions \(a=At(1+\lambda u+\mu w)\), where \(u,w\) are real smooth and supported in \((s_*,T)\times\mathbb R^3\). Both states use the same incoming metric and data transport before each pulse. The detector measures the Wick-square difference at \(X\) multiplied by \(a_0(T)^2\), so the common local subtraction cancels and the normalized difference is the evolved \(C\) evaluated at \((X,X)\).

The exact kernels of the first and mixed second amplitude derivatives, with the zero-pulse reading omitted, are as follows.

| Curvature coupling | Covariance differences giving zero derivative data |
| --- | --- |
| \(\xi=1/6\) | All background covariance differences |
| \(\xi=0\) | \(C(Y,Z)=kss'\) on \(\mathcal D^2\), with \(s,s'\) the two conformal times and \(k\) real |
| \(\xi\notin\{0,1/6\}\) | \(C=0\) on \(\mathcal D^2\) |

The same classification holds for equality of all sufficiently small finite pulse readings after subtracting each state's zero-pulse value. With the zero-pulse value included, equality fixes \(C=0\) on the cone product for \(\xi\ne1/6\). At conformal coupling the normalized detector simply returns \(C(X,X)\) for each trial.

## The candidate ambiguity for nonzero \(\beta\)

For directions compact in a collar of the null surface \(\Gamma\) of \(\mathcal D\) and away from its vertex, let \(v=T-s-|y|\) and take \(u=vb\). The first potential trace is \(\beta V_u\), where
\[
 V_u|_\Gamma=-\frac{2}{sr}\partial_s(sr\,b|_\Gamma),\qquad r=T-s .
\]
These traces in the flat retarded cone measure approximate \(s^{-1}\delta_Y-T^{-1}\delta_X\) for each \(Y=(s,r\omega)\in\Gamma\), by setting the weighted time trace \(sr V_u\) to two compensated smooth shells and localizing the angles. Thus first data for \(\beta\ne0\) imply \(C(X,Y)/s=C(X,X)/T\) for all \(Y\in\Gamma\). [Compact conformal cone trace and compensation](https://github.com/the-omega-institute/trureturing-experiments/blob/b1fd93518f5da0a23b67a363ee1b0eaa243aa8af/experiments/quantum-geometry/radiation-compact-metric-wick/README.md)

For distinct directions at cone points \(Y,Z\), choose their collar supports spacelike separated, using \(|y-z|^2-(s-s')^2=2rr'(1-\omega\cdot\omega')>0\). The mixed potential direction vanishes by disjointness, and neither time-ordered same-slot response can connect the supports. The surviving mixed response is twice the product pairing of \(C\) with the two first potential cone measures, carrying a factor \(\beta^2\). Using the cone trace identity in the small collars and integrating by parts twice forces \(\partial_s\partial_{s'}[C(Y,Z)/(ss')]=0\) for the distinct angles. The equality extends to the parallel directions by smooth continuity. Integrating over a time rectangle with the upper anchors tending to \(T\) gives
\[
 \frac{C(Y,Z)}{ss'}=\frac{C(Y,X)}{sT}+\frac{C(X,Z)}{Ts'}-\frac{C(X,X)}{T^2}.
\]
The first data therefore reduce the right side to a constant \(k=C(X,X)/T^2\). The backward cone energy identity extends \(C(Y,Z)=kss'\) from \(\Gamma^2\) to \(\mathcal D^2\) in both slots. It gives uniqueness for smooth free waves with zero cone trace by integrating the squared tangential derivatives on each sphere. [Characteristic uniqueness for the covariance](https://github.com/the-omega-institute/trureturing-experiments/blob/4e784396590e7cc1ff4659b8e07c37cb08000aa2/experiments/quantum-geometry/radiation-general-cone-wick/README.md)

## A compact pulse tests the residual covariance

Use a nonzero smooth scalar function \(p\) compactly supported in \((s_*,T)\), and take \(u(s,y)=p(s)\) on a neighborhood of \(\mathcal D\) by a compact spatial cutoff equal to one on a ball of radius greater than \(T-s_*\). The relevant trial equation on the observation cone is the homogeneous equation
\[
 f_\lambda''=\beta\,\frac{\lambda(sp)''}{s(1+\lambda p)}f_\lambda ,
\]
where \(f_\lambda=s\) before the pulse. Local Cauchy uniqueness identifies its value at \(X\) with the compact trial's transported free solution \(s\). Likewise a kernel equal to \(kss'\) only on \(\mathcal D^2\) has the readout \(k f_\lambda(T)^2\), by the retarded propagation on that cone in each slot.

Write \(f_\lambda=s+\lambda f_1+\lambda^2 f_2+O(\lambda^3)\) on the fixed finite prefix. Incoming homogeneous initial conditions give \(f_1=\beta sp\) and \(f_2''=\beta(\beta-1)p(sp)''\). Compactness eliminates boundary terms, and at \(T\)
\[
 f_1(T)=0,\qquad
 f_2(T)=\beta(\beta-1)\int_{s_*}^T (T-s)p(sp)''\,ds
       =-\beta(\beta-1)\int_{s_*}^T s(T-s)(p')^2\,ds .
\]
For the last equality, expand \(p(sp)''=s(pp')'+2pp'-s(p')^2\). The terms with \(pp'\) reduce to \(T\int pp'=0\). The final integral of \(s(T-s)(p')^2\) is strictly positive for every nonzero compact \(p\). The second amplitude derivative of the readout is \(4kT f_2(T)\). Hence \(\beta\notin\{0,1\}\) forces \(k=0\) even without the zero-pulse value.

At \(\beta=1\), the initially free solution \(s\) transports for every compact pulse to \(a/A\). Its value at \(X\) always equals \(T\), which gives the finite-pulse ambiguity. At \(\beta=0\) the scaled equation stays free across every conformal trial. For any \(\beta\), a difference with \(C=0\) on \(\mathcal D^2\) gives zero finite readout by the two-slot retarded equation with \(Q\). Taking derivatives of the finite equalities gives the stated converse.

## Replay

The standard-library replay uses a compact polynomial time pulse to check the quadratic response both by direct integration and by the squared-derivative identity. It checks the generic and exceptional couplings. The continuum argument uses smooth directions. Supply the pinned general Wick and compact-metric READMEs in that order if the neighboring copies have changed.

`python3 ch39-radiation-curvature-coupling-wick.py wick.md compact.md`
