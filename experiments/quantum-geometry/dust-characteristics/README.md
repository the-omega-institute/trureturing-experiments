# Frozen dust transport at a scalar acoustic resonance

The pressureless reference has a longitudinal Jordan block in the equal-regularity Eulerian symbol. A one-derivative stronger velocity norm yields a positive frozen estimate while the dust transport speed is separated from every wave speed. At the physical scalar acoustic speed of the LRS model, the wave forces the dust velocity resonantly. Its nonzero coefficient is gauge-invariant on the resonant covector. [Research issue #1832](https://github.com/the-omega-institute/trureturing-experiments/issues/1832)

## Compatible wave variables and coordinate dust

Work at a frozen point of the aligned finite Einstein–æther–mediator slice with the normal in the æther direction. Use a physical orthonormal spatial frame and time coordinate normalized at that point. For the retained metric, æther, and mediator fields write \(Q\). On a spatial Fourier covector \(\kappa=\rho e\ne0\), the compatible first-order wave variables are \(V=(i\rho\,\delta Q,\partial_t\delta Q)\). The derivative auxiliaries in the direct first-order reduction obey their defining compatibility condition, so its zero-speed compatibility variables are excluded here. The separated harmonic companion \(A(e)\) has a smooth uniformly positive symmetrizer, with nonzero signed physical and auxiliary eigenvalues. The physical absolute speeds with the chosen parameters are \(1,\sqrt7/5,1/2\). This is a frozen statement for the compatible wave variables. [First-order wave companion and compatibility](https://github.com/the-omega-institute/trureturing-experiments/tree/98c53bf4abb27bea0be490741552f096e3c9c13c/experiments/quantum-geometry/aether-modified-mediator-cauchy) · [Physical scalar and its auxiliary reconstruction](https://github.com/the-omega-institute/trureturing-experiments/tree/69e0f032487f33b4971d27bfce01b52899f77b37/experiments/quantum-geometry/curved-full-state)

Let \(b^i=u_{\rm d}^i/u_{\rm d}^0\) be the coordinate velocity of future dust and let \(D=\sqrt{-g}\,\rho_{\rm d}u_{\rm d}^0>0\) be its densitized mass. Its equations with \(v=(1,b)\) are
\[
 (\partial_t+b^j\partial_j)b^i
 =-\Gamma^i_{\mu\nu}v^\mu v^\nu+
     b^i\Gamma^0_{\mu\nu}v^\mu v^\nu,\qquad
 \partial_tD+\partial_i(Db^i)=0.
\]
The dust stress is algebraic in \(D,b,g\) on the prescribed future timelike branch, so the wave equation gains only lower-order source terms. The geodesic equation contains the first metric derivatives, which are bounded coefficients times \(V\) in the frozen reduction. The density equation in these variables has no derivative of the metric. In particular the equal-regularity principal dust block has diagonal transport speed \(a(e)=-b\cdot e\) and a density-from-velocity entry \(-D e^{\mathsf T}\). This gives a nonzero nilpotent block at each direction, so there is no directionwise positive symmetrizer in the equal-regularity reduction. Its principal evolution has longitudinal density growth proportional to \(\rho t\) from normalized velocity input. [Einstein–dust in wave gauge and Leray regularity](https://doi.org/10.1088/0264-9381/23/20/015)

## One additional velocity derivative

For the staggered norm use \(\nu=i\rho\,\delta b\), leaving \(V,\delta D\) at the original derivative count. At nonzero frequency the frozen first-order symbol in \((V,\nu,\delta D)\) is
\[
 \mathcal A(e)=
 \begin{pmatrix}
 A(e)&0&0\\
 C(e)&a(e)I_3&0\\
 0&0&a(e)
 \end{pmatrix}.
\]
The map \(C(e)\) is the geodesic force evaluated on the compatible wave variables. The density equation now has the order-zero entry \(-D e^{\mathsf T}\nu\). The stress sources in the wave equation and the remaining geodesic terms are also order zero in this norm. Indeed the stress uses \(\delta D,\delta b,\delta g\) algebraically, the dust force contains no density, and \(\nu=i\rho\delta b\) compensates the division by \(i\rho\) when \(\delta g\) is recovered from \(V\). Remaining background derivative terms are bounded at a fixed frozen cell. Zero Fourier modes on the torus can be handled as finite-dimensional equations.

If \(a(e)\) stays a uniform positive distance from the spectrum of \(A(e)\), the bounded change
\[
 \nu'=\nu-C(e)(A(e)-a(e)I)^{-1}V
\]
makes the principal block diagonal. Indeed the new off-diagonal entry is \(C+aX-XA=0\) for \(X=C(A-aI)^{-1}\). Uniform bounds on \(X\) follow from the wave symmetrizer and the spectral separation. Pulling back the wave energy and Euclidean energies on \(\nu',\delta D\) gives a smooth uniformly positive symmetrizer. The frozen energy estimate therefore controls \(V,\delta D\) at the same Sobolev order and \(\delta b\) at one higher order. In the aligned frame every dust velocity with \(|b|<1/2\) and a fixed strict margin meets the gap condition.

At an overlap, write \(P_a\) for the wave spectral projection at the common eigenvalue. If \(C P_a\ne0\), then an eigenvector \(x\) of \(A\) with \(Cx\ne0\) gives
\[
 (\mathcal A-aI)(x,0,0)=(0,Cx,0)\ne0,\qquad
 (\mathcal A-aI)(0,Cx,0)=0.
\]
The corresponding Jordan chain rules out a positive symmetrizer also in this staggered norm. For the frozen principal system its solution from the first vector has a term \(i\rho t\,(0,Cx,0)\) after factoring out the common transport phase.

## A physical resonance on the curved slice

Take the LRS scalar polarization and a plane wave of phase \(\rho(x_\parallel-c_s t)\), with \(c_s^2=7/25\). In transverse spatial gauge \(h=2\psi P_\perp\), with longitudinal æther tilt fixed to zero. The leading lapse constraint gives \(n=-2\psi\) for \(c_{14}=1\), so \(h_{00}=-2n=4\psi\). For the longitudinal shift \(B_\parallel\), denote the shift derivative by \(d=\partial_\parallel B_\parallel\). The shift quadratic form has stationary value \(d=(1+c_2)\operatorname{tr}(\dot h/2)/c_2\). Thus \(d=(18/7)\dot\psi\), giving
\[
 h_{0\parallel}=B_\parallel=-\tfrac{18}{7}c_s\psi,
 \qquad
 h_{\parallel\parallel}=0 .
\]
Set the dust velocity to \(b=c_s e\). Its tangent \(v=(1,c_s e)\) satisfies \(\xi(v)=0\) for \(\xi=(-c_s,e)\). The invariant scalar metric amplitude at this resonance is
\[
 h(v,v)=\left(4-\tfrac{36}{7}c_s^2\right)\psi
       =\tfrac{64}{25}\psi .
\]
Adding a principal metric gauge variation \(\xi_\mu w_\nu+\xi_\nu w_\mu\) leaves this contraction unchanged. The scalar branch lies away from both auxiliary gauge cones, so the separated harmonic representative has the same invariant contraction.

In the linearized Christoffel term, the parts with \(\xi(v)\) vanish at resonance. The remaining term is \(-i\rho\,\xi^{\sharp\alpha}h(v,v)/2\). Substituting into the coordinate geodesic force, with \(\xi^\sharp=(c_s,e)\), yields the longitudinal amplitude
\[
 \frac{i\rho}{2}(1-c_s^2)h(v,v)e
   =i\rho\,\frac{576}{625}\psi\,e .
\]
It is nonzero on the physical scalar wave eigenvector. This gives \(CP_a\ne0\) in the actual scalar branch and excludes the one-derivative staggered symmetrizer at that speed.

A resonant frozen cell can be taken on exact balanced dust constraint data once the small-amplitude reference construction is applied. At \(s=1\), use a constant positive \(\mu\) and \(r_R=-R(\cos z,\sin z,0)\). Its canonical current integrates to zero. At \(z=0\) its physical dust velocity is along \(e_x\), with magnitude \(R e^{-\phi(a,R)}/\sqrt{1+R^2e^{-2\phi(a,R)}}\) in the corrected conformal metric. At \(a=0\) its derivative with respect to \(R\) is positive, and \(R=\sqrt{7/18}\) gives \(c_s\). The projected correction depends analytically on \((a,R)\), so the scalar implicit function theorem chooses a nearby \(R(a)\) keeping exact resonance for small positive \(a\). The reference is timelike and has positive proper density. The gravitational principal coefficients at the initial point still freeze to the aligned action, since the dust source has no metric derivatives and the æther tilt and mediator vanish there. [Gravitating dust initial data](https://github.com/the-omega-institute/trureturing-experiments/tree/b32a167405871266b2c128abf899f57713e2bc76/experiments/quantum-geometry/curved-dust)

These estimates and obstructions are for frozen symbols and the indicated Sobolev norms. A nonlinear evolution theorem requires a compatible variable-coefficient reduction and propagation of the dust and gravitational constraints.

## Replay

Run the standard-library script with Python 3.

    python3 -B ch39-dust-characteristics.py

The replay checks the equal-regularity Jordan block, the exact nonresonant shear, the scalar polarization and gauge-invariant force coefficient, and the resonant Jordan chain with rational arithmetic. The scalar speed is represented by its exact square \(7/25\).
