# Clamped coordinate walls select different radiation domains along subsequences

Take the autonomous one-standing-mode radiation Hamiltonian at its first critical background, with positive free frequency, pure quartic Wick ordering and real nonzero coupling. Use the normalized quadratures aligned with the double null direction. The real Weyl expression is invariant under \((q,\xi)\mapsto(-q,-\xi)\). It has a nonzero constant fourth-derivative coefficient. On \([-L,L]\) impose \(u(\pm L)=u'(\pm L)=0\) and extend the clamped operator by the zero operator on \(L^2(\mathbb R\setminus[-L,L])\). The full family has no strong resolvent limit as \(L\to\infty\). Its subsequential limits form a circle of distinct self-adjoint extensions of the same minimal operator. The same conclusion holds in the two open regimes with exactly two simple real projective directions. [Critical-background analysis](https://github.com/the-omega-institute/trureturing-experiments/pull/2289) · [Open-interval analysis](https://github.com/the-omega-institute/trureturing-experiments/pull/2282) · [Boundary selection question](https://github.com/the-omega-institute/trureturing-experiments/issues/2290)

## Wall phases at the first critical background

Use the outward variable \(x=|q|\) on both ends, with the two local bases chosen by reflection. At fixed \(z\in\mathbb C\), the two slow oscillatory solutions are
\[
     s_\pm(x)=e^{\pm i\eta x}x^\gamma(1+O(x^{-1})),\qquad
     \eta=\sqrt{-d/a}>0,\qquad \operatorname{Re}\gamma=-1,
\]
where \(a<0\) is the quartic transverse coefficient and \(d=(\omega-a)/2>0\) the quadratic coefficient along the null line. Both slow solutions have the same \(\gamma\), because that exponent depends on \(\eta^2\). Their logarithmic derivatives are \(\pm i\eta+O(x^{-1})\). The exponentially growing fast solution \(g\) has \(g'/g=i\zeta_g x+O(x^{-1})\), with \(\zeta_g\ne0\). There is one exponentially decaying fast solution \(h\). These leading expressions and the leading slow amplitudes can be fixed identically for all \(z\), including real \(z\).

For large \(L\), eliminate the growing coefficient in the wall conditions with
\[
     \mathcal L_L v=v'(L)-[g'(L)/g(L)]v(L).
\]
Then \(\mathcal L_L g=0\), \(\mathcal L_L(s_+)/\mathcal L_L(s_-)=e^{2i\eta L}(1+O(L^{-1}))\), and \(\mathcal L_L(h)/\mathcal L_L(s_-)\to0\). If \(e^{2i\eta L}\to\ell\), the remaining wall equation selects the slow coefficient relation \(c_-=-\ell c_+\). The reflection uses the same \(\ell\) on both ends.

## Self-adjointness and the strong limit

The clamped operator on a finite interval is self-adjoint on \(H^4([-L,L])\) with these four boundary conditions. In Green's formula all boundary terms vanish on this domain. For \(z=\pm i\) the homogeneous boundary value problem has only the zero solution by symmetry. The four linear boundary equations for the integration constants are thus invertible, giving surjectivity of \(H_L-z\) on \(L^2([-L,L])\) by regular fourth-order ODE solvability. The exterior zero also gives a self-adjoint operator.

For the full-line expression, cut off the two slow solutions at spectral parameter zero separately near each end. All four reference functions are in the maximal domain. On the slow branches the endpoint Green form multiplied by \(i\) is diagonal with two nonzero opposite entries of equal magnitude. The fast decaying term contributes zero. For any maximal-domain function, Green pairings with the four references have finite limits by the integrated Green identity and Cauchy-Schwarz. These pairings, divided by the matching diagonal entries, give four continuous graph-norm trace coordinates. Testing on the reference functions shows surjectivity. The minimal domain is in the kernel, and the quotient by the minimal domain has dimension \(n_++n_-=4\). Hence these coordinates represent the whole boundary form. On a square-integrable homogeneous tail at any nonreal \(z\), they recover the actual slow coefficients, since the leading phases and flux entries agree with those of the real-energy references. The two lines \(c_-=-\ell c_+\), one at each end and with \(|\ell|=1\), give a maximally isotropic space and thus a self-adjoint separated extension \(H_\ell\).

To show convergence, fix compactly supported \(f\in L^2\), \(z\notin\mathbb R\), and \(u_L=(H_L-z)^{-1}f\). For large \(L\) the exterior component of \(u_L\) is zero. The resolvent estimate bounds \(u_L\) uniformly in \(L^2\). Between the support of \(f\) and a wall, express \(u_L\) in the four fixed homogeneous solutions at \(z\). On a fixed interval there, their positive definite Gram matrix bounds the coefficients by the \(L^2\) norm. If a subsequence of \(u_L\) converges weakly, these coefficients converge because they are bounded linear functionals of the restriction to the fixed interval. The weak limit solves the distributional resolvent equation. Its growing coefficients vanish by square integrability. The eliminated wall equation then gives the two boundary relations for \(H_\ell\). Uniqueness of the \(H_\ell\) resolvent identifies every weak cluster point along \(e^{2i\eta L}\to\ell\). With inner product linear in its second argument, self-adjointness gives
\[
        \operatorname{Im}\langle f,u_L\rangle
        =\operatorname{Im}(z)\|u_L\|^2 .
\]
The same identity holds for the weak limit. Hence the norms converge and the convergence is strong. Density of compact sources and the uniform bound \(1/|\operatorname{Im}z|\) give strong resolvent convergence.

Every phase \(\ell\) is reached along some sequence of wall radii. Two phases give different domains by choosing a reference combination supported at one end with nonzero slow trace on one line. Conversely, from any strongly convergent sequence a further subsequence has convergent phases by compactness of the circle. Thus its limit belongs to this same family.

## Open regimes with two simple real directions

Let \(p(y)=P_4(1,y)\) in canonical coordinates with a nonzero coefficient \(c\) of \(\xi^4\). Choose the two real roots \(y_+>y_-\) and the growing nonreal slope \(\zeta_g\). The real-root asymptotics are \(e^{iy_j x^2/2}x^{\gamma_j}\) with \(\gamma_j=-3/2-iP_2(1,y_j)/p'(y_j)\). Forming \(\mathcal L_L\) gives the leading relative wall value
\[
    \frac{y_+-\zeta_g}{y_--\zeta_g}
      e^{i(y_+-y_-)L^2/2} L^{\gamma_+-\gamma_-}(1+o(1)).
\]
Here the global reflection still gives the same outward basis at both ends. Use the flux coordinates \(\widetilde c_j=\sqrt{|p'(y_j)|}\,c_j\). The factor multiplying \(\widetilde c_+\) in the wall relation has limiting modulus one, because
\[
           |p'(y_j)| = |c|\,|y_+-y_-|\,|y_j-\zeta_g|^2 .
\]
The phase is a nonconstant quadratic function of \(L\) plus a real logarithmic term and a constant, so every phase is a subsequential limit. The Green pairings with real-energy references read the same normalized coefficients. The two slow references in the previous proof are replaced by the two real-root oscillatory references. The finite interval and strong resolvent arguments then give the same type of circle of separated domains in each open regime.

## Replay

    python3 -B ch39-radiation-position-wall.py

The finite-element replay uses the representative critical normal form \(P_4=-q^2\xi^2-\xi^4\) with free frequency \(1\). Its Weyl Hamiltonian is \(-D^4-Dq^2D+q^2+4D^2-1/2\), with \(D=-i\partial_q\), and \(\eta=1\). Cubic Hermite elements impose the clamped conditions on both the value and derivative. The script tracks \(\langle f,(H_L-i)^{-1}f\rangle\) with compact source \(f(q)=(1-q^2)_+^3\) along \(L=j\pi\) and \(L=j\pi+\pi/2\), and compares two spatial meshes. At \(j=12\) the two answers differ by about \(0.05247\), while halving the mesh changes them by less than \(1.4\times10^{-6}\). The analytic proof gives the domain result for the marked radiation symbol, and the numerical replay illustrates the wall mechanism on this representative symbol. Selecting a physical domain and testing Fock occupation cutoffs remain open.
