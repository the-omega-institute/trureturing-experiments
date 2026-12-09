# Self-adjoint transverse operators for positive spatial measures

On the aligned expanding radiation branch with nonnegative æther expansion coefficient and mediator mass squared, a smooth nonnegative interior time window gives a self-adjoint transverse quadratic for every finite nonnegative spatial measure. This includes a point mass. In the all-order homogeneous Gaussian frame, the radial finite-mode realizations converge in strong resolvent sense with a common vacuum normal ordering. [Research issue #2120](https://github.com/the-omega-institute/trureturing-experiments/issues/2120) · [All-order Gaussian frame](https://github.com/the-omega-institute/trureturing-experiments/pull/2123)

## Positivity of the local quadratic

Use the flat comoving, aligned regular marked slice on the torus with \(c_{13}=0\), \(c_{14}>0\), \(c_2\ge0\), and nonnegative \(M^2\). Keep the two transverse covectors \(q=(A,Y)\) and their original covector momenta \(p\), with the metric, metric momentum, and other perturbations fixed at the background. The spatial momentum density of the nonmaterial fields has zero first variation on this restriction. Its matter contributions are quadratic because the spatial covectors and their momenta vanish at the background. The material volume stays fixed. The first variation of the other scalar row also vanishes pointwise, since its linear terms involving these variables are divergences of transverse fields. Hence \(\delta D_*=0\), and the second pressure-root coefficient gives the other-sector kinetic and gradient density divided by \(2h\).

The lapse-divergence term is the divergence of \(J=\Gamma p_a+\sum_X c_X^{\rm normal}p_{b_X}\). There is no quadratic term in \(J\), since \(\Gamma-1\) and \(c_X^{\rm normal}\) start at second order and the covector momenta vanish at the background. The linear divergence is zero by transversality. Thus these conclusions hold before applying the spatial test. [Regular parent Legendre chart and lapse term](https://github.com/the-omega-institute/trureturing-experiments/pull/2027) · [Marked pressure root](https://github.com/the-omega-institute/trureturing-experiments/pull/2007)

In the conformal normalization of #2086 the local density is
\[
 \frac{\lambda(\eta)}2
 \left(|p-Cq|^2+c_A^2|\operatorname{curl} A|^2+
 c_Y^2|\operatorname{curl}Y|^2+q^{\mathsf T}Uq\right),
 \qquad
 \lambda=(2h\ell)^{-1}>0 ,
\]
where \(d=3c_2/c_{14}\), \(U=\operatorname{diag}(d\ell^2h^2,M^2\ell^2)\), and \(C\) is the affine momentum coefficient \(\left(\begin{smallmatrix}-d\ell h&\beta\ell\\0&0\end{smallmatrix}\right)\). To see the local identity, expand the aligned transverse action before transforming the momenta. The spatial exterior terms give the two pointwise curl squares. The squared longitudinal divergence has zero linearized argument in this sector. The æther expansion at fixed metric contributes the local affine momentum term and the \(d\ell^2 h^2\) potential. The acceleration coupling is affine in the transverse velocity. The regular Legendre Hessian is block diagonal between the metric and these transverse velocities at the background. Holding the metric momentum fixed therefore gives zero first variation of its velocity, and stationarity cancels its second variation from the quadratic Legendre transform. Completing the remaining covector velocity square gives the displayed density with the original momenta. In particular \(U\) is positive semidefinite on the chosen branch. [Conformal Hamiltonian and its fixed covector momenta](https://github.com/the-omega-institute/trureturing-experiments/pull/2086) · [Transverse acceleration term](https://github.com/the-omega-institute/trureturing-experiments/pull/1677)

## The Friedrichs number operator

Take a real nonnegative \(\chi\in C_c^\infty\) supported in the interior of the conformal interval and a finite nonnegative spatial measure \(\nu\). Transport the displayed local quadratic with the isolated transverse flow and smear by \(\chi(\eta)d\eta\,d\nu(x)\). Use vacuum normal ordering in the Gaussian of #2118. Its finite Fourier number matrix \(A_{\min}\) is symmetric and nonnegative. The nonnegative form comes from pairing the complexified linear evolutions against the sum of local squares. The measure has bounded Fourier coefficients, so the all-order transport estimates give \(A_{\min}\phi\in\ell^2\) for every finite Fourier vector \(\phi\). They also give a Hilbert–Schmidt pair matrix \(B\). The one-particle space here retains the common original high-mode sector, with any prescribed fixed low-mode deletion.

The form of \(A_{\min}\) closes to its Friedrichs form \(a\), with finite Fourier vectors as a form core. Let \(A\) be the self-adjoint Friedrichs operator, and let \(\Pi_R\) denote radial Fourier projection on the same space. Set \(A_R=\Pi_R A_{\min}\Pi_R\), with zero action outside the retained modes. Its form is \(a_R(\psi)=a(\Pi_R\psi)\). The forms \(a_R\) converge to \(a\) in the sense of Mosco. For the lower bound, suppose \(\psi_R\rightharpoonup\psi\) with \(a_R(\psi_R)\) bounded along a subsequence. Then \(\Pi_R\psi_R\rightharpoonup\psi\). The vectors \(A^{1/2}\Pi_R\psi_R\) are bounded, and the weak closedness of the graph of \(A^{1/2}\) gives \(a(\psi)\le\liminf_R a_R(\psi_R)\). For recovery, approximate any \(\psi\) in the closed form domain by finite Fourier vectors in the form norm and use an increasing sequence of cutoffs retaining their supports. This yields \(A_R\to A\) in strong resolvent sense. [Mosco convergence of closed forms](https://www.sciencedirect.com/science/article/pii/S0022123684710937)

## The Fock operator and cutoff limit

On the algebraic direct sum of the domains of \(d\Gamma_n(A)\) in the \(n\)-particle sectors, define
\[
 H=d\Gamma(A)+\tfrac12\bigl(a^\dagger(B)+a(B)\bigr).
\]
The pair maps only between sectors \(n\) and \(n\pm2\); each such block has norm at most \(C(n+1)\|B\|_{\rm HS}\). The displayed operator is essentially self-adjoint on this sector-domain core. To verify this, test an adjoint-domain vector one sector at a time. The two neighboring pair maps are bounded on their sectors, so each component lies in the corresponding domain of \(d\Gamma_n(A)\). A Lipschitz particle-number cutoff equal to one below \(L\) and zero above \(2L\) now gives core vectors approximating the adjoint graph. The only commutator is with the pair term. Its cutoff difference is \(O(L^{-1})\) at the moving boundary and multiplies a bound \(O(L)\). The commutator is uniformly bounded and tends strongly to zero on the entire Fock space, first on finite particle vectors and then by density. [Particle-number graph cutoff for signed transverse quadratics](https://github.com/the-omega-institute/trureturing-experiments/pull/2101)

For the finite Fourier quadratic take the same vacuum normal ordering and put \(B_R=\Pi_R B\overline{\Pi_R}\), so that \(\|B_R-B\|_{\rm HS}\to0\). Strong resolvent convergence on the one-particle space gives strong convergence of each one-particle unitary group at fixed time. Its finite tensor powers give \(d\Gamma_n(A_R)\to d\Gamma_n(A)\) in strong resolvent sense on each fixed sector. For a vector \(\psi\) in the finite sector-domain core, let
\[
 \psi_{n,R}=(d\Gamma_n(A_R)+i)^{-1}(d\Gamma_n(A)+i)\psi_n
\]
on the finitely many occupied sectors. Then the vectors and their number images converge in norm. The Hilbert–Schmidt convergence of the pair kernels gives convergence of the pair images in all the finitely many neighboring sectors. Thus \(\psi_R\to\psi\) and \(H_R\psi_R\to H\psi\) on a core of the self-adjoint limit, which proves \(H_R\to H\) in strong resolvent sense. This realization uses finite Fourier vectors as a one-particle form core. The common nonlinear operator family for the full marked density remains open.

## Replay

    python3 -B ch39-transverse-measure-operator.py

The replay checks positivity of the point-weight number form and the separation of the number and pair matrices in a transverse mode fixture. The strong resolvent limit on the full Fock space follows from the form and core arguments.
