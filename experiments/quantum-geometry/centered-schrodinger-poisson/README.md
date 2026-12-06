# Binding and parity selection in a centered Schrödinger–Poisson model

The centered open-lattice Poisson equation can be coupled to an attractive Schrödinger equation to supply a static density. At every positive coupling and prescribed norm this Newtonian model has an exponentially localized energy minimizer. Every minimizer occupies a single spatial parity coset. The induced potential therefore retains the parity-resolved Coulomb charge. [Research issue #1353](https://github.com/the-omega-institute/trureturing-experiments/issues/1353) · [Static open-lattice flux](../open-static-parity/README.md)

## The supplied dynamical equations

Take fine spatial spacing \(a>0\), with \(D_i\) the centered spatial difference and \(L=-\sum_i D_i^2\). Set \(N=\sum_x|\psi(x)|^2>0\). The field \(\psi\) is a complex lattice amplitude, time is continuous, and \(g>0\) is a supplied coupling. In units with the kinetic coefficient set to one the equations are
\[
 i\partial_t\psi=L\psi-gU\psi,\qquad LU=|\psi|^2,\qquad U(x)\to0.
\]
On each parity coset the coarse Laplacian has nearest-neighbor coefficient \(\alpha=(2a)^{-2}\). Its Green kernel \(G\) on the coarse integer lattice is bounded, tends to zero, and has \(G(z)=1/(4\pi\alpha|z|)+O(|z|^{-3})\). It is strictly positive by the maximum principle. A negative minimum would propagate through neighbors to the source, where it is incompatible with the positive unit load. The same argument rules out a zero minimum after nonnegativity is known. Thus convolution defines \(U\) for every \(|\psi|^2\in\ell^1\) and maps this space into the bounded functions vanishing at infinity. The local Schrödinger evolution is well defined in \(\ell^2\) since the nonlinearity is locally Lipschitz there. Differentiating the norm gives zero by reality of \(U\) and self-adjointness of \(L\), so the finite-norm evolution extends to all times. [Cubic lattice Green asymptotics](https://doi.org/10.1098/rspa.2002.0985) · [Related coarse-lattice Choquard equations](https://arxiv.org/abs/2207.11424)

## Binding at every norm

First work on one coarse coset, with counting measure and \(\rho=|\psi|^2\), and put
\[
 K(\psi)=\langle\psi,L\psi\rangle,\qquad
 W(\psi)=\langle \rho,G*\rho\rangle,\qquad
 e(N)=\inf_{\|\psi\|_2^2=N}\left(K(\psi)-\tfrac g2 W(\psi)\right).
\]
Since \(L\) is positive and bounded and \(W\le \|G\|_\infty N^2\), the infimum is finite. To show it is negative, let \(w_R(z)=\prod_{i=1}^3(1-|z_i|/R)_+\), for a positive integer \(R\). Use \(\psi\) proportional to \(w_R\) at norm squared \(N\). If \(s_j=\sum_{k\in\mathbb Z}(1-|k|/R)_+^j\), then
\[
 s_2=\frac{2R^2+1}{3R},\quad s_3=\frac{R^2+1}{2R},\quad
 \|\!w_R\!\|_2^2=s_2^3,\quad K(w_R)=\frac{6\alpha}{R}s_2^2 .
\]
The last identity sums squared differences over coarse bonds. The potential energy obeys
\[
 W(\psi)\ge \frac{\langle|\psi|^2,w_R\rangle^2}{K(w_R)}
       =\frac{N^2(s_3/s_2)^6}{K(w_R)}.
\]
Indeed \(2\langle\rho,\lambda w_R\rangle-K(\lambda w_R)\le W(\psi)\) follows by completing a square in the Fourier variables, using the positive Laplacian symbol away from zero. Its reciprocal is integrable in dimension three. Optimizing over real \(\lambda\) gives the bound. The kinetic term of the normalized trial state is of order \(N/R^2\) and the attraction is bounded below in magnitude by a positive multiple of \(gN^2/R\). Hence \(e(N)<0\) for every \(N>0\).

For \(\gamma>1\), scaling a minimizing sequence by \(\sqrt\gamma\) multiplies its kinetic term by \(\gamma\) and its attraction by \(\gamma^2\). Since \(K\ge0\), this yields \(e(\gamma N)\le \gamma^2e(N)<\gamma e(N)\). Consequently \(e(N)<e(M)+e(N-M)\) for \(0<M<N\), by applying the strict inequality separately at both smaller norms. Rescaling trial fields also proves continuity of \(e\) at positive norm, since both \(K\) and \(W\) are bounded on bounded norm ranges. The bounds \(-g\|G\|_\infty N^2/2\le e(N)\le0\) give continuity at zero, with \(e(0)=0\).

For a minimizing sequence, the densities cannot converge to zero in supremum norm. Otherwise split the sum for \(W\) into finitely many relative offsets and their complement. The former terms go to zero with the supremum density, and the latter are bounded by \(N^2\) times the tail supremum of \(G\). This would contradict \(e(N)<0\). After coarse translations and a subsequence the fields have a weak limit \(\psi\ne0\) in \(\ell^2\). Write the remainder as \(\zeta_j\). Kinetic energies and masses split up to terms tending to zero by weak convergence. The cross term in \(|\psi+\zeta_j|^2\) tends to zero in \(\ell^1\). To see this, use pointwise convergence on a finite set and Cauchy–Schwarz against the small \(\ell^2\) tail of \(\psi\) off that set. The mixed potential term \(\langle G*|\psi|^2,|\zeta_j|^2\rangle\) also tends to zero, since \(G*|\psi|^2\) vanishes at infinity. The bounded kernel then gives the corresponding energy splitting. If \(\|\psi\|_2^2=M<N\), continuity would give \(e(N)\ge e(M)+e(N-M)\). Therefore the weak limit has full mass, convergence is strong, and it attains \(e(N)\).

## Selection of one parity and the induced potential

For a field on the full fine lattice, align its eight parity restrictions \(\psi_\sigma\) on the common coarse integer coordinates \(z\). Fold them into a single coset by setting \(v(z)=(\sum_\sigma|\psi_\sigma(z)|^2)^{1/2}\). Its norm is unchanged. The reverse triangle inequality on each bond gives \(K(v)\le\sum_\sigma K(\psi_\sigma)\). Its interaction \(W(v)\) includes all of the original same-coset terms and positive cross terms for any two occupied cosets. The original Poisson inverse acts separately on each coset, so those cross terms were absent from the original energy. Thus folding strictly decreases energy whenever at least two parities are occupied. A coarse minimizer extended by zero realizes the full minimum, and every full minimizer occupies one coset. Fine translations realize the same energy in each of the eight choices. There is also a quantitative gap. Write \(N_\sigma=\|\psi_\sigma\|_2^2\). The scaling estimate gives \(e(N_\sigma)\ge (N_\sigma/N)^2e(N)\), so the full energy satisfies
\[
 E(\psi)-e(N)\ge |e(N)|\left(1-\sum_\sigma (N_\sigma/N)^2\right).
\]
In particular, equal occupation of eight parities costs at least \(7|e(N)|/8\) above the unrestricted minimum.

Taking the absolute value of a minimizer does not increase the kinetic term and leaves the density fixed. A nonnegative minimizer consequently solves the multiplier equation
\[
 L\psi-gU\psi=\mu\psi,\qquad \mu N=K(\psi)-gW(\psi)<0 .
\]
It is positive throughout its occupied coset. A zero there would force every neighbor to be zero by the multiplier equation, and the zero would propagate through the coset. Equality in the bond inequality for taking absolute values then forces a constant phase on the occupied coset for every minimizer. The standing wave \(e^{-i\mu t}\psi\) supplies a static density and a static potential in the coupled equations. For decay of \(\psi\), choose a radius outside which \(gU\le|\mu|/2\). The function \(e^{-\beta |z|_1}\) satisfies \(L e^{-\beta |z|_1}\ge-6\alpha(\cosh\beta-1)e^{-\beta |z|_1}\). For small \(\beta>0\) it is an exterior supersolution of \(L+|\mu|-gU\). Multiply it by a constant to dominate \(\psi\) on the inner boundary. Both functions vanish at infinity, so the maximum principle gives an exponential bound.

In fine spatial units the occupied coset then has \(U(x)=8a^3N/(4\pi|x|)+O(|x|^{-2})\). This follows by convolving the Green expansion against the exponential density. Near the origin the finite first moment controls the difference between \(1/|x-y|\) and \(1/|x|\). The contribution from \(|y|>|x|/2\) is exponentially small by boundedness of the kernel. The potential is zero on the other seven cosets. Its outward flux through increasing coarse boxes tends to \(8a^3N\). The same total would give a different raw field if its mass were distributed across several parities.

The evolution preserves the energy and each parity norm individually, since the Hamiltonian acts separately on each parity. The minimizer set at fixed total norm is orbitally stable in \(\ell^2\). Indeed, an orbit starting arbitrarily close to this set has energy approaching \(e(N)\) and mass approaching \(N\). If later points stayed a fixed distance from the set along a sequence, rescaling them to norm squared \(N\) would produce a minimizing sequence. The gap estimate forces one parity to carry all but a vanishing mass. The energy of the other parities tends to zero by boundedness of \(L\) and \(G\), and the dominant parity is compact up to translations by the single-coset minimizing-sequence argument. This contradicts the positive distance. Conversely, data with positive occupations on two or more parities cannot converge strongly to a single-parity minimizer, even modulo translations and global phase.

The Poisson law and the attractive nonrelativistic coupling are supplied here. Relativistic backreaction and a quantum dynamics for the potential remain open.

## Exact replay

The replay evaluates the tensor tent sums by exact rational arithmetic. It produces negative upper bounds for the energy at several couplings and checks a two-coset folding calculation. The inequalities use a variational lower bound for the Green interaction, which avoids numerical quadrature of the lattice Green function.

~~~sh
python3 experiments/quantum-geometry/centered-schrodinger-poisson/ch39-centered-schrodinger-poisson.py
~~~
