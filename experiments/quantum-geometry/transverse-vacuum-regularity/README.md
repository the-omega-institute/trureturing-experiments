# Short-time variation of the transverse Fock vacuum

In the marked radiation transverse æther–mediator block, positive-volume transport between frozen instantaneous representations has a Fock implementer. When either transverse coupling is nonzero, the vacuum moves by an amount of order \(|\delta|^{1/2}\) over a short conformal time step \(\delta\), even after minimizing over its phase. The signed corrected frame gives a differentiable vacuum ray. [Research issue #2165](https://github.com/the-omega-institute/trureturing-experiments/issues/2165) · [Reference energy of the transverse transfer](https://github.com/the-omega-institute/trureturing-experiments/pull/2164)

## The uniform short-time pairing

Use the expanding radiation normalization \(\ell=\eta\), a \(2\pi\)-periodic three-torus, \(c_{13}=0\), and the actual linear transverse block with positive speeds \(c_A,c_Y\). Both polarization directions are included. Work on a compact interval of positive conformal times, and fix an interior slice \(\eta\). For \(r=|k|>0\), write \(W=W(\eta)\) for the real symmetric matrix
\[
 W_{AA}=\frac{d}{4c_A^2\eta^2},\qquad
 W_{AY}=W_{YA}=\frac{b\sqrt{c_A/c_Y}}{2(c_A+c_Y)^2},\qquad
 W_{YY}=0 .
\]
The same matrix controls the leading creation term in the sharp-cutoff reference energy. [Transverse conformal Hamiltonian](https://github.com/the-omega-institute/trureturing-experiments/pull/2086) · [Instantaneous connection and signed correction](https://github.com/the-omega-institute/trureturing-experiments/pull/2096)

Let \(\beta_r(\delta)\) be the creation matrix of the instantaneous transfer from \(\eta\) to \(\eta+\delta\). Its leading short-time approximation is
\[
 B_{ij}(r,\delta)=\frac{W_{ij}}{r^2}
                    \left(e^{-irc_i\delta}-e^{irc_j\delta}\right).
\]
The estimate needed here is
\[
            \left(\sum_{k\ne0}\|\beta_{|k|}(\delta)-B(|k|,\delta)\|_{\mathrm{HS}}^2\right)^{1/2}
            =O(|\delta|).
\]
It uses different bounds above and below \(r=|\delta|^{-1}\). At all sufficiently high \(r\), the instantaneous generator's number part is its principal diagonal part of size \(r\) plus a bounded correction. Its pairing is \(-\zeta'(\eta)/r+O(|\delta|/r+r^{-2})\) along the step. The exact number propagator differs from the principal unitary by \(O(|\delta|)\), uniformly in \(r\). In the first Duhamel integral the fixed pairing \(-\zeta'(\eta)/r\) integrates exactly to \(B\), since \(-\zeta'_{ij}=-i(c_i+c_j)W_{ij}\). The difference is bounded by \(O(\delta^2/r+|\delta|/r^2)\). Further integrals in the pairing have at least two factors bounded by \(O(r^{-1})\) and obey the same bound. Finitely many low modes contribute \(O(|\delta|)\) in Hilbert–Schmidt norm by finite-dimensional smoothness.

For \(r>|\delta|^{-1}\), use the uniform oriented endpoint expansion from the transverse quadratic dynamics. There the order \(r^{-2}\) term is \(U_+W(\eta)/r^2-W(\eta+\delta)U_-/r^2\), and the remainder is \(O(r^{-3})\). Smoothness and the \(O(|\delta|)\) comparison of the number propagator with the principal unitary bound the difference from \(B\) by \(O(|\delta|/r^2+r^{-3})\). The estimates apply to both signs of \(\delta\). In dimension three, squaring and summing below the crossover contributes \(O(\delta^2)\), using \(\sum_{0<r\le R}r^{-2}=O(R)\) and \(\sum r^{-4}<\infty\). The squared tail is \(O(|\delta|^3)\). These estimates include repeated speeds, since on a short interval the same-speed number rotation differs from identity by \(O(|\delta|)\).

## The lattice coefficient

For \(a=c_i+c_j>0\), the squared leading amplitude in an entry contains \(r^{-4}[2-2\cos(ar\delta)]\). Writing \(\xi=|\delta|k\) gives
\[
 \lim_{\delta\to0}\frac{1}{|\delta|}
 \sum_{k\ne0}\frac{2-2\cos(a|k|\delta)}{|k|^4}
 =4\pi\int_0^\infty\frac{2-2\cos(ax)}{x^2}\,dx
 =4\pi^2 a .
\]
The Riemann sum converges on bounded annuli. Its scaled contribution from \(|\xi|\le \varepsilon\) is \(O(\varepsilon)\), since \(2-2\cos(ax)\le a^2x^2\), and the contribution from \(|\xi|\ge L\) is \(O(L^{-1})\) by lattice counting. The radial integral follows by integration by parts and the Dirichlet integral \(\int_0^\infty\sin(ax)/x\,dx=\pi/2\) for \(a>0\), or by inserting exponential damping first.

Choosing one real sine and one real cosine per unordered pair \(\{k,-k\}\) counts the full nonzero lattice. The two transverse polarizations give another factor two. The uniform Hilbert–Schmidt error is of smaller order than the main term. Thus the full creation norm satisfies
\[
 \lim_{\delta\to0}\frac{\|\beta(\delta)\|_{\mathrm{HS}}^2}{|\delta|}
      =A_\eta=8\pi^2\sum_{i,j}(c_i+c_j)|W_{ij}|^2
      =\frac{\pi^2d^2}{c_A^3\eta^4}
          +\frac{4\pi^2 b^2(c_A/c_Y)}{(c_A+c_Y)^3}.
\]
This is positive exactly when \(d\ne0\) or \(b\ne0\).

## Vacuum rays

For any implementer \(U_\delta\) of this transfer, the absolute vacuum overlap is the product of factors \(\det(I+\beta_r^*\beta_r)^{-1/4}\), with the stated lattice and polarization multiplicities. The operator norm of \(\beta(\delta)\) is \(O(|\delta|)\), by the short-interval integral equation and finite low modes. Therefore
\[
 -\log|\langle \Omega,U_\delta\Omega\rangle|
   =\tfrac14\|\beta(\delta)\|_{\mathrm{HS}}^2
      +o(|\delta|).
\]
Indeed the sum of squared eigenvalues of \(\beta^*\beta\) is bounded by \(\|\beta\|_{\rm op}^2\|\beta\|_{\mathrm{HS}}^2\). Minimizing over a scalar phase gives the squared ray distance
\[
 \inf_{\theta\in\mathbb R}\|U_\delta\Omega-e^{i\theta}\Omega\|^2
     =\tfrac12 A_\eta|\delta|+o(|\delta|).
\]
For nonzero couplings the ray is continuous and fails to have a norm derivative at the starting slice under every phase convention. This tests short-time vacuum regularity within the instantaneous representation.

For the previously constructed signed correction at both endpoints, the moving generator has pairing \(O(r^{-2})\). The short-interval equation gives \(\|\beta_r^{\rm corr}(\delta)\|_{\mathrm{HS}}\le C|\delta|r^{-2}\) above the fixed low cutoff. Modewise differentiation plus this bound yields a Hilbert–Schmidt derivative at \(\delta=0\). Choose the implementer phase so the vacuum overlap is positive near that point. The symmetric squeezed-state kernel is determined by the creation term and the bounded inverse of its number block, which tends strongly to the identity. Its Hilbert–Schmidt derivative therefore gives the two-particle derivative of the normalized vacuum vector. Terms with four or more particles are \(O(\|\beta^{\rm corr}(\delta)\|_{\mathrm{HS}}^2)\) in norm.

The corrected trajectory for a fixed starting slice is continuously differentiable on the compact slab. Its creation part is \(O(r^{-3})\) uniformly along the slab, and its mode equation gives a time derivative of order \(r^{-2}\) from the order-\(r\) number generator and the order-\(r^{-2}\) pairing generator. The derivative of the inverse number block is at most order \(r\) at each mode, so differentiation of the squeezed-state kernel still gives order \(r^{-2}\). Dominated convergence on the lattice and the normalized squeezed-vector expression give the claimed continuously differentiable ray. The case \(d=b=0\) already has the square-summable pairing generator in the instantaneous frame. [Higher-order transverse vacuum frame](https://github.com/the-omega-institute/trureturing-experiments/pull/2123)

## Replay

    python3 -B ch39-transverse-vacuum-regularity.py

The replay requires Python 3 with NumPy and SciPy. The recorded run used NumPy 2.5.5 and SciPy 1.18.1. The finite replay compares actual covector transport with the leading creation matrix at the crossover \(r|\delta|\) of order one. The lattice calculation evaluates the short-time rate using the stated real-mode multiplicities and checks the continuum integral. The analytic uniform bounds give the limit without a finite cutoff. The interacting quantum constraint remains open.
