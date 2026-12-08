# Second-order cutoff convergence after scalar and quadratic subtraction

For the time-smoothed three-scalar cubic in the marked ADM radiation chart, an exact cutoff-dependent scalar and Hermitian quadratic subtraction gives convergence of the second Dyson coefficient on each finite occupation vector. The correction is defined from the integrated commutator. [Research issue #2221](https://github.com/the-omega-institute/trureturing-experiments/issues/2221) · [First-order energy estimate](https://github.com/the-omega-institute/trureturing-experiments/pull/2213)

## The integrated commutator

Work in the flat expanding marked radiation model with fixed material density, homogeneous log-volume clock and fixed linear scalar curvature variables. Let \(\mathcal D\) be the finite span of finite-support occupation vectors for the nonzero lattice modes, and let \(f\) be real and smooth with compact support at positive conformal time. The interaction-picture Wick cubic \(V_R(t)\) includes the factor \(f(t)\). Its three mode radii are bounded by \(R\). Each finite-cutoff cubic maps \(\mathcal D\) into itself and is symmetric there. Define
\[
 T_R=\int V_R(t)\,dt,\qquad
 D_R=-\int_{s<t}V_R(t)V_R(s)\,ds\,dt,\qquad
 A_R=-\frac{1}{2i}\int_{s<t}[V_R(t),V_R(s)]\,ds\,dt .
\]
All three expressions are defined on \(\mathcal D\). The integrals involve finitely many monomials at fixed \(R\). Taking adjoints there interchanges the order of the factors. The two time-ordering regions fill the time square up to its diagonal, so
\[
 D_R=-\tfrac12T_R^2+iA_R.
\]
In particular \(A_R\) is Hermitian. The same coefficient is obtained from finite occupation projections that retain all intermediate states reachable in two steps from the chosen initial and final occupations.

Expand the commutator by moving annihilators past creators. A cross contraction contains one creation and one annihilation with identical momentum. The zero-contraction term is the normal product of the two cubics and cancels in the commutator. One, two and three cross contractions give, respectively, Wick degrees four, two and zero. Write \(A_{R,4},A_{R,2},A_{R,0}\) for these terms including their integrals. Each is Hermitian, since taking adjoints of a Wick monomial preserves its degree. The scalar \(A_{R,0}\) is the vacuum imaginary coefficient. The leading fixed-mode quadratic term can also be represented by a spatial differential operator. [Vacuum phase](https://github.com/the-omega-institute/trureturing-experiments/pull/2217) · [Leading local quadratic representative](https://github.com/the-omega-institute/trureturing-experiments/issues/2219)

Set \(Q_R=A_{R,0}+A_{R,2}\). A Hamiltonian correction \(+\lambda^2 g(t)Q_R\) in the free interaction picture, with a real smooth compactly supported \(g\) of integral one, contributes \(-iQ_R\) to the second coefficient. Equivalently, at each \(t\), integrate the earlier variable \(s<t\) in the definition of \(A_R\) and use its scalar and quadratic parts as a time-dependent correction. Both choices depend on the time test that defines the perturbation. The corrected coefficient is exactly
\[
             D_R^{\rm sub}=-\tfrac12T_R^2+iA_{R,4}.
\]

## Momentum of the sole quartic contraction

In a quartic term only one mode connects the two vertices. Each cubic conserves signed momentum, so the internal mode is fixed by the two external modes at either vertex. The two equations are consistent precisely when the external quartet conserves momentum. A contraction whose internal mode is forced to zero is absent in the nonzero-mode model at every cutoff.

For fixed input and output occupation vectors, any annihilation slot in the external Wick monomial must belong to the finite input support, and any creation slot must belong to the finite output support after the annihilations. Thus only finitely many external assignments can contribute to their matrix element. The internal momenta for these assignments form a finite set as well. Each quartic matrix element therefore stabilizes exactly once the cutoff includes that set. The Hermitian part satisfies
\[
 \langle\phi,T_R^2\psi\rangle=\langle T_R\phi,T_R\psi\rangle ,
\]
which converges for fixed \(\phi,\psi\in\mathcal D\) by the first-order column limit. This gives a second-order limit of every matrix element on \(\mathcal D\).

## Norm convergence on the finite occupation span

The compact smooth window gives more decay than is needed for matrix-element convergence. In a quartic integral write \(t=u+v,\ s=u\) with \(v>0\). Between an input of free energy \(E_{\rm in}\) and an output of energy \(E_{\rm out}\), the common time phase is \(e^{i(E_{\rm out}-E_{\rm in})u}\). The remaining phase depends on \(v\) and the assignment of momenta to the two vertices. Internal momenta have opposite time signs at the two ends of a contraction, so they cancel from the common phase. Integration by parts in \(u\) never crosses the boundary \(v=0\). The time weights are compactly supported and all coefficient derivatives on their support have polynomial bounds in the external radii, because the internal mode is fixed by them.

With the input fixed in \(\mathcal D\), any external momentum above its support must be created. The difference \(E_{\rm out}-E_{\rm in}\) then grows at least linearly with the largest such radius, up to an input-dependent constant. Arbitrarily many integrations in \(u\) therefore give uniformly square-summable quartic output tails, even with a fixed extra power of the free energy. The number of external choices up to a given radius is only polynomial. Together with exact stabilization of each entry, this proves convergence of \(A_{R,4}\psi\) in each fixed free-energy power norm for \(\psi\in\mathcal D\).

For the first-order column \(T_R\psi\), the single interaction time gives the same rapid decay in the external energy difference on fixed inputs. There are only finitely many particle-number sectors in the output. Hence \(T_R\psi\to T_f\psi\) even in the \(D((1+H_0)^{11/2})\) norm. The uniform first-order bound and cutoff convergence on that energy domain then give
\[
 \|T_R^2\psi-T_f(T_f\psi)\|
 \le C\|(1+H_0)^{11/2}(T_R\psi-T_f\psi)\|
       +\|(T_R-T_f)T_f\psi\|\longrightarrow 0 .
\]
Here \(T_f\) on the energy domain is the extension of the first-order cubic provided by its graph bound. This proves norm convergence of the corrected second coefficient on \(\mathcal D\).

The scalar and quadratic subtractions above are the exact integrated coefficients at each cutoff. The all-order dynamics and a description of the optimal graph domain of the second coefficient remain open.

## Replay

    python3 -B ch39-marked-radiation-weak-second-order.py

The replay uses exact Gaussian rationals and the Python standard library. It verifies the time-order identity by direct ladder action and by normal ordering. With external radii at most two, 34 quartic coefficients stabilize at cutoff four. The scalar, diagonal quadratic and pair quadratic coefficients still depend on the cutoff, and the tested Hermitian correction cancels them from the anti-Hermitian Dyson term.
