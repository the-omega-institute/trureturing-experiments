# Infinite Wick series on the acoustic relational patch

On the exact material-label patch, the free projected spectator admits local Wick polynomials at every finite degree. An infinite Wick series with fixed complex coefficients and the prescribed vacuum particle components has no ordinary distributional two-point function. This includes the state-ordered phase with any nonzero real angle. The obstruction uses metric-spacelike pairs in the existing positive acoustic Hadamard state. [Acoustic relational state](https://github.com/the-omega-institute/trureturing-experiments/tree/79c28b1b8efeebf85eb5fbdb0306e756a260e869/experiments/quantum-geometry/mediator-acoustic-hadamard) · [Research issue #1824](https://github.com/the-omega-institute/trureturing-experiments/issues/1824)

## A positive spacelike singularity

Use the linear relational readout \(Z=g^{-1}(\delta Y,X_0)\) from the independent-label patch, with the spectator \(Y\) vanishing on the background. Its two-point distribution \(W\) is the acoustic spectator's two-point function contracted against the same real smooth fiber evaluator in both variables and expressed in the label coordinates. The evaluator is nonzero at a point \(o\), and the leading projected Hadamard coefficient is strictly positive there. The acoustic tangent cone lies inside the physical metric cone, so \(W\) is real at metric-spacelike separation by Hermiticity and the causal commutator. [Vector-valued Hadamard form and scaling limit](https://arxiv.org/abs/math-ph/0008029)

Choose a relatively compact coordinate patch near \(o\), with the acoustic metric at \(o\) in an orthonormal frame adapted to the æther time direction. A short spatial displacement along the first coordinate axis is spacelike in both metrics. Let \(f_\epsilon,g_\epsilon\) be nonnegative unit-integral smooth densities in coordinate balls of radius a fixed small multiple of \(\epsilon\), centered at \(o\) and a coordinate distance \(\epsilon\) away along that axis. The supports remain metric-spacelike separated for sufficiently small \(\epsilon>0\). This can be done in a physically causally convex neighborhood so the local separation is also the separation for the causal kernel on the original slab. The positive squared acoustic geodesic interval between the two supports is bounded above and below by positive constants times \(\epsilon^2\). This follows from the leading acoustic quadratic form uniformly on the two rescaled balls, with a strict spacelike margin. The coordinate chart can be transferred to the label patch by its local diffeomorphism.

On these products of supports the four-dimensional Hadamard form has a real leading term given by the smooth projected coefficient divided by the positive acoustic squared interval. That coefficient is bounded below by a positive constant. The logarithmic and smooth terms are \(O(1+|\log\epsilon|)\) there. Hence there is a fixed \(c_0>0\) with
\[
 W(x,y)\ \ge\ c_0\epsilon^{-2}
 \qquad (x,y)\in\operatorname{supp}f_\epsilon\times\operatorname{supp}g_\epsilon
\]
for all sufficiently small \(\epsilon\). The use of unit-integral coordinate densities avoids volume factors in this bound. Multiplication by the smooth nonzero measure density would give the same powers if ordinary test functions were used.

## Particle components and finite distribution order

Take constant coefficients \(a_n\in\mathbb C\) and Wick order relative to the given free state. Suppose a purported smeared field \(V(f)\) has the prescribed vacuum particle components
\[
 \Pi_n V(f)\Omega=a_n\, {:Z^n:}_W(f)\Omega,\qquad n\ge0,
\]
where \(\Pi_n\) is the projection onto the \(n\)-particle subspace. For a fixed degree, these vacuum vectors are those of the free Wick powers. Their scalar products are \(n!\,W^n(\bar f\otimes g)\) by contraction of the \(n\) distinct slots. In particular the pairing uses the ordinary smooth function \(W^n\) on the separated supports just constructed. [Wick polynomials on curved spacetimes](https://arxiv.org/abs/gr-qc/9510056)

If the prescribed vacuum vectors exist in the same Fock space, orthogonality forces their two-point form to obey
\[
 \langle V(f_\epsilon)\Omega,V(g_\epsilon)\Omega\rangle
   =\sum_{n\ge0}n!|a_n|^2
      \int f_\epsilon(x)g_\epsilon(y)W(x,y)^n .
\]
The Hilbert-space sum converges absolutely by Cauchy–Schwarz. Its terms for these two nonnegative tests are nonnegative and each individual term gives a lower bound \(n!|a_n|^2 c_0^n\epsilon^{-2n}\). The same lower bound would be necessary for any distributional limit of the partial-series two-point functions, since it holds on this product test for every partial cutoff containing degree \(n\).

An ordinary two-point distribution has finite order \(m\) on a fixed compact subset of the product patch containing these supports. The derivatives through order \(m\) of the product of the two normalized four-dimensional bumps are bounded by \(C_m\epsilon^{-8-m}\). Therefore the absolute two-point pairing is at most \(C\epsilon^{-8-m}\). If infinitely many \(a_n\) are nonzero, choose one with \(2n>8+m\). The lower bound for that one fixed term contradicts the distribution bound as \(\epsilon\) tends to zero. This uses no assumption on the rate of decay of \(a_n\). In particular compactly supported smooth spacetime tests cannot support an ordinary operator-valued realization with a distributional two-point function and all these prescribed sectors. The argument also applies when the vacuum map on compact tests is a continuous Hilbert-valued distribution, since its norm has a finite seminorm bound there.

For \(a_n=(i\lambda)^n/n!\) and real \(\lambda\ne0\), the separated two-point sum is \(\exp(\lambda^2 W(x,y))\). Each finite Wick degree still exists, while this exponential has no ordinary distributional extension across the accumulation of spacelike pairs. Alternative test spaces for infinite Wick series are treated in the flat-space literature. Other quantizations of nonlinear material readings and the interacting relational algebra on this curved background remain open. [Wick-series test spaces](https://arxiv.org/abs/math-ph/0010001) · [Convergence with analytic tests](https://arxiv.org/abs/math-ph/0104007)

## Replay

Run the standard-library script with Python 3.

    python3 -B ch39-relational-wick-series.py

The replay checks the exact spacelike margin of the two rescaled windows in the unit normalized massless acoustic model with speed \(1/2\). It checks the covariance lower bound there and the power by which a single nonzero Wick degree beats candidate finite distribution orders. The curved projected Hadamard estimate and the distributional contradiction use the proof above.
