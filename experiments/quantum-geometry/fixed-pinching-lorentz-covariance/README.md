# Fixed-basis pinching under a Lorentz spin boost

Run `python3 ch39-fixed-pinching-lorentz-covariance.py` from this directory. The replay uses the Python standard library and exact fractions. It tests the fixed computational-basis partial dephasing of §39.13 under the specified normalized-congruence action. The basis, factorization into a spinor and a spectator, and normalized-congruence action are supplied model assumptions. [Experiment scope #984](https://github.com/the-omega-institute/trureturing-experiments/issues/984)

## Classification for fixed positive pinching

Let \(\Delta\) erase the off-diagonal entries and set \(D_\eta=(1-\eta)\,\mathrm{id}+\eta\Delta\) with \(0<\eta\le1\). For an invertible complex matrix \(M\), define \(F_M(\rho)=M\rho M^\dagger/\operatorname{tr}(M\rho M^\dagger)\). The denominator is strictly positive on every density matrix.

If \(D_\eta F_M=F_M D_\eta\) on density matrices, \(F_M\) sends every basis projector to a \(D_\eta\)-fixed state. The fixed states are diagonal. The image of a basis projector is the normalized rank-one projector onto its corresponding column of \(M\), so that column has exactly one nonzero entry. Invertibility puts these entries in distinct rows. Thus \(M\) is monomial, meaning a permutation times an invertible diagonal matrix.

Conversely, a monomial \(M\) permutes the diagonal and off-diagonal matrix units among their respective sets, up to their scalar factors. Hence \(X\mapsto MXM^\dagger\) commutes with \(\Delta\) and \(D_\eta\). The trace factor is the same for \(\rho\) and \(D_\eta\rho\) because \(M^\dagger M\) is diagonal. The converse follows after normalization. At \(\eta=0\), every invertible \(M\) commutes because the pinching map is the identity.

The support condition in this proof is the invertible single-operator case of the strictly incoherent dephasing criterion. Normalization adds the common-trace step. This experiment applies the condition to a specified spin-frame action with fixed measurement data. [Yadin et al., Phys. Rev. X 6, 041028, Eqs. (1)–(3)](https://doi.org/10.1103/PhysRevX.6.041028)

## A sharp trace-distance lower bound along the boost ray

Write \(P=\sigma_x\otimes I_4\) and \(B=e^{rP}\). On the spinor factor this is the real determinant-one matrix with diagonal \(\cosh r\) and off-diagonal \(\sinh r\). Its Lorentz action has rapidity \(2r\). Let \(t=\tanh(2r)\), \(\delta=1-\eta\) and \(x=\operatorname{tr}(P\rho)\). Since \(P^2=I\) and \(\Delta(P)=0\), cycling the trace gives \(x\mapsto(x+t)/(1+tx)\) under the boost and \(x\mapsto\delta x\) under pinching. The difference between the two expectation values is
\[
\frac{\delta x+t}{1+\delta tx}-\delta\frac{x+t}{1+tx}
=\eta t\left(1+\frac{\delta(1-t^2)x^2}{(1+tx)(1+\delta tx)}\right).
\]
Both denominators are positive because \(|x|\le 1\) and \(|t|<1\). Testing the two output states against \(P\), which has operator norm one, gives trace distance at least \(\eta|t|/2\) for every input, including inputs entangled with the spectator. A basis input attains the bound. Its difference matrix has just one off-diagonal pair with entries \(\eta t/2\) and eigenvalues \(+\eta t/2,-\eta t/2\) on that two-dimensional block.

Take the rational ray \(z>0\) with \(\cosh r=(z+z^{-1})/2\) and \(\sinh r=(z-z^{-1})/2\). Then \(t=(z^4-1)/(z^4+1)\) and the minimum distance approaches \(\eta/2\) as \(z\to\infty\). At \(z=3\) the spin matrix is \(\begin{pmatrix}5/3&4/3\\4/3&5/3\end{pmatrix}\), so \(t=40/41\). At \(\eta=1/2\) the minimum is \(10/41\). The basis seed and its boosted ray \(5e_0+4e_4\) both have integer representatives.

## Consequence for a continuous spin action

Suppose a continuous group action of \(SL(2,\mathbb C)\) is implemented by invertible normalized congruences and satisfies the fixed-basis covariance condition throughout the group. Its induced permutation of the basis projectors is continuous. Connectedness forces the trivial permutation, leaving diagonal congruences whose actions commute. The group is perfect. For example, conjugating upper and lower elementary shears by \(\operatorname{diag}(2,1/2)\) multiplies their shear parameters by \(4\) and \(1/4\), respectively. Every elementary shear is therefore a commutator, and the elementary shears generate \(SL(2,\mathbb C)\). The action factors through an abelian group and is consequently trivial on the density matrices. This argument also applies when only the density-matrix action is specified and its implementing matrices may differ by nonzero scalars.
