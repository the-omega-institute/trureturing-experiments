# Fixed-basis pinching under a Lorentz spin boost

Run `python3 ch39-fixed-pinching-lorentz-covariance.py` from this directory. The replay uses the Python standard library and exact fractions. It tests the fixed computational-basis partial dephasing of §39.13 under the specified normalized-congruence action. The basis, factorization into a spinor and a spectator, and normalized-congruence action are supplied model assumptions. [Experiment scope #984](https://github.com/the-omega-institute/trureturing-experiments/issues/984)

## Classification for fixed positive pinching

Let \(\Delta\) erase the off-diagonal entries and set \(D_\eta=(1-\eta)\,\mathrm{id}+\eta\Delta\) with \(0<\eta\le1\). For an invertible complex matrix \(M\), define \(F_M(\rho)=M\rho M^\dagger/\operatorname{tr}(M\rho M^\dagger)\). The denominator is strictly positive on every density matrix.

If \(D_\eta F_M=F_M D_\eta\) on density matrices, \(F_M\) sends every basis projector to a \(D_\eta\)-fixed state. The fixed states are diagonal. The image of a basis projector is the normalized rank-one projector onto its corresponding column of \(M\), so that column has exactly one nonzero entry. Invertibility puts these entries in distinct rows. Thus \(M\) is monomial, meaning a permutation times an invertible diagonal matrix.

Conversely, a monomial \(M\) permutes the diagonal and off-diagonal matrix units among their respective sets, up to their scalar factors. Hence \(X\mapsto MXM^\dagger\) commutes with \(\Delta\) and \(D_\eta\). The trace factor is the same for \(\rho\) and \(D_\eta\rho\) because \(M^\dagger M\) is diagonal. The converse follows after normalization. At \(\eta=0\), every invertible \(M\) commutes because the pinching map is the identity.

The support condition in this proof is the invertible single-operator case of the strictly incoherent dephasing criterion. Normalization adds the common-trace step. This experiment applies the condition to a specified spin-frame action with fixed measurement data. [Yadin et al., Phys. Rev. X 6, 041028, Eqs. (1)–(3)](https://doi.org/10.1103/PhysRevX.6.041028)

## Closure when both output parameters may change

Fix the computational detector and an input strength \(0<\eta\le1\).
Let \(W_\eta=\{D_\eta(P_\psi):\psi\ne0\}\), where \(P_\psi\) is the
normalized pure-state projector. In dimension \(d\ge3\), an invertible
complex congruence satisfies
\[
 F_M(W_\eta)\subseteq\bigcup_{0\le\eta'\le1} W_{\eta'}
\]
exactly when \(M\) is monomial. The same equivalence holds for rational
real filters and the family with integer seed representatives and
rational pinching strength. This tests closure even when the output
seed and pinching strength can both be refitted.

For each pair of distinct columns \(j,k\), use seed \(e_j+e_k\).
Its pinched state is strictly positive on the two occupied coordinates
and has rank two. The congruence preserves rank, and a row of the
image has positive diagonal entry exactly when that row meets one of
the two input columns. Every rank-two output of the prescribed form
has positive output pinching strength and exactly two occupied
coordinates. Consequently the union of supports of each pair of
columns of \(M\) has exactly two rows. If a column had two occupied
rows, every column would be confined to those rows, which contradicts
invertibility in \(d\ge3\). Each column therefore has one occupied row,
and these rows are distinct. Conversely, a monomial congruence maps
\(D_\eta(P_\psi)\) to \(D_\eta(P_{M\psi})\) by the diagonal and trace
identities above. For rational \(M\), clear the denominators of \(M\psi\).

For a local filter on \(A\), lift \(g=I+\nu\,n\cdot\sigma\) to
\(M=g\otimes I_4\) in bit order \(ABC\). In the strictly positive range
\(0\le\nu<1\), \(M\) is monomial exactly when \(g\) is diagonal since
\(g\) has strictly positive diagonal entries. Thus for \(\nu>0\) the
axis must be parallel or antiparallel to the detector's \(Z\) axis.
At \(\eta=0\) the input is pure and an invertible congruence carries
it to another pure state. These conclusions use the specified
single-cell congruence and a fixed detector. [Frozen normalized boost and order-defect result](https://github.com/the-omega-institute/trureturing/pull/40601)

For the rational transverse choice \(g=I+X/2\), use
\(\psi=e_0+e_1\) and \(\eta=1/2\). The replay finds unnormalized trace
\(5/4\) and output support \(\{0,1,4,5\}\). For every candidate
\(D_{\eta'}(P_\varphi)\) the ratio
\[
 \frac{|\rho_{ij}|^2}{\rho_{ii}\rho_{jj}}=(1-\eta')^2
\]
is constant among occupied pairs. The actual ratios for \((0,4)\) and
\((0,1)\) are \(1\) and \(1/4\); their cleared residual
\(|\rho_{04}|^2\rho_{11}-|\rho_{01}|^2\rho_{44}\) is \(3/250\).
The computational populations and the expectations of
\(X_A P_{B0}P_{C0}\) and \(P_{A0}P_{B0}X_C\) suffice for this real
fixture. Both expectations are \(2/5\). The diagonal control
\(g=I+Z/2\) keeps the same pinching strength and filters the seed.

## Minimum number of two-slot preparations

Fix \(d\ge3\), \(0<\eta\le1\), and an arbitrary graph \(G\) on the \(d\)
detector coordinates. For each edge \(\{j,k\}\), prepare the pinched state
with seed \(e_j+e_k\). Test whether its image under an invertible
normalized congruence \(F_M\) lies in some \(W_{\eta'}\), allowing an
arbitrary complex output seed and output \(0\le\eta'\le1\).

These tests force \(M\) to be monomial for every invertible complex \(M\)
if and only if every vertex has degree at least two.

Each passing edge requires exactly two rows in the union of its two
column supports, as in the family closure proof. Every column is
nonzero. If a column \(j\) had two or more occupied rows, each neighbor
would be supported on the same two rows and \(j\) would have exactly
two occupied rows. Two distinct neighbors would put three columns in
a two-dimensional subspace, contrary to invertibility.

Conversely, suppose \(j\) has one neighbor \(k\). If \(j\) is isolated,
choose any \(k\ne j\). Use the shear \(M=I+\alpha E_{kj}\) with
\(\alpha\ne 0\). It is invertible and is not monomial. Every tested
edge avoiding \(j\) is fixed as a state. If \(\{j,k\}\) is tested, its
filtered state remains on that two-coordinate subspace. Every PSD
density matrix of trace one on a two-coordinate subspace belongs
to the union of the complex pinched pure families. For positive
populations \(a,b\), take a pure seed with moduli \(\sqrt a,\sqrt b\)
and relative phase matching the off-diagonal entry \(c\). The
strength \(\eta'=1-|c|/\sqrt{ab}\) is in \([0,1]\), since positivity
gives \(|c|\le\sqrt{ab}\). If one population vanishes, positivity
forces zero coherence and the state is pure. The shear therefore
passes the prescribed tests.

The handshaking identity gives a lower limit of \(d\) tested edges.
A cycle has degree two at every vertex and attains the limit. This
count concerns two-slot input preparations and free complex refits.
The dimension-eight protocol thus needs eight pair preparations for
this certification criterion.
For rational input strength the same minimum holds even with rational
output strength and integer seed representatives. Put \(t=1-\eta\).
On the only potentially changed edge the shear on its ordered pair is
\(\begin{psmallmatrix}1&0\\s&1\end{psmallmatrix}\), and the raw image is
\[
 \frac12\begin{pmatrix}1&s+t\\s+t&s^2+2ts+1\end{pmatrix}.
\]
For \(0<t<1\), take \(s=-2t\). The image has trace one and is precisely the
pinched state of \(e_j-e_k\) at the original strength. When \(t=0\), take
\(s=4/3\). The image has diagonal ratio \(25/9\), and the refit uses
seed \(3e_j+5e_k\) and \(\eta'=1/5\). Thus every failing graph admits a
rational nonmonomial shear that passes all its pair tests.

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

## Two calibrated axes bound errors of a fixed channel

Fix one spectator preparation and the same qubit channel \(E\) throughout. The channel may be non-unital and may describe the reduced action of a spin-spectator channel on that preparation. On either orthogonal Pauli axis \(P_i\in\{X,Z\}\), define
\[
\operatorname{tr}\!\left[P_i E\!\left(\frac{I+mP_i}{2}\right)\right]=b_i+a_i m.
\]
Linearity gives this affine dependence. The two ordering trials start from \(I/2\). For \(s\in\{-1,+1\}\) use the accepted operation with Kraus matrix \(K_{i,s}=(2I+sP_i)/3\). Its normalized congruence acts on the same-axis expectation as \(m\mapsto (m+s\beta)/(1+s\beta m)\), with \(\beta=4/5\). When the filter is first, the conditional expectation after \(E\) is \(b_i+s\beta a_i\). When the filter is last, it is \((b_i+s\beta)/(1+s\beta b_i)\). Thus the signed difference and the largest normalized defect are
\[
d_{i,s}=s\beta\!\left(a_i-\frac{1-b_i^2}{1+s\beta b_i}\right),
\qquad
e=\max_{i,s}\frac{|d_{i,s}|}{\beta}.
\]
The acceptance probability is \(5/9\) before the channel and \((5+4s b_i)/9\) after it. Both are positive, including for a pure reset. Each normalized output is defined by its own accepted trials.

Positivity of the two eigenstate outputs gives \(|a_i|+|b_i|\le1\). Their two-coordinate projections onto the \(XZ\) disk have average \((b_x,b_z)\). Average the squared lengths of these two projections. The squared length of the half-difference is at least \(a_i^2\), which gives \(a_i^2+b_x^2+b_z^2\le1\) on each axis.

Suppose \(e\le1/4\). At least one axis has \(|b_i|\le1/\sqrt2\). For an axis with \(|b_i|\le\beta\), taking the sign that makes the denominator \(1-\beta|b_i|\) gives \((1-b_i^2)/(1-\beta|b_i|)\ge1\), hence \(a_i\ge1-e\). This applies to the first axis and yields \(b_x^2+b_z^2\le1-(1-e)^2\le7/16\). Consequently it applies to both axes. The resulting \(a_i\ge1-e\) and \(|b_i|\le1-a_i\) bound the probability of obtaining the wrong Pauli outcome after preparing **any** of the four eigenstates by \(e\). The proof also works with common calibrated \(3/4\le\beta<1\).

A \(Z\)-reset has zero defect in both \(Z\) orderings even though it flips the negative \(Z\) eigenstate with certainty. The \(X\) orderings give normalized defect \(1\) for this same channel. An exact zero on both axes forces each of the four pure eigenstates to be fixed. For a qubit channel every Kraus operator must then preserve both \(Z\) rays and the \(+X\) ray, so every Kraus operator is proportional to \(I\). The reduced channel is the identity at that spectator preparation.

### Replay and measurement

Run **`python3 two_axis_boost_calibration.py`** in this directory. The standard-library replay multiplies the Kraus matrices for both orders, checks their acceptance, and compares with separately calculated Pauli errors. A rational rotation gives defect \(800/10201\) and worst error \(400/10201\). A non-unital amplitude-damping control has the same worst error and defect \(7056720/100796081\). Identity, phase flip, complete \(Z\) pinching and \(Z\)-reset supply zero, large-error and single-axis-blind controls.

The rational preparation is compatible with the two supported slots of the world matrix and a pure fixed spectator. The center has seed \((1,1)\) and \(\eta=1\). Filtering first on \(X\) produces the seeds \((1,\pm1)\) at \(\eta=1/5\). Filtering first on \(Z\) produces diagonal probabilities \(9/10,1/10\) or the reverse, represented by \((3,1)\) or \((1,3)\) at \(\eta=1\).

For measured differences \(\widehat d_{i,s}\) with simultaneous error radii \(r_{i,s}\), use \(e_{\rm upper}=\max_{i,s}(|\widehat d_{i,s}|+r_{i,s})/\beta_{\rm lower}\), with a calibrated lower bound \(\beta_{\rm lower}\ge3/4\). The wrong-outcome conclusion applies when \(e_{\rm upper}\le1/4\). Conversely, a difference interval excluding zero tests the specified fixed-channel covariance. The protocol models frame changes by the conditional spin filters and holds the channel and spectator preparation fixed across orderings. A detector or environment transported with the frame changes those hypotheses.

### Control for spin–spectator correlations

Keep the same initial Bell state \(\lvert\Phi^+\rangle=(\lvert00\rangle+\lvert11\rangle)/\sqrt2\) of spin and spectator for all settings, and let their joint channel be SWAP. The two unfiltered marginals are both \(I/2\). Filtering first on \(P_i=X,Z\) conditions the spectator to \((I+s\beta P_i)/2\), which SWAP transfers to the measured spin. Filtering last starts from the swapped Bell state and gives the same spin expectation \(s\beta\). The exact joint replay gives acceptance \(5/9\) for both orders and zero difference in all four settings. With independent product preparation against a spectator in \(I/2\), SWAP instead returns \(I/2\) for each input and the four eigenstate errors are all \(1/2\).

For the fixed-channel inference, prepare the spin independently of the spectator, or bound the distance from the intended joint product input. Marginal calibration and agreement of acceptance rates alone allow the Bell control above. Let \(\delta_{\rm first}\) bound trace distance from the accepted first-arm joint input to \((I+s\beta P_i)/2\otimes\tau\), and let \(\delta_{\rm last}\) bound trace distance from the last-arm joint input to \(I/2\otimes\tau\), both immediately before the same joint channel. Data processing bounds the respective unfiltered Pauli mean errors by \(2\delta_{\rm first}\) and \(2\delta_{\rm last}\). The last arm then applies \(f_s(m)=(m+s\beta)/(1+s\beta m)\), whose derivative on \([-1,1]\) is at most \((1+\beta)/(1-\beta)\). Add
\[
2\delta_{\rm first}+2\frac{1+\beta}{1-\beta}\delta_{\rm last}
\]
to the error radius of the order difference before dividing by \(\beta\). At \(\beta=4/5\) this contribution is \(2\delta_{\rm first}+18\delta_{\rm last}\).

## Ordered quaternion filters on the closed Bloch ball

For two successive spin filters in the fixed Pauli chart, the right filter acts first. An exact noncentral input gives normalized \(Z\) readouts \(3/31\) and \(3/35\) in the two orders. A rank-one boundary input has first trace \(9/20\) and ordered product trace zero. [Premises, calculation, and exact replay](ordered-quaternion-bloch.md)
