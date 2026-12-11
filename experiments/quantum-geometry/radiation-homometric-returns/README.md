# Noncongruent compact pulses with identical integrated stress histories

Use the spatially flat radiation metric \(g_0=(At)^2(-dt^2+dx^2)\), a real massless minimally coupled scalar, and a fixed spatially translation-invariant incoming Hadamard state. This includes the exact mixed and pure radiation states. There are two smooth positive conformal factors equal to \(At\) outside a compact spacetime region, inequivalent under rigid spatial isometries, whose late all-space integrated stress differences from the background agree at every late time. The construction also gives equality of any spatially integrated quadratic Wick observable formed by the same local prescription and a spatially homogeneous differential operator on the common late geometry.

The return result about a comparison with \(g_0\) is consistent with this degeneracy. Here both metric pulses are nonzero. [Compact-return rigidity](https://github.com/the-omega-institute/trureturing-experiments/pull/3388)

## Finite propagation during the pulse

Let \(u_*(t,x)\) be a nonzero smooth compact pulse with support the closure of \((a_1,b)\times B_R(0)\). It can be chosen as a positive product bump, with \(a_1>\eta_0\) for the exact radiation states. For a finite set \(S\subset\mathbb R^3\) put
\[
 a_S(t,x)=At\left(1+\sum_{s\in S}u_*(t,x-s)\right).
\]
Choose the locations so that the minimum separation exceeds \(2R+b-a_1\). Their spatial supports are disjoint, and each interaction cylinder is out of the causal future of all the others throughout the interaction. Multiplication by a positive conformal factor preserves the Minkowski characteristic cone. For the rescaled field \(\chi=a_S\phi\), the potential is \(Q_S=(\partial_t^2-\Delta)a_S/a_S=\sum_{s\in S}Q_s\), where \(Q_s\) is the translate of the single pulse's potential. Disjoint support makes this equality exact, including the nonlinear denominator.

Let \(\chi_0\) be the unperturbed field evolved from the same incoming data, and let \(\chi_s=\chi_0+\delta_s\) be its exact evolution through the single translated pulse. The retarded support of \(\delta_s\) lies in the causal future of \(\operatorname{supp}Q_s\). For distinct \(s,s'\) this support misses \(\operatorname{supp}Q_{s'}\). Therefore
\[
 (\partial_t^2-\Delta)\left(\chi_0+\sum_{s\in S}\delta_s\right)
 =\sum_{s\in S}Q_s(\chi_0+\delta_s)
 =Q_S\left(\chi_0+\sum_{s\in S}\delta_s\right).
\]
The incoming data are the same. Cauchy uniqueness proves the exact equality \(\chi_S=\chi_0+\sum_s\delta_s\) for arbitrary finite pulse amplitude, even after the emitted disturbances overlap. This identity holds for the linear solution operators and so can be applied to the incoming field distributions.

## The displacement multiset in the stress

Subtract the free two-point function from the two-point function of \(\chi_S\). The expansion above is exact:
\[
 \sum_{s\in S}\langle\chi_0\otimes\delta_s+\delta_s\otimes\chi_0\rangle
 +\sum_{s,s'\in S}\langle\delta_s\otimes\delta_{s'}\rangle .
\]
A common translation of the observation coordinates and the center locations leaves the incoming covariance invariant. The single-center terms consequently give the same spatial integral for every center. The spatial integral of a two-center term depends only on the ordered displacement \(s'-s\), since translating both observation slots by \(-s\) reduces the centers to \(0,s'-s\).

This calculation can be made before taking a coincident-point restriction. On the common late region, point-split the required homogeneous quadratic differential expression and pair it against a smooth approximate delta in relative coordinates. Use a spatial cutoff in the common coordinate that equals one on the joint causal footprint of the finitely many centers, a neighborhood of the chosen observation time, and the support needed by the relative-coordinate test. Every difference term has a disturbance leg, so it vanishes outside that cutoff on the support of the test. In a translated term the cutoff can therefore be shifted without affecting the value. Time evaluation can likewise be approached through smooth approximate delta tests of the common time. Equality for every such test proves equality after the coincidence and time limits. In these limits the subtracted two-point function for each metric is smooth on the common late region, by the Hadamard condition. The same local curvature and subtraction terms cancel in each comparison. This argument does not need to take a separate diagonal restriction of a single unsummed covariance term.

At each fixed late time the integrated reading thus depends on \(S\) only through \(|S|\) and the multiset \(\{s'-s:(s,s')\in S^2\}\), with multiplicities and zero displacements included. In particular this holds for the comoving energy and the stress trace, with any common time scalings.

## Two sets of six centers

Place the centers on one spatial axis with coordinates
\[
 S_1=\{0,1,4,10,12,17\},\qquad
 S_2=\{0,1,8,11,13,17\}.
\]
These are Bloom's homometric sets. Their positive differences are each exactly \(1,2,\ldots,13,16,17\), each once. Negative differences come by reversing the order and each multiset has six zeros. The sets are unequal and reflection of \(S_1\) about \(17/2\) yields \(\{0,5,7,13,16,17\}\), different from \(S_2\). A Euclidean isometry mapping one set of centers to the other must restrict to a translation or a reflection on their common axis. Fixing the endpoints then excludes both possibilities. The pulse supports can be disjoint equal balls on each interior time slice, so a spatial isometry of the two pulse configurations would have to map their centers. [Bloom’s example, DOI 10.1016/0097-3165(77)90013-9](https://doi.org/10.1016/0097-3165%2877%2990013-9)

Choose \(2R+b-a_1<1\). The two configurations now have identical integrated histories by the covariance formula. Their local fields can be distinguished by the metric pulse supports, and their support configurations remain different after any rigid spatial isometry. The construction establishes a failure of pulse reconstruction from all late integrated stress data, even after accounting for spatial translations and rotations.

## Replay

The standard-library companion checks the ordered displacement counts, the absence of a one-dimensional rigid congruence, and the full quadratic reading for a fixture with a non-even ordered pair kernel. The analytic argument above proves exact superposition and the integrated covariance structure for the field.

    python3 ch39-radiation-homometric-returns.py
