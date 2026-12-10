# Exact prescribed bulk and radiation fractions on infinite-dimensional codes

The coupled radiation evolution has weakly null bulk-retained states and weakly null bulk-escaping states at the same ordered pair. Exact norm balance then permits, for every prescribed fraction \(0<q<1\), a closed infinite-dimensional code on which every vector deposits exactly fraction \(q\) of its squared norm in the bulk and fraction \(1-q\) in the coherent time-resolved outgoing record. Both normalized receiving maps are isometries. The conditional recovery probabilities are sharp and their sum is one.

## Complementary outputs and extreme inputs

Fix a strictly postcritical source and later target in the fixed mixed-orbit interval of the actual two-standing-mode truncated radiation generator. Let \(V:H\to H\) denote its forward bulk contraction, and \(O:H\to K\) the outgoing physical record, with the time-resolved Hilbert coordinates of the preceding exact trace result. We use the identity
\[
 B=V^*V,\qquad O^*O=1-B,\qquad 0\le B\le1.
\]
The mixed-orbit retained sequence is weakly null and normalized with \(\langle x_j,Bx_j\rangle\to1\). The strict-source escaping sequence is orthonormal with \(\langle y_j,By_j\rangle\to0\). The actual forward trace balance establishes the operator identity by polarization. [Mixed-orbit retained sequence](https://github.com/the-omega-institute/trureturing-experiments/blob/c38dbbe828e81813aae4d1367f0684f153d716e3/experiments/quantum-geometry/radiation-first-plane-trapping/README.md) · [Strict-source escaping sequence](https://github.com/the-omega-institute/trureturing-experiments/blob/ed0a1402f63d93c801d23fecd1b963fd2564fdb6/experiments/quantum-geometry/radiation-strict-outgoing-packets/README.md) · [Actual forward trace balance](https://github.com/the-omega-institute/trureturing-experiments/blob/61ad7893830954b3711822307831d559ea0ae9bc/experiments/quantum-geometry/radiation-coupled-all-target-closure/README.md)

These abstract hypotheses suffice. If the two sequences belong to one preserved parity sector, the construction can be conducted entirely in that sector by taking the restriction of \(B\). All assertions concern the same fixed time pair.

## Construct an exact scalar compression

For any finite-dimensional subspace \(F\subset H\), the orthogonal projections \(P_Fx_j\) and \(P_Fy_j\) tend to zero in norm by weak convergence. The unit vectors obtained by projecting onto \(F^\perp\) and renormalizing differ from the original vectors by a quantity tending to zero. Their expectations of the bounded operator \(B\) therefore tend to the respective extreme values. Thus outside any finite-dimensional subspace there exist unit vectors with expectation greater than \(q\), and unit vectors with expectation less than \(q\).

Build one orthonormal sequence of alternating pairs \(a_j,b_j\) recursively. In selecting each vector require orthogonality to the finite span of all previously selected vectors and their images under \(B\). Select \(a_j\) from the high-expectation family and \(b_j\) from the low-expectation family. This is possible by the preceding argument. Write
\[
 \alpha_j=\langle a_j,Ba_j\rangle>q,\qquad
 \beta_j=\langle b_j,Bb_j\rangle<q .
\]
Self-adjointness gives zero \(B\)-matrix elements between any two distinct vectors of this joint orthonormal family. Define
\[
 \theta_j=\frac{q-\beta_j}{\alpha_j-\beta_j},\qquad
 z_j=\sqrt{\theta_j}\,a_j+\sqrt{1-\theta_j}\,b_j .
\]
The strict expectation inequalities give \(0<\theta_j<1\). Orthogonality of the family gives \(\langle z_j,z_k\rangle=\delta_{jk}\), and the vanishing off-diagonal \(B\)-matrix elements give
\[
 \langle z_j,Bz_k\rangle=q\delta_{jk}.
\]
Define the isometry \(E:\ell^2(\mathbb N)\to H\) on its basis by \(Ee_j=z_j\). Its image \(C\) is closed and infinite-dimensional. The diagonal identities extend by continuity from finite sums and give
\[
 \boxed{E^*V^*VE=q\,1,\qquad E^*O^*OE=(1-q)\,1 .}
\]
This scalar compression applies even when \(B\) has no eigenvalue equal to \(q\). The proof uses finite-dimensional projection and weak convergence.

The operator-theoretic antecedent is the infinite-rank numerical range. Li, Poon and Sze identify its relative interior in Theorem 5.2 of their 2008 paper. The paired-vector proof here specializes that result to the positive bulk Gram operator, while the actual radiation results establish its essential endpoints and the physical complementary record identity. [Higher rank numerical ranges and low rank perturbations of quantum channels](https://arxiv.org/html/0710.2898v2#S5.Thmtheorem2) · [DOI](https://doi.org/10.1016/j.jmaa.2008.08.016)

## Conditional recovery and erasure channels

The normalized maps
\[
 J_b=q^{-1/2}VE,\qquad J_o=(1-q)^{-1/2}OE
\]
are isometries from the logical space into the respective receiving Hilbert spaces. Their adjoints are contractions and satisfy \(J_b^*VE=\sqrt q\,1\) and \(J_o^*OE=\sqrt{1-q}\,1\). Thus the bulk and outgoing record have constant, state-independent arrival weights, and either can be decoded exactly conditional on arrival.

The coherent split model admits the vacuum-flag output embedding
\[
 H\oplus K \longrightarrow
  (H\oplus\mathbb C|0_b\rangle)\otimes(K\oplus\mathbb C|0_o\rangle),
 \qquad
 (v,o)\longmapsto v\otimes|0_o\rangle+|0_b\rangle\otimes o.
\]
The vacuum vectors are orthogonal to their indicated receiving spaces. This is an isometry. On a logical vector \(f\) the composed isometry is exactly
\[
 \sqrt q\, J_bf\otimes|0_o\rangle
       +\sqrt{1-q}\,|0_b\rangle\otimes J_of .
\]
Taking either reduced density operator and applying the inverse on the received block gives the usual erasure channel on the logical space. For example the bulk decoded channel is
\[
 \rho\longmapsto q\rho\oplus(1-q)\operatorname{Tr}(\rho)
            |0_b\rangle\langle0_b|,
\]
and the outgoing decoded channel has the complementary weights. These formulas hold for trace-class inputs and after tensoring with an arbitrary reference, where the erasure term carries the original reference marginal. The two receivers cannot be in their nonvacuum sectors together. A measurement of which receiving sector is occupied followed by its coherent decoder recovers the input exactly with total probability one. The two probabilities are optimal separately among heralded operations succeeding on the corresponding received record, since each success probability is bounded by that sector's arrival probability.

The construction concerns coherent bulk and radiation amplitudes in the actual truncation, with the displayed vacuum-flag embedding specifying the two-output quantum channel. Physical implementation requires coherent access to the record. The norm fraction is a probability determined by the Hilbert norm balance.

## Replay

The companion script uses a dense finite Hermitian positive contraction with high and low spectral bands, conjugated by a complex unitary. It constructs pairs by projection away from the previous vectors and their \(B\)-images, then verifies the scalar-compression formulas to floating-point accuracy at three prescribed fractions. It checks the normalized receiving maps, both conditional recovery identities, orthogonal vacuum flags, and logical-reference marginal entanglement of the erasure branches. The infinite-dimensional existence follows from the written projection argument.
