# Fixed local instruments and causal matching on the marked folded cut

## Model and record assumptions

Use the marked one-clock complex cut \(H=(\mathbb C^2)_A\otimes(\mathbb C^2)_B\otimes(\mathbb C^2)_S\), with sites \(0,32,16\). Let \(P\) project onto the totally symmetric three-qubit sector and \(Q=I-P\). The one-site intersections are \(L_A\cap\{P\}'=L_B\cap\{P\}'=\mathbb C I\) for the full one-site actions. The two-site commutant is
\[
(M_4\otimes I_S)\cap\{P\}'=\operatorname{span}_{\mathbb C}\{I_{AB},\mathrm{Swap}_{AB}\}\otimes I_S.
\]
Write an invariant effect on \(AB\) as \(T=a\Pi_t+b\Pi_s\), for the triplet and singlet projectors. The physical effect on \(H\) is \(T\otimes I_S\). Probabilities concern the unnormalized Born effect on every input, including arbitrary spectator preparations. A single fixed-spectator compression of an arbitrary cut effect is a different hypothesis.

Regard \(P\) as a two-by-two block matrix in the spectator computational basis. In the joint triplet–singlet basis \((|00\rangle,(|01\rangle+|10\rangle)/\sqrt2,|11\rangle,(|01\rangle-|10\rangle)/\sqrt2)\), its \(00\) block is \(\operatorname{diag}(1,2/3,1/3,0)\). Any \(AB\) operator commuting with all blocks is diagonal in this basis. The \(01\) block connects the first and second triplet coordinates and the second and third. The three triplet entries must coincide. Conversely, equal triplet entries with a free singlet entry commute with all blocks. A one-site operator in this span has scalar partial trace over the other site and is scalar.

A fixed product apparatus means one finite POVM \((A_i)\) on the marked \(A\) site and one finite POVM \((B_j)\) on the marked \(B\) site on every trial. Any local prefix filters, private randomness, or local ancillas in a fixed product state can be absorbed into these effects by including failure outcomes. There is no preshared trial-dependent selector correlating the local instruments, no shared measurement ancilla, and no communication between them before both records are generated. The input may be entangled. A later causal matcher receives the two labels and accepts with predetermined probability \(w_{ij}\in[0,1]\). It implements
\[
T=\sum_{ij} w_{ij} A_i\otimes B_j .
\]
This assumes that the site actions and the required controls are physically supported in the folded cells and use calibrated Bloch frames. The model determines the operation conditional on those controls. [Pinned Chapter 39 source](https://github.com/the-omega-institute/trureturing-books/blob/f820c745ff39c33499cfee74f1846776c7382d66/books/quantum-geometry/en/ch39-s43-world-operator-complementarity-and-quantum-gravity-closure.md#L887)

## Native restrictions and fixed readout obstructions

If the local resolved record effects are native, the one-site intersection makes each one scalar. Their tensor products and every later matched effect are scalar. With purely classical scalar records the entire scalar interval is attainable by coins. The same conclusion holds if each shared classical branch has native local effects. If both local effects are positive and their nonzero product is native, the partial traces of any invariant effect are scalar, so each effect is scalar even without a separate assumption on the factors.

If the accepted branch is a quantum operation on the same cut with product Kraus operators \(K_\alpha=(A_\alpha\otimes B_\alpha)\otimes I_S\) and preserves both sector subspaces, every Kraus operator preserves both. For instance, for \(\psi\in P H\) the probability transferred to \(Q\) is \(\sum_\alpha\|QK_\alpha\psi\|^2\), and an analogous test applies to inputs in \(QH\). Hence each \(K_\alpha\) commutes with \(P\). A product in \(\operatorname{span}\{I,\mathrm{Swap}\}\) is scalar, since the three nonidentity Pauli diagonals of its operator-Schmidt coefficient matrix are all nonzero whenever the swap coefficient is nonzero. The accepted operation is therefore \(\rho\mapsto h\rho\) for some \(0\le h\le1\). The Kraus statement assumes the same output cut and a Kraus decomposition supported on the marked sites, with the spectator untouched.

For the obstruction with sector-mixing fine controls, write \(A_i=p_i(I+u_i\cdot\sigma)\), \(B_j=q_j(I+v_j\cdot\sigma)\), \(p_i,q_j\ge0\), \(|u_i|,|v_j|\le1\), and \(\sum_i p_i=\sum_j q_j=1\). The invariant target is
\[
T=c I+d(X\otimes X+Y\otimes Y+Z\otimes Z),
\qquad c=(3a+b)/4,\quad d=(a-b)/4.
\]
For any fixed pair of finite POVMs, the exact matching criterion is \(0\le w_{ij}\le1\) with the following linear equalities.
\[
\sum_{ij} w_{ij}p_iq_j=c,\quad
\sum_{ij} w_{ij}p_iq_j u_i=\sum_{ij} w_{ij}p_iq_j v_j=0,\quad
\sum_{ij} w_{ij}p_iq_j u_i v_j^{\mathsf T}=dI_3 .
\]
Thus a non-scalar event needs the three-dimensional Bloch span of the participating effects on each wing. For a full normalized POVM, \(\sum p_i u_i=0\), so at least four nonzero outcomes per wing are necessary. A fixed binary or ternary POVM on either wing gives only scalar invariant effects. A one-success-flag local prefilter followed by a binary readout has at most three resolved effects on that wing, including failure. If failure is excluded from the match, the two surviving effects alone have span at most two even when further rejected labels are available. For the specified sharp settings \(-X,-Y\) and \((3X\pm4Y)/5\), the same no-go holds when pooling any setting pairs with input-independent weights and fixed classical matching because the unmodified readouts all lie in the \(XY\) plane. For a single binary pair of distinct sharp outcomes on each wing, a scalar effect requires a constant acceptance table, since its four record effects form orthogonal nonzero projections.

The separability bound \(b\le3a\) follows from \(\operatorname{tr}(\mathrm{Swap}\,A_i\otimes B_j)=\operatorname{tr}(A_i B_j)=2p_iq_j(1+u_i\cdot v_j)\ge0\). The complementary event independently satisfies \(1-b\le3(1-a)\). These inequalities and the order interval are necessary for any fixed product apparatus. The separable effect model attains its boundary using a shared trial-by-trial axis selector with ideal controls.

## Sharp boundary capacities of fixed product apparatuses

On \(b=3a\), the swap trace vanishes. Every accepted product term with positive mass has \(u_i=-v_j\) and both vectors unit. Group the positive terms by \(A\) direction \(n_k\). Let \(x_k\) be the total accepted mass in that group and let \(p_k,q_k\) be the local masses of the pure directions \(n_k,-n_k\) on the two wings. Thus \(x_k\le p_k q_k\), \(\sum p_k,\sum q_k\le1\), and \(c=\sum x_k\). Invariance forces
\[
\sum_k x_k n_k=0,\qquad
\sum_k x_k n_k n_k^{\mathsf T} = (c/3) I_3 .
\]
The first identity comes from the absent local Bloch term. The second uses the isotropic correlation and its trace \(-c\).

For fixed \(k\), expand the square in \(\sum_j x_j(1+3 n_k\cdot n_j)^2=4c\) using the two moments. The \(j=k\) term is \(16x_k\), and all terms are nonnegative. Hence \(4x_k\le c\). If \(c>0\), \(\sqrt{x_k}\ge 2x_k/\sqrt c\), while Cauchy–Schwarz gives
\[
2\sqrt c\le\sum_k\sqrt{x_k}\le\sum_k\sqrt{p_kq_k}\le1.
\]
The zero event is immediate. Thus \(c\le1/4\) and \(b\le1/2\) on \(b=3a\). The same argument on \(b=0\) uses vanishing singlet trace and positive terms with \(u_i=v_j\) unit. It gives \(a\le1/3\). Applying both results to \(I-T\) gives \(b\ge1/2\) on \(1-b=3(1-a)\) and \(a\ge2/3\) on \(b=1\).

At nonzero saturation of the capacity bound, equality forces exactly four nonzero directions, each with \(x_k=1/16\) and \(p_k=q_k=1/4\). The matched weights on each compatible label block are then one on its positive-mass pairs. The augmented vectors \((1,\sqrt3 n_k)\) have squared norm four and are pairwise orthogonal by the square-sum identity. Therefore the four directions form a regular tetrahedron. The uniqueness here is for grouped pure directions, allowing split labels.

## A single fixed gadget on each wing

Take \(n_k=(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)\) divided by \(\sqrt3\) in the marked frame. Install the four-outcome POVMs
\[
A_i=(I+n_i\cdot\sigma)/4,\qquad B_j=(I-n_j\cdot\sigma)/4 .
\]
Each wing may use a four-level local pointer initially in a fixed ready state and the fixed isometry \(\psi\mapsto\sum_i |i\rangle\otimes\sqrt{A_i}\psi\) or its \(B\) version. It is an isometry by POVM normalization and extends to a unitary on the system and pointer. Measure the local pointer in the fixed label basis. This is a finite local implementation under the specified support and control hypothesis. It uses fixed instruments and no randomly chosen external setting.

Accept equal labels. The tetrahedron has zero mean and \(\sum_i n_i n_i^{\mathsf T}=(4/3)I_3\). Its matched effect is
\[
D=\tfrac14 I-\tfrac1{12}\sum_{\ell=1}^3\sigma_\ell\otimes\sigma_\ell
=\tfrac16\Pi_t+\tfrac12\Pi_s.
\]
Its complement has weights \((5/6,1/2)\). On any two-qubit input \(\rho\), the match probability is \((1/6)\operatorname{tr}(\rho\Pi_t)+(1/2)\operatorname{tr}(\rho\Pi_s)\). Taking the same tetrahedron on both wings instead gives the exact \(b=0\) optimum \((a,b)=(1/3,0)\). In that case the complement has weights \((2/3,1)\).

For the fixed antipodal pair, accepting equal labels with probability \(r\) and unequal labels with probability \(s\) gives the entire invariant postprocessing region of those two instruments,
\[
(a,b)=((r+5s)/6,(r+s)/2),\qquad 0\le r,s\le1.
\]
Indeed for any matching table, let \(r\) be the mean of its four diagonal entries and \(s\) the mean of its twelve off-diagonal entries. The trace and the trace of the correlation matrix give \(c=(r+3s)/4\) and \(d=(s-r)/12\) if its event is invariant. Conversely \(rD+s(I-D)\) realizes those coefficients. The product effects \(A_i\otimes B_j\) are linearly independent because the centered tetrahedral POVMs individually span the four-dimensional Hermitian spaces. This also forces the invariant rule to be constant on each of the diagonal and off-diagonal label classes.

The four fine matched outcomes mix sectors. For a direct witness, rotate a matched antipodal pair collectively to \(Z\) and use its Lüders Kraus operator \(K=\tfrac12 |01\rangle\langle01|\otimes I_S\) on the symmetric \(W=(|001\rangle+|010\rangle+|100\rangle)/\sqrt3\). Its unnormalized \(Q\)-output probability is \(1/18\). The coarse readout effect commutes with \(P\), and the Lüders realization transfers population between sectors. A general sector-preserving postselected product-Kraus implementation was ruled out above.

## Causal interpretation and correction

The two speed-one wing diamonds at \(x=0\) and \(x=32\) have tip times \([2,11]\) and \([24,33]\) and opposite null gaps \(1,45\). The chart allows sending both local pointer records to \((x,t)=(16,50)\). The latest arrivals there from the upper tips are at times \(27,49\). The pre-setting flag at \(x=16\) is sealed at \([-19,-18]\), in the past of both operations. The equality decision uses the later records and is unavailable for that flag. If an upstream preparation flag exists, this result can concern the trials already selected by it, with the two conditional local instruments held fixed. The result gives no rate for preparing a Bell pair and assumes the supplied input when calculating the effect.

The separable effect model with shared classical choice permits the endpoint \((1/3,1)\) uses a shared axis selector and violates the new \(b\le1/2\) endpoint bound when that selector is removed. The tetrahedral matched statistic requires replacing the marked sharp readouts as the detector for that statistic and supplies no positive exact pre-setting acceptance for the four marked Bell calibrations. Physical localization of the pointer controls remains an explicit hypothesis. The book evidence is pinned source context, with book verification reserved for hosted checks.

## Exact replay

Run from the experiment repository with Python 3.

    python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-fixed-product-readout.py

The replay checks the effect matrices, the nonzero sector transfer, the marked chart schedule and the finite matching tables with exact rational arithmetic. [Replay source](ch39-folded-fixed-product-readout.py)
