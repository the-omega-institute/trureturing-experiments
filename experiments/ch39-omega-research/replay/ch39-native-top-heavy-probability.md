# Minimum heavy-band probability for the original nineteen-site unit top vertex

At positive zeta zero number 2,852,211,511, the original unit onsite vertex needs at least 16.329890065732% charge-one heavy probability, even with the other two legs free. A right state confined to the charge −4 light band rules out the target even with a free left state. If both fermions may mix, their heavy probabilities sum to at least 54.268165140716%. An equal budget must allow at least 27.424823170877% per leg, and 29.137352480757% per leg is sufficient with a single-site Higgs. These bounds follow from the original matrices and Arb enclosures. [Program](ch39-native-top-heavy-probability.py) · [Certificate and witness coordinates](ch39-native-top-heavy-probability.json)

## Inputs and prior work

Use the original $19\times19$ Hermitian magnetic Laplacians $L_q$ with 135 edges and three weakened spokes. Define $P=\mathbf 1_{(-\infty,9)}(L_1)$ and $Q=\mathbf 1_{(-\infty,9)}(L_{-4})$. Both projections have rank three at the named zero. The vertex uses the counting inner product and the original all-left convention
$$
T(u,v,h)=\sum_i u_i v_i h_i,\qquad \|u\|_2=\|v\|_2=\|h\|_2=1.
$$
The published target interval $J=[0.862106278470,0.862106278474]$ encloses the canonical $y_t(1\,\mathrm{TeV})$ for the unique exact crossing of the original five-tower reference flow at the fixed angle. This experiment uses direct tree-level matching in that same scheme and at that scale. The replay verifies the target data against their published digest. It rechecks finite zeta counts at the two outer endpoints and Hardy signs at the two inner endpoints, then evaluates the matrices over the whole inner height interval. [Original model and normalization][native] · [Target and uniqueness][target] · [Finite zero isolation][arith]

The public index records the pure-light overlap ceiling $0.494832$ for the two original light fermions at this zero, and a full-torus pure-light left amplitude ceiling $0.747488$. Earlier flavor leakage calculations concern transporting an entire light space between charges at a different zero, or varying a chord-distance transport or sitewise filter. Here the onsite vertex is fixed, and the variable is the probability of an individual state in its heavy band required by the same absolute top target. [Index][index] · [Prior full-torus result][torus] · [Inter-charge flavor transport][flavor]

## Exact optimum with a free right state and Higgs

For a projection $P$, set $p_i=P_{ii}$ and $t=\|(I-P)u\|^2$. Resolving $e_i$ into its light and heavy components and applying Cauchy–Schwarz gives
$$
 |u_i|\le \sqrt{p_i(1-t)}+\sqrt{(1-p_i)t}.
$$
The unit state attaining equality for $0<p_i<1$ is
$$
 u^{(i)}(t)=\sqrt{1-t}\frac{Pe_i}{\sqrt{p_i}}
             +\sqrt t\frac{(I-P)e_i}{\sqrt{1-p_i}}.
$$
For fixed $u$, maximizing $|T|$ over $v,h$ gives $\|u\|_\infty$ by Cauchy–Schwarz, with equality for $v=h=e_i$ at any maximum site. For a budget $t$, the coordinate cap is the displayed sum up to $t=1-p_i$, and is one thereafter. If $y>\sqrt{p_i}$, the least heavy probability needed for $|u_i|\ge y$ is
$$
 f(y,p_i)=\big[y\sqrt{1-p_i}-\sqrt{1-y^2}\sqrt{p_i}\big]^2 .
$$
Indeed, write $p_i=\cos^2\alpha$ and $t=\sin^2\beta$. The first attaining angle is $\beta=\alpha-\arccos y$. If $p_i\ge y^2$ the minimum is zero. On the positive branch $f$ increases with $y$ and decreases with $p_i$. The exact answer is therefore $f(y,\max_i P_{ii})$ for each $y\in J$, with optimizer $u=u^{(i)}(f(y,p_i))$, $v=h=e_i$ on a maximizing site. Interchanging the two fermions gives the right-leg result.

| Charge | Maximum projector diagonal | Enclosure of the exact minimum over the target interval |
| --- | --- | --- |
| 1 | $[0.34083470319162,0.34083470319163]$ | $[0.16329890065732,0.16329890066317]$ |
| −4 | $[0.33470002050536,0.33470002050537]$ | $[0.16812176326601,0.16812176327192]$ |

Both maxima occur precisely at $(1,29,5),(5,1,29),(29,5,1)$ by cyclic covariance and strict separation from the other sites. The program isolates all 19 eigenvalues of each full matrix. It encloses every projector diagonal and the complex coordinates of both midpoint optimizers. [Certificate](ch39-native-top-heavy-probability.json)

## Joint leakage with charge −4 on the right

A strictly light right state has $\|v\|_\infty\le\sqrt{\max_i Q_{ii}}<0.579$. A strictly light left state has the corresponding bound $<0.584$. Each bound alone excludes the target. If both legs may mix, both individual lower bounds apply concurrently. At equality in the left minimum, the right probability is $1-\max_i Q_{ii}\simeq0.665300$. At equality in the right minimum, the left probability is $1-\max_i P_{ii}\simeq0.659165$. The fermion achieving its individual minimum has only one coordinate of modulus $y>1/\sqrt 2$, and equality in the bound by its supremum norm forces both other legs to be supported there. This gives both exact endpoint tradeoffs.

For a budget $t$ and diagonal $p$, write $A(p,t)$ for the square of the coordinate cap derived above, with $A(p,t)=1$ once $t\ge1-p$. The free Higgs gives $\max_h |T|^2=\sum_i|u_i|^2|v_i|^2$. A match with $y>1/\sqrt 2$ forces each probability distribution to have a unique largest entry above $1/2$, because their dot product cannot exceed either largest entry. If these maxima $a,b$ are at different sites, the dot product is at most $a(1-b)+(1-a)b<1/2$. If the maxima share site $i$, the other sites together contribute at most $(1-a)(1-b)$. Thus budgets $t,s$ must permit a site $i$ satisfying
$$
 A(P_{ii},t), A(Q_{ii},s)>1/2,\qquad
 A(P_{ii},t)A(Q_{ii},s)+(1-A(P_{ii},t))(1-A(Q_{ii},s))\ge y^2.
$$
The expression increases with both arguments above $1/2$, and the maxima of both diagonal lists here share a cyclic orbit. For left budgets of $0.20,0.25,0.30$, the right probability must be at least $0.39883546626339,0.30155067939274,0.25229688638914$, respectively. Under equal budgets the crossing of this necessary condition lies in $[0.27424823170877,0.27424823171605]$ across $J$.

For a lower bound on the sum, the common largest entries must satisfy $(2a-1)(2b-1)\ge2y^2-1$. The arithmetic–geometric mean inequality gives $a+b\ge1+\sqrt{2y^2-1}$. The cap $A(p,t)$ increases with $p$ and is concave in $t$. On its increasing branch it equals $p+(1-2p)t+2\sqrt{p(1-p)}\sqrt{t(1-t)}$, with zero derivative at the join to the constant branch. With $p_*=\max_i P_{ii}\ge\max_i Q_{ii}$, concavity therefore gives
$$
 t+s\ge 2f\left(\sqrt{\frac{1+\sqrt{2y^2-1}}2},p_*\right)\ge0.54268165140716 .
$$

For a constructive common budget, take both projected-site mixtures with equal heavy probability $t$ and use $h=e_i$. The squared output is $A(P_{ii},t)A(Q_{ii},t)$. This product increases continuously from below to above $y^2$ on $[0.20,0.40]$. Its root over $J$ lies in $[0.29137352480174,0.29137352480757]$. This also realizes the stated top singular value in a three-by-three matching matrix. Extend each mixed state by two original light directions perpendicular to its projected-site light direction. They vanish at $i$, so the matrix with $h=e_i$ has exactly one nonzero singular value. The exact joint optimum between the necessary and sufficient budgets remains open. [Tradeoffs and site witness](ch39-native-top-heavy-probability.json)

## Whole phase torus

The same target $J$ gives a lower bound at every pair of phases and every common spoke deficit in $[0,3\times10^{-8}]$. This includes the deficit at every positive height in the original rule. The $J$ comparison across backgrounds holds the named target fixed. Each other background's gauge flow determines its own target.

The cyclic rotation splits each charge matrix into orthogonal character blocks of sizes $7,6,6$. The pinned graph replay checks covariance including clock orientation and spoke weakening using integer edge data. With zero deficit at the centers, use $64^2$ closed cells for each charge. These cells are in the effective phase variables $z_{724}^q,z_{804}^q$, which independently cover the two circles for each nonzero charge. The unpowered phases in the two physical charge matrices can remain shared. Uniform bounds for both effective tori apply concurrently to any such shared pair.

For each clock chord the changed off-diagonal part is $Bz+B^*\bar z$. The six sources and three disjoint targets give $B^*B=2I$ on the target space, since each source touches exactly one target and the links have unit magnitude. Hence the change from a cell center has operator norm $\sqrt2|\Delta z|$. With two clocks and three rank-one spoke changes of norm at most $2\delta$ each, the total norm change is bounded by $e=4\sqrt2\sin(\pi/128)+6(3\times10^{-8})\le0.13882633285760$. Weyl's inequality, applied in each character block, puts exactly one light eigenvalue below 9 and all other eigenvalues above 9 in every cell.

For a block with center's lowest eigenvalue $\lambda_1$ and next eigenvalue $\lambda_2$, project the perturbed eigenvector equation onto the center's complement of the lowest line. Its heavy component relative to the center has norm at most $e/(\lambda_2-\lambda_1-e)$. For rank-one lines this is also a bound on the norm of the difference of the two orthogonal projectors. Taking the largest of the three bounds gives $d$ for the full projection. A unit light vector at a perturbed point thus has center-heavy probability at most $d^2$. If $p$ is the largest center projector diagonal, the coordinate result above bounds all its perturbed site probabilities by $A(p,d^2)$. The Arb replay bounds this number cell by cell and uses the one-leg formula again for the resulting torus ceilings.

| Charge | Uniform upper bound on the largest diagonal | Uniform lower bound on necessary heavy probability | Uniform lower bound on the gap |
| --- | --- | --- | --- |
| 1 | $0.42538788697391$ | $0.10433370745847$ | $1.74792142526179$ |
| −4 | $0.43105906284860$ | $0.10085618553101$ | $1.46996452241848$ |

Using the larger diagonal bound in the concavity argument gives a uniform joint sum lower bound of $0.38639125417409$. These are certified outer bounds on the torus. A sharp torus minimum is undetermined. [Original torus method][torus] · [Both-charge interval cover](ch39-native-top-heavy-probability.json)

## Spectral cost and matching scope

Since $L_q$ preserves its light and heavy spaces, the Rayleigh expectation of a mixed state exceeds that of its own normalized light component by
$$
 t(\langle L_q\rangle_{\rm heavy}-\langle L_q\rangle_{\rm light})
 \ge t(\lambda_4(L_q)-\lambda_3(L_q)).
$$
The original gaps at the named zero are $3.1275068878775\ldots$ and $2.2362232836759\ldots$. The matching state costs at least $0.51071843658862$ on the left and $0.37595780150810$ on the right relative to its own normalized light component. For a wholly heavy state the respective comparison holds against any light state. The two costs sum to at least $1.21355734450038$ by the joint probability bound and the smaller gap. For the two individual minimizers at the target midpoint the mixed leg costs about $0.8033771763474$ and $0.7896727731901$, respectively. These are dimensionless expectations of the original quadratic matrices. A physical energy, mass or gauge threshold requires that operator's normalization from the action.

The published pure-light ceiling $0.494832$ requires a canonical interaction multiplier strictly above $1.74222014$. With the coefficient fixed to one, the mixed-state witnesses change the original pure-light eigenvectors. The comparison connects questions 1 and 3 at the chosen zero by using the named gauge input to constrain the flavor vertex. The common action still needs to select the fermion states and Higgs, give the absolute matching and running, and account for the generation, proton and gravity results. [Original overlap and multiplier bounds][native]

## Replay

Use Python 3.12 and python-flint 0.9.0 with assertions enabled. Place the program and its four pinned inputs next to the certificate. The program checks their SHA-256 digests against the fixed public commit. Divide integer interval endpoints by $10^{14}$. By-charge rows are ordered $1,-4$.

~~~sh
python3 -B ch39-native-top-heavy-probability.py > recomputed.json
cmp ch39-native-top-heavy-probability.json recomputed.json
python3 -B ch39-native-top-heavy-probability.py --cross-check-named
~~~

The cross-check uses both Arb eigenpair enclosure algorithms at the named zero and verifies overlapping tight intervals for the extrema, both gaps and the principal leakage thresholds. [Pinned replay inputs][inputs]

[native]: https://github.com/the-omega-institute/trureturing-experiments/blob/48c626c1936aeedaf0fb8e5e67ac56f4d18789ed/experiments/ch39-omega-research/replay/ch39-native-local-top-overlap.md
[target]: https://github.com/the-omega-institute/trureturing-experiments/blob/6f369c4b7e68b31aaf869d79a7b2bd7db7a8f9f8/experiments/ch39-omega-research/replay/ch39-prime-two-top-uniqueness.md
[arith]: https://github.com/the-omega-institute/trureturing-experiments/blob/6f369c4b7e68b31aaf869d79a7b2bd7db7a8f9f8/experiments/ch39-omega-research/replay/ch39-outer-actual-zero-exact-gauge.md
[torus]: https://github.com/the-omega-institute/trureturing-experiments/blob/48c626c1936aeedaf0fb8e5e67ac56f4d18789ed/experiments/ch39-omega-research/replay/ch39-uniform-local-top-vertex.md
[flavor]: https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-joint-zero-light-subspaces.py
[index]: https://github.com/the-omega-institute/trureturing-experiments/blob/48c626c1936aeedaf0fb8e5e67ac56f4d18789ed/experiments/ch39-omega-research/README.md
[inputs]: https://github.com/the-omega-institute/trureturing-experiments/tree/48c626c1936aeedaf0fb8e5e67ac56f4d18789ed/experiments/ch39-omega-research/replay
