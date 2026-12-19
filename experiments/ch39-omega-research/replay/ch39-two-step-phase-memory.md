# Two-step phase laws with inherited lifts

The Chapter 39 product preparation MODEL transports each representative through the first step, then applies the second phase to that inherited lift. Two standalone phase-averaged channels leave the joint law of the two steps undetermined. This experiment gives an exact criterion for the fixed-law endpoint and two rational controls. [Single-step phase descent](ch39-joint-phase-descent.md) · [Chapter 39 composition question](https://github.com/the-omega-institute/trureturing-books/issues/8449)

Run the controls from the experiment repository root.

    python3 -IBS experiments/ch39-omega-research/replay/ch39-two-step-phase-memory.py

## Fixed phase laws

At site $j$, use the pole $i$ and the two-sided transport $T_{tj}(q)=L_{tj}qR_{tj}^{-1}$ at step $t$. Sample $u_j,v_j$ in the right $i$-circle and multiply $T_{1j}(q_ju_j)$ on the right by $v_j$. For each nonempty subset $S$ of sites put

$$
 W_S=\mathbb E\bigotimes_{j\in S}\operatorname{Ad}_{u_jR_{1j}^{-1}v_jR_{2j}^{-1}}(i).
$$

The observed Pauli tensor is $W_S$ rotated at each factor by $\operatorname{Ad}_{L_{2j}L_{1j}q_j}$. The coordinates of the phase law stay fixed under changes of representatives. Replacing $q_k$ by $q_ki$ fixes the axial coordinate and reverses the transverse plane. Descent is therefore equivalent to $W_S$ belonging to the tensor product of the axial lines for every $S$. The resulting tensors are invariant under every initial phase change. All Pauli tensors, including the correlations with identities at unused sites, determine the endpoint state.

Suppose the standalone joint law of the second phase passes the one-step descent test. Contract $W_S$ with $i$ at every site. The first sampled phase drops out because $u_j$ fixes $i$. The second marginal gives axial coefficient $\prod_{j\in S}c_{1j}c_{2j}$ where $c_{tj}=\langle i,\operatorname{Ad}_{R_{tj}^{-1}}(i)\rangle$. Whenever the endpoint descends, those coefficients reproduce independent resets. If both standalone rules descend and their typed local maps are completely positive and trace preserving, they compose as CPTP maps. This conclusion describes the endpoint averaged over the joint law. A reset assertion for every first-step history requires conditional assumptions.

Both single-step marginals in the first replay control are balanced. A fixed shared binary law gives total variation $168/625$ between the endpoint readouts obtained from two representatives of one input ray.

## A law coupled to the initial lift

In the second control both phase marginals remain fixed while their correlation depends on the initial lift. Write $r=q i q^{-1}$. The transports have axial cosine $7/25$. For the desired tangent correction $f(r)=(i-\langle i,r\rangle r)/16$, write $q^{-1}f(r)q=yj+zk$. In the two equally weighted phase blocks the conditional sign correlations are

$$
 \alpha_0=-\frac{625}{84}\left(y-\frac{7z}{24}\right),
 \qquad
 \alpha_1=-\frac{625}{84}\frac{25z}{24}.
$$

Take the two signs with probabilities $(1+\sigma\tau\alpha_b)/4$ in block $b$. The bounds $|y|,|z|\le1/16$ give $|\alpha_b|<1$ and positive weights. Averaging the two rotated transverse directions gives endpoint Bloch vector $(7/25)^2r+f(r)$, which depends only on the ray. The replay checks the quaternion rotations and the fixed marginals with rational arithmetic.

The equiprobable antipodal ensembles along $i$ and $j$ have the same input density $I_2/2$. Their averaged midpoint states are also equal. Their final $+i$ probabilities are $1/2$ and $17/32$, a total variation of $1/32$. An affine map of the averaged midpoint density would preserve their equality. Thus the given phase law rules out a reduced-state affine description of the endpoint.

The calculation assumes factor-labeled product preparations, a transport rule, a specified phase law and calibrated product readouts. Physical preparation, entangled-input operation of the adaptive rule and independently operable spacelike readouts remain open.
