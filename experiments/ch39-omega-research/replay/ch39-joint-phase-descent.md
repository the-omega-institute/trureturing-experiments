# Joint descent with correlated phase averaging

In the Chapter 39 product preparation MODEL, phase averaging on each cell can leave a joint observable that depends on an input ray's representative. One product input and finitely many transverse Pauli correlations determine whether this happens for a fixed phase law. The experiment uses the single-cell quaternion holonomy rule and the oriented complex factors of §39.3. [Single-cell holonomy and channel](ch39-hopf-holonomy-channel.md) · [Chapter 39 composition question](https://github.com/the-omega-institute/trureturing-books/issues/8449)

Run the rational controls from the experiment repository root.

    python3 -IBS experiments/ch39-omega-research/replay/ch39-joint-phase-descent.py

## The quotient test

At cell $j$, let $a_j$ and $b_j$ be the oriented input and output poles, and write the two-sided rotor as $q\mapsto L_jqR_j^{-1}$. Put $c_j=\langle a_j,R_j^{-1}b_j R_j\rangle$ and $s_j=\sqrt{1-c_j^2}$. At a representative $q_j$, choose the longitudinal unit vector $n_j=L_jq_ja_jq_j^{-1}L_j^{-1}$. Transport the unit transverse part of $R_j^{-1}b_j R_j$ and its $a_j$ quarter-turn to get orthogonal axes $x_j,y_j$. For an averaged cell the output Bloch vector has the form

$$
 c_jn_j+s_j\bigl(x_j\Re z_j+y_j\Im z_j\bigr),
 \qquad z_j=\exp(2it_j).
$$

The phase coordinates $t_j$ have a law fixed across product inputs and independently chosen representatives. The cells' phases may be correlated. The model averages the tensor product of its pure output projectors for each phase tuple. A cell is active in the test when it is averaged and $s_j>0$.

At one fixed product ray, use the identity or one of the two transverse Pauli observables at each active cell. For the sites in a nonempty subset $S$, the expectation is the product of their $s_j$ times a product moment of real and imaginary parts of the $z_j$. Shifting one representative by right multiplication by $a_k$ reverses both transverse components at site $k$ while keeping the input ray and all analyzer axes fixed. If the product preparation descends to rays, all these transverse moments vanish. The invertible change between real and imaginary parts and $z_j,\overline z_j$ gives the equivalent criterion

$$
 \mathbb E\left[\prod_{j\in S} z_j^{\epsilon_j}\right]=0
 \qquad(\varnothing\ne S,\ \epsilon_j\in\{-1,1\}).
$$

Conversely these conditions cancel every nonempty transverse term in the tensor expansion of the averaged state. The remaining map on product inputs is the product of the specified longitudinal or moving-axis maps. The law stays fixed, so this argument applies to every product input.

## Extension to channels

A deterministic fixed-axis cell descends at $c=1$ or $c=-1$. The first case is unitary. The second has normalized Choi minimum $-1/2$. The moving-axis rule uses the output pole $RaR^{-1}$ and is unitary between the two oriented complex factors. A balanced phase average gives the conjugated depolarizing map with parameter $c$, whose normalized Choi matrix is positive exactly for $c\ge-1/3$.

Product ray projectors span the Hermitian operators on the stipulated tensor product. Once the phase criterion holds, the complex-linear extension is fixed and equals the tensor product of the local maps. This extension is CPTP if every specified local map is CPTP. In the reverse direction a joint CPTP extension would give a local CPTP extension by fixing the other inputs and tracing over the other outputs.

## Finite observations and rational controls

For $m$ active cells the two transverse choices at every site give $2^m$ product settings and $3^m-1$ nonconstant real moments, including all subset correlations. The replay builds a rational three-phase support with an invertible moment matrix and a strictly positive balanced distribution. Its product laws have a full-dimensional neighborhood in the real moment coordinates, so fewer fixed linear scalar readings cannot determine whether every moment vanishes. Within the class of fixed product settings with one binary Pauli measurement per site, perturbations of the full-support tensor can keep all lower moments fixed. Such a tensor has $2^m$ coordinates. Each setting contributes at most one full-support reading, which proves the setting lower bound in that class.

The shared two-phase control has balanced individual cells. Changing just one representative changes the joint outcome distribution by total variation $192/425$. An independent phase law gives the product distribution. A three-cell even-parity law makes every one- and two-body transverse correlation zero and leaves the three-body correlation $192/425$. The replay also checks one fixed-axis, one moving-axis, and one averaged cell in the same product across 64 product inputs, eight representative choices per input, and 64 Pauli strings per choice.

### A correlated law that passes

Write $\eta=((3+4i)/5)^2$. Give the four pairs $(1,1),(1,-1),(-1,\eta),(-1,-\eta)$ equal weights in the doubled phase coordinates $(z_1,z_2)$. The conditional first moment of $z_2$ vanishes at either value of $z_1$, so all allowed signed cross moments vanish. The phases remain statistically dependent. The pair $(1,1)$ has probability $1/4$, and the product of its marginal probabilities is $1/8$. The replay checks all 16 pairs of four rational representative shifts against the independently balanced product output.

Four atoms are minimal for a dependent passing law on two active cells. In the real space of functions on its support, the constant vector and the two local centered moment spaces are mutually orthogonal. Each local space has dimension at least one because the complex phase has unit magnitude and zero mean. If either local space has dimension two, the support has at least four atoms. Otherwise each phase lies on a line through the origin and takes two antipodal values. The individual zero moments and the zero cross moment force the four sign pairs to have equal weights.

The calculation assumes factor-labeled product preparations, fixed representative-independent phase coordinates, and calibrated product analyzers. It leaves the implementation of those premises in independently operable spacelike regions, native phase transport across several steps, and adaptive input-dependent phase laws open.
