# Background-free records on three two-level cells

The carrier is three two-level cells, \(\mathbb C^2\otimes\mathbb C^2\otimes\mathbb C^2\). A common gate acts as \(u\otimes u\otimes u\). The commutant of all common gates is \(\mathbb C\oplus M_2(\mathbb C)\). A record is a pinching \(\rho\mapsto\sum_k\Pi_k\rho\Pi_k\) by orthogonal projectors that sum to \(I\).

Notation. \(S_{ij}\) swaps cells \(i\) and \(j\). \(P=(S_{12}+S_{23}+S_{31})/3\) projects onto spin \(3/2\), and \(Q=I-P\). Put \(X_{ij}=S_{ij}-P\), \(K=X_{12}X_{23}-X_{23}X_{12}\), \(\chi=2iK\) and \(D=X_{23}-X_{31}\). For a state \(\rho\), put \(m_{ij}=\operatorname{Tr}(S_{ij}\rho)\), \(s=(m_{12}+m_{23}+m_{31})/3\), \(d_{ij}=m_{ij}-s\) and \(\chi=\operatorname{Tr}(\chi\rho)\). The pair record \((i,j)\) uses the projectors \((I\pm S_{ij})/2\).

Nine standard-library programs check these results exactly. `verify.py` works over the Gaussian rationals. `finite_gates.py` works over \(\mathbb Q(i,\sqrt3)\). `four_cells.py` works over the rationals. `hurwitz_gates.py` works over \(\mathbb Q(i,\sqrt2)\). `chirality_copy.py` works over the rationals. `hurwitz_words.py` works over \(\mathbb Z[\sqrt{-2}][1/3]\). `ray_gates.py` works over \(\mathbb Z[i,\sqrt2][1/3]\) and the integers. `register_pairs.py` works over \(\mathbb Q(\zeta_8)\) with square roots of odd numbers, and over \(\mathbb Z[\sqrt{-2}]\) with odd denominators. `gap_height.py` works over the integers, \(\mathbb Q(\sqrt{-2})\) and \(\mathbb Z[\sqrt{-2}][\sqrt N]\). None uses floating point in its checks.

Fourteen more programs replay later hand derivations on the same carrier. `medium_law.py`, `two_gate_bound.py`, `two_adic.py` and `record_heights.py` use the standard library only and no floating point in their checks. `chain_visibility.py` uses the standard library only; it is exact except for its fit, its \(z\) values and one sampled inequality, which are floats. `chsh_rays.py` and `chain_rays.py` also use the standard library only. They compare angle sums with a float when the difference exceeds \(10^{-9}\), and exactly with Gaussian integers otherwise. `gate_count.py`, `chsh_directions.py`, `chain_circle.py`, `chain_vectors.py`, `chain_split4.py` and `chain_single_beam.py` use NumPy. `chain_single_beam.py` gives exact integer shortest paths on weights rounded down, which are guaranteed lower bounds, and reports float minima only for comparison. `gate_count.py` uses floats only for sums of integers below \(2^{52}\), which are exact. `chain_vectors.py` works on integers only. `chain_split4.py` finds its optimum in floats and adds a guaranteed lower bound and a 40-digit recomputation. `chsh_window.py` uses mpmath at 80 digits only to list candidate rays, with a widened threshold; all its decisions on the listed rays are exact. `chsh_directions.py` uses floats only to select candidates, and recomputes each kept configuration with exact rationals. `chain_circle.py` is the exception: the value it reports is attained exactly, but its optimality rests on a float search. Each section says whether the program is exhaustive or sampled, and gives its range and run time. Run times were measured on one machine with four cores.

## What `verify.py` checks

**Three axes.** \(P\) is a projector of trace 4. \(B_{12}=2S_{12}-I\) equals \(\boldsymbol\sigma_1\cdot\boldsymbol\sigma_2\). The matrix \(2iK\) equals \(\boldsymbol\sigma_1\cdot(\boldsymbol\sigma_2\times\boldsymbol\sigma_3)\). The program checks \(X_{12}+X_{23}+X_{31}=0\), \(X_{ij}^2=Q\), and \(X_{ij}X_{jk}+X_{jk}X_{ij}=-Q\). Each cyclic commutator of two axes equals \(K\). It checks \(K^2=-3Q\), \(\chi^2=12Q\), \(D^2=3Q\), and that \(K\) anticommutes with each \(X_{ij}\). The six cell permutations span 5 dimensions, and so do \(P,Q,X_{12},X_{23},K\).

**Pair records on the commutant.** Record \((i,j)\) fixes \(P\), \(Q\) and \(X_{ij}\). It sends each of the other two axes to \(-X_{ij}/2\) and sends \(K\) to zero. Records \((2,3)\), \((3,1)\), \((1,2)\) in turn multiply the \(X_{12}\) component by \(-1/8\).

**Covariance.** The program takes two rational common gates and tests all 64 matrix units \(E\). It compares the record of \(gEg^*\) with \(g\) times the record of \(E\) times \(g^*\). The three pair records agree on every unit for both gates. The computational-basis pinching fails on all 64 units for both gates. With finitely many gates the picture changes. The three generators \(i,j,k\) of the quaternion group \(Q_8\) give common gates that permute the eight computational lines. The Hurwitz unit of order three does not.

**Rotation by a partial swap.** Take \(\cos\theta=3/5\), \(\sin\theta=4/5\). The gate \(e^{-i\theta S_{12}}\) fixes \(X_{12}\). It turns the pair \((D,\chi/2)\) by \(2\theta\), with \(\cos2\theta=-7/25\) and \(\sin2\theta=24/25\).

**Conserved quantities and the state law.** The replay uses five rational product states. On each, \(m_{12}=(1+\mathbf a\cdot\mathbf b)/2\). Two gates are tested: the partial swap \(e^{-i\theta S_{23}}\) and one generic rational gate in the commutant. Both keep \(s\) and \(8\sum d_{ij}^2+\chi^2\) unchanged. Each of the five states satisfies \(8\sum d_{ij}^2+\chi^2\le12(1-s)^2\). For example, the first state has \(s=1/2\), quadratic 1 and bound 3. Record \((1,2)\) keeps \(s\) and \(d_{12}\), sets \(d_{23}=d_{31}=-d_{12}/2\) and \(\chi=0\), and turns the quadratic into \(12d_{12}^2\). The state \((Q+X_{12})/4\) is pure on the relational cell. It has \(s=0\) and reaches the bound, \(12=12\).

**The observer cell.** Cells \((1,2)\) hold a state and cell 3 holds \(I/2\). After a gate \(U\), the program traces out cell 3. The reading \(b=\operatorname{Tr}(B_{12}\rho)\) is multiplied by
\[
\mu(U)=\frac{\operatorname{Tr}(S_{12}US_{12}U^*)-2}{6}.
\]
This holds exactly for three test states (a singlet, a product state and a mixture) and two gates. The values are \(\mu=9/25=\cos^2\theta\) for \(e^{-i\theta S_{23}}\), \(\mu=1\) for \(e^{-i\theta S_{12}}\), and \(\mu=1/5\) for the generic gate. For the generic gate the squared perpendicular part of its point is \(3/5\), and \(\mu=1-\tfrac43\cdot\tfrac35\). A half-turn about an axis perpendicular to \(X_{12}\) gives \(\mu=-1/3\).

**Unbiased record.** Over the six permutations of three cells, the values of \(\mu\) are \(0,0,0,0,1,1\), with average \(1/3\). Over the 24 permutations of four cells, the average is \(1/6\). Averaging a singlet on cells \((1,2)\) over the six permutations gives one third singlet plus two thirds white noise. Its partial transpose is exactly \((I-\Phi^+)/3\).

## What `finite_gates.py` checks

Each computed value below appears in `finite_gates.expected.json`. The program also asserts the stated identities and exits with a nonzero status if any fails.

**The 24 Hurwitz gates.** Now the common gates are only the 24 Hurwitz units \(u\), acting as \(u\otimes u\otimes u\). The program checks that the units close under products and that the gates have Gaussian rational entries. The character inner product gives a commutant of dimension 6. The program also gives six linearly independent operators that commute with all 24 gates. The carrier splits as \(2V\oplus V'\oplus V''\) with ranks 4, 2 and 2. The \(V\)-isotypic projection equals \(Q\), and the projections onto \(V'\) and \(V''\) add up to \(P\). The Galois map \(\sqrt3\mapsto-\sqrt3\) exchanges the projections onto \(V'\) and \(V''\).

**The order-six gate.** Take the gate of order six about the axis \((1,1,1)\). Its cube is \(-I\). Its eigenspaces have the following ranks and pieces.

| Eigenvalue | Rank | In \(2V\) | In \(V'\) | In \(V''\) |
| --- | --- | --- | --- | --- |
| \(e^{i\pi/3}\) | 3 | 2 | 1 | 0 |
| \(-1\) | 2 | 0 | 1 | 1 |
| \(e^{-i\pi/3}\) | 3 | 2 | 0 | 1 |

**Bases permuted by the 24 gates.** The program builds eight lines for each of three parameter choices. It names them `chirality_line`, `chirality_line_other_phases` and `pair_12_line`. In each case the program checks the following.

- The eight lines are pairwise orthogonal.
- All 24 gates permute them.
- They form two gate orbits of four lines each.
- Each line has a stabilizer of order 6.
- Each line has weight exactly \(1/2\) in the spin \(3/2\) sector \(P\).
- One orbit has weights \((0,1/2)\) in \((V',V'')\) and the other has \((1/2,0)\).
- None of the five nontrivial cell permutations \(S_{12},S_{23},S_{31},C,C^{-1}\) keeps the set of lines.
- The projection onto the first line has an entry outside the Gaussian rationals.

The set from `chirality_line` differs from each of the other two sets. The computational basis is permuted by the quaternion group \(Q_8\) and is not permuted by the 24 gates.

**The record induced by a third cell.** Cell 3 holds \(I/2\). The program applies a background-free gate
\[
U=e^{i\alpha}P+x_0Q-i\,(x_\parallel X_{12}+bD+c\,\chi/2),
\]
with real \(x_0,x_\parallel,b,c\) and \(\lvert\mathbf x_\perp\rvert^2=3(b^2+c^2)\). Cell 3 is then traced out. Put \(z=e^{-i\alpha}(x_0-ix_\parallel)\), so that \(\lvert z\rvert^2=1-\lvert\mathbf x_\perp\rvert^2\). On cells \((1,2)\) the induced channel keeps \(I\), multiplies \(B_{12}=\boldsymbol\sigma_1\cdot\boldsymbol\sigma_2\) by \(\mu=(4\lvert z\rvert^2-1)/3\), and multiplies each of the five symmetric traceless (quadrupole) correlation operators by \(\nu=(1+2\operatorname{Re}z)/3\). The program checks each of these as an operator identity, for three rational gates. For each quadrupole operator \(T\) it also checks \(QTQ=0\) and \(\operatorname{Tr}(PTPT)=\operatorname{Tr}(QTPT)=\operatorname{Tr}(T^2)/3\).

The seed \(\Phi^+=(\lvert00\rangle+\lvert11\rangle)/\sqrt2\) goes through the same channel. Afterwards \(\langle ZZ\rangle=\langle XX\rangle=\lvert1+2z\rvert^2/9\), \(\langle YY\rangle=(\mu-4\nu)/3\) and \(\langle ZX-XZ\rangle=0\). The fidelity with \(\Phi^+\) is \(\lvert2+z\rvert^2/9\). A singlet seed keeps fidelity \(\lvert z\rvert^2\) with the singlet. The program builds the \((3,4,5)\) settings \(A_0=Z_1\), \(A_1=X_1\), \(B_0=(3Z_2+4X_2)/5\), \(B_1=(4Z_2-3X_2)/5\) and the CHSH operator \(A_0(B_0+B_1)+A_1(B_0-B_1)\). It takes the expectation directly on the seed \(\lvert000\rangle+\lvert110\rangle\), that is \(\Phi^+\) with cell 3 in \(\lvert0\rangle\), after each gate. The result equals \((14/5)\lvert1+2z\rvert^2/9\).

| Gate | \(\operatorname{Re}z\) | \(\operatorname{Im}z\) | \(\lvert z\rvert^2\) | \(\mu\) | \(\nu\) | \(\langle ZZ\rangle=\langle XX\rangle\) | \(\langle YY\rangle\) | \(\Phi^+\) fidelity | CHSH |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `example_1` | 3/5 | −1/5 | 2/5 | 1/5 | 11/15 | 5/9 | −41/45 | 34/45 | 14/9 |
| `example_1_with_sector_phase` | 1/5 | −3/5 | 2/5 | 1/5 | 7/15 | 17/45 | −5/9 | 26/45 | 238/225 |
| `example_2` | 6/7 | −1/7 | 37/49 | 33/49 | 19/21 | 365/441 | −433/441 | 401/441 | 146/63 |

Only `example_2` has a CHSH value above 2.

**The third cell in other states.** The program repeats the \(\Phi^+\) seed with cell 3 in four other states: \(\lvert0\rangle\langle0\rvert\), the pure states along \(+X\) and \(+Y\), and the mixed state with Bloch vector \((3,4,12)/26\). For all three gates and all four states, \(\langle ZZ\rangle\), \(\langle XX\rangle\) and \(\langle YY\rangle\) on cells \((1,2)\) equal the values in the table above. The cross term \(\langle ZX-XZ\rangle\) is 0 when cell 3 points along \(Z\) or \(X\). It is not zero for the other two states. For `example_1` it is \(36/25\) along \(+Y\) and \(72/325\) for the mixed state. The pair record \((2,3)\) is the equal mixture of \(I\) and \(S_{23}\). Seen on cells \((1,2)\), \(S_{23}\) gives \(\mu=0\), so the record gives \(\mu=1/2\).

## What `four_cells.py` checks

This program asks where the outcome of the pair record \((1,2)\) can be stored. It prints one JSON object. Each entry has an `ok` flag, and some also carry a `value`. Every value below appears in `four_cells.expected.json`.

**Three cells.** The covariant operators that commute with \(S_{12}\) form a space of dimension 3, spanned by \(I\), \(P\) and \(S_{12}\). The other two pair records \(S_{23}\) and \(S_{31}\) do not commute with \(S_{12}\). So three cells have no second independent covariant reading that could hold the record \((1,2)\). The only reading that can be taken together with it is the total-spin sector, and no background-free gate changes that.

**Four cells.** \(S_{12}\) and \(S_{34}\) commute. Write \(+\) for the triplet and \(-\) for the singlet of a pair. The four joint projections have ranks 9, 3, 3 and 1 for \((+,+)\), \((+,-)\), \((-,+)\) and \((-,-)\). The total-spin sectors have ranks 2, 9 and 5 for spin 0, 1 and 2. \((+,-)\) and \((-,+)\) lie in total spin 1, and \((-,-)\) lies in total spin 0. \((+,+)\) contains one copy of total spin 1, of rank 3.

**The copying gate.** Let \(E_1\) project onto \((+,-)\) and let \(E_2\) project onto the spin-1 part of \((+,+)\). Put \(T=E_2S_{23}E_1\). The program checks \(T^{\mathsf T}T=E_1/2\) and \(TT^{\mathsf T}=E_2/2\). It checks that \(T\) commutes with three rational common gates. The gate is
\[
W=I+(\cos\theta-1)(E_1+E_2)+\sqrt2\sin\theta\,(T-T^{\mathsf T}).
\]
Its generator satisfies \(2(T-T^{\mathsf T})=-(E_1+E_2)K_{234}(E_1+E_2)\) with \(K_{234}=S_{23}S_{34}-S_{34}S_{23}\).

**The storage pair must start in the singlet.** If pair \((3,4)\) starts in the triplet, \((-,+)\) would have to go to \((-,-)\). The first has total spin 1 and rank 3, the second total spin 0 and rank 1. The program checks that the two sectors are disjoint.

**Joint statistics.** Start from \(\rho_{12}\otimes\) singlet on \((3,4)\) and apply \(W\). Then \(P(S_{34}=+\mid S_{12}=+)=\sin^2\theta\) and \(P(S_{34}=+\mid S_{12}=-)=0\). The statistics of \(S_{12}\) do not change. The program checks this for four states of pair \((1,2)\) (\(\Phi^+\), the singlet, \(\lvert\uparrow\uparrow\rangle\), \(\lvert\uparrow\downarrow\rangle\)) and \(\cos\theta=3/5,\ 12/13,\ 0,\ 1\). For example, with \(\cos\theta=3/5\) the seed \(\Phi^+\) gives probabilities \(16/25\) for \((+,+)\) and \(9/25\) for \((+,-)\). At \(\cos\theta=0\) the two pairs always agree.

**The record seen on pair \((1,2)\).** After tracing out \((3,4)\), \(I\) and \(B_{12}\) are unchanged. \(\boldsymbol\sigma_1+\boldsymbol\sigma_2\) is multiplied by \(1-\sin^2\theta/2\). \(\boldsymbol\sigma_1-\boldsymbol\sigma_2\) and \(\boldsymbol\sigma_1\times\boldsymbol\sigma_2\) are multiplied by \(\cos\theta\). The five symmetric traceless correlations are multiplied by \(1-\tfrac32\sin^2\theta\). The program checks this on all 16 Pauli products for the same four values of \(\cos\theta\).

**The seed \(\Phi^+\).** Afterwards \(\langle ZZ\rangle=\langle XX\rangle=\cos^2\theta\) and \(\langle YY\rangle=2\sin^2\theta-1\). With the \((3,4,5)\) settings used in `finite_gates.py`, the reading is \(14\cos^2\theta/5\). It exceeds 2 exactly when \(\cos^2\theta>5/7\). The readings are \(126/125\) for \(\cos\theta=3/5\), \(2016/845\) for \(\cos\theta=12/13\), \(0\) for \(\cos\theta=0\) and \(14/5\) for \(\cos\theta=1\).

**No \(\sqrt2\) in the arithmetic.** The evolved state needs only \(\cos\theta\), \(\cos^2\theta\), \(\sin^2\theta\) and \(2TT^{\mathsf T}\). The cross terms carrying \(\sqrt2\sin\theta\) are checked separately. They vanish after tracing out \((3,4)\), and they add nothing to the joint statistics.

## What `hurwitz_gates.py` checks

This program asks which strengths a record can take when the background-free gates are only the 24 Hurwitz gates. It prints one JSON object in the same format as `four_cells.py`. Every value below appears in `hurwitz_gates.expected.json`. The results are hand derivations with exact checks. There is no Lean declaration for them.

**The gates.** A background-free gate of the mother model is
\[
g(x)=P+x_0Q-i\,(x_1s_1+x_2s_2+x_3s_3),
\]
where \(x\) is a unit quaternion and \(s_1,s_2,s_3\) are Pauli operators on the relational cell. The book does not fix how these axes sit relative to the three pair axes.

**The frame.** Suppose the set of 24 Hurwitz gates \(\{g(x)\}\) must be unchanged when the cells are relabelled. Then the chirality axis lies on a body diagonal of the cube and the three pair axes lie on the face diagonals perpendicular to it:
\[
\sqrt2X_{12}=s_1-s_2,\qquad \sqrt2X_{23}=s_2-s_3,\qquad \sqrt2X_{31}=s_3-s_1,\qquad s_1+s_2+s_3=-\chi/2.
\]
The reason is a hand argument. The rotations that keep the set of Hurwitz units are the octahedral group. Its order-three axes are the body diagonals, and its order-two axes perpendicular to one of them are face diagonals. The program checks this frame: \(s_k^2=Q\), \(s_1s_2=is_3\) and its cyclic versions, and the four relations above. In this frame, swapping cells 1 and 2 sends \(g(x_0,x_1,x_2,x_3)\) to \(g(x_0,-x_2,-x_1,-x_3)\), and the cyclic relabelling sends it to \(g(x_0,x_3,x_1,x_2)\). The program checks both for all 24 gates. The cyclic relabelling is itself the Hurwitz gate \(g((-1-i-j-k)/2)\).

**Products.** The program checks \(g(x)g(y)=g(xy)\) for all 24 gates \(x\) and the two generators \(y\). So any sequence of Hurwitz gates equals one of the 24.

**The seed \(\Phi^+\).** Put \(\Phi^+\) on cells 1 and 2 and a third cell, apply \(g(x)\), and look at cells \((1,2)\). Then
\[
\langle ZZ\rangle=\langle XX\rangle=\lambda=\frac{(1+2x_0)^2+2(x_1-x_2)^2}{9},\qquad \langle YY\rangle=\frac{\mu-4\nu}{3},
\]
with \(\lvert z\rvert^2=x_0^2+(x_1-x_2)^2/2\), \(\mu=(4\lvert z\rvert^2-1)/3\) and \(\nu=(1+2x_0)/3\). This holds both with cell 3 in \(I/2\) and with cell 3 in \(\lvert0\rangle\) along \(Z\). In both cases \(\langle ZX\rangle\), \(\langle XZ\rangle\), \(\langle ZY\rangle\) and \(\langle YZ\rangle\) are zero. The JSON lists \(\lambda\) and \(\langle YY\rangle\) for each of the 24 gates.

**Seven strengths.** \(\lambda\) takes only seven values.

| \(\lambda\) | 1 | 2/3 | 4/9 | 1/3 | 2/9 | 1/9 | 0 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Gates | 1 (identity) | 4 | 4 | 4 | 4 | 3 | 4 |
| \((3,4,5)\) reading \(14\lambda/5\) | 14/5 | 28/15 | 56/45 | 14/15 | 28/45 | 14/45 | 0 |

Here the program computes the readings as \(14\lambda/5\).

**Measurements in the \(Z\)–\(X\) plane.** With both sides measuring in the \(Z\)–\(X\) plane, the largest reading is \(2\sqrt2\,\lambda\). Over the 23 gates other than the identity it is at most \(2\sqrt2\cdot2/3\approx1.886\), below 2. The program checks \(2\lambda^2<1\) for these gates, with largest value \(8/9\).

**All measurement directions, cell 3 in \(I/2\).** The correlation matrix is exactly \(\operatorname{diag}(\lambda,\lambda,\langle YY\rangle)\), and both local expectations are zero. By the correlation-matrix criterion (literature result: R. Horodecki, P. Horodecki and M. Horodecki, Phys. Lett. A 200, 340 (1995), DOI 10.1016/0375-9601(95)00214-N), the largest reading over all directions is \(2\sqrt{\lambda^2+\max(\lambda^2,\langle YY\rangle^2)}\). Over the 23 gates other than the identity it is at most \(2\sqrt{80}/9\approx1.988\), below 2. The program checks that the sum of squares is below 1 for these gates, with largest value \(80/81\).

**Cell 3 in \(\lvert0\rangle\) along \(Z\).** Outside the \(Z\)–\(X\) plane the reading can exceed 2. The gate \((1+i-j+k)/2\) gives \(\langle XX\rangle=2/3\), \(\langle YY\rangle=-2/3\) and \(\langle XY\rangle=\langle YX\rangle=-\sqrt2/3\). The largest reading in the \(X\)–\(Y\) plane is then at least \(2\sqrt{4/3}\approx2.309\). The JSON records the square \((\text{CHSH}/2)^2\ge4/3\).

## What `chirality_copy.py` checks

This program looks again at the copying gate \(W_\theta\) of `four_cells.py`. It asks what generates it and which copy probabilities rational gates can reach. It prints one JSON object in the same format as `four_cells.py`. Every value below appears in `chirality_copy.expected.json`. The results are hand derivations with exact rational checks. There is no Lean declaration for them.

**The generator is a sum of two chiralities.** Put \(K_{234}=S_{23}S_{34}-S_{34}S_{23}=C-C^{-1}\), where \(C\) is the cyclic relabelling of cells 2, 3 and 4, and \(K_{134}=S_{12}K_{234}S_{12}\). With \(E_1,E_2,T\) as in `four_cells.py`, the program checks
\[
(E_1+E_2)K_{234}(E_1+E_2)=\tfrac12(K_{234}+K_{134}),\qquad (K_{234}+K_{134})^2=-8(E_1+E_2),\qquad T-T^{\mathsf T}=-\tfrac14(K_{234}+K_{134}).
\]

**Which combinations of relabellings are available.** On four cells, the 24 relabelling operators span 14 dimensions. The real antisymmetric combinations span 4 dimensions, and \(K_{234}\), \(K_{134}\) and their commutators generate all of them. Only 1 dimension of these commutes with \(S_{12}\), and it is spanned by \(K_{234}+K_{134}\). This combination changes sign under \(S_{34}\). Without the real antisymmetric condition, 8 dimensions commute with \(S_{12}\). On three cells the corresponding numbers are 5, 1 and 0.

**One cell of the recorded pair is not enough.** Let pair \((3,4)\) start in the singlet. For each of the 6 relabellings of cells 2, 3 and 4, the partial trace over \((3,4)\) of the state times the operator is a multiple of the identity on \((1,2)\). So when gates and readings act only on cells 2, 3 and 4, the reading does not depend on the state of pair \((1,2)\). Of the 24 relabellings, 14 can depend on it.

**One gate of the mother model on cells \((1,2,3)\).** Apply \(g(x)\) to cells \((1,2,3)\), with cells 3 and 4 starting in the singlet. Write \(z\) for the complex number of the induced record on pair \((1,2)\). The program checks the four outcome probabilities of \((S_{12},S_{34})\).

| Pair \((1,2)\) starts in | \((+,+)\) | \((+,-)\) | \((-,+)\) | \((-,-)\) |
| --- | --- | --- | --- | --- |
| triplet | \(\tfrac29\lvert1-z\rvert^2\) | \(\tfrac19\lvert2+z\rvert^2\) | \((1-\lvert z\rvert^2)/3\) | 0 |
| singlet | \(1-\lvert z\rvert^2\) | 0 | 0 | \(\lvert z\rvert^2\) |

For the 24 Hurwitz gates, in the frame of `hurwitz_gates.py`, the program lists the record in 8 classes, with 1, 1, 2, 4, 4, 4, 4 and 4 gates. The largest copy probability, the \((+,+)\) outcome from a triplet, is \(8/9\). The gate \(x=-1\), that is \(2P_{123}-I\), reaches it, and this gate commutes with \(S_{12}\).

**Words of chirality gates.** The program builds rational orthogonal gates \(e^{aK}\) from \(K_{234}\) and \(K_{134}\). A product of four of them is an exact copying gate when its two parameters satisfy a rational relation. The JSON lists four such words. The product of four Hurwitz gates gives \(\cos\theta=-7/9\) and copy probability \(32/81\). The parameters \((7,7/9)\) give \(\cos\theta=113/3249\). For the Hurwitz word, \(2\cos(n\theta)\) has denominator \(9^n\); the program checks \(n=1\) to \(8\). A pair of parameters off the relation gives a product that does not commute with \(S_{12}\).

**Rational gates cannot copy completely.** For every relabelling operator, the block from \((+,-)\) to \((+,+)\) is a rational multiple of \(T\). The multiples that occur are \(-1\), \(0\) and \(1\). So a gate with real rational entries has copy probability \(c^2/2\) with \(c\) rational, and this is never 1. The program gives real rational copying gates with copy probabilities \(8/9\), \(288/289\) and \(9800/9801\). With Gaussian rational entries a complete copy exists. The program checks the gate \(I-E_1-E_2+(1+i)T+(1-i)T^{\mathsf T}\).

**Complex gates that commute with \(S_{12}\).** Such a background-free gate acts on six blocks. It multiplies each of four blocks by a phase: total spin 2 (rank 5), \((-,+)\) (rank 3), \((-,-)\) (rank 1), and both pairs triplet with total spin 0 (rank 1). On the two spin-1 copies \(E_1\) and \(E_2\) (rank 3 each) it acts by a \(2\times2\) unitary. That gives 8 real parameters, the 8 dimensions found above. The program checks that the six projections sum to \(I\), have ranks 5, 3, 1, 1, 3 and 3, and commute with \(S_{12}\). So, without the real condition, the channel such a gate induces on cells \((1,2)\) equals the channel of a real copying gate \(W_\theta\) followed by a partial exchange of the pair itself: the triplet of \((1,2)\) gets a relative phase \(e^{i\varphi}\). The written statistics are the same. The program checks one Gaussian rational example exactly on all 16 Pauli products. It uses \(\cos\theta=1/3\), phase \((3+4i)/5\) on the \(E_1\) block, phase \((5+12i)/13\) on the \((-,-)\) block and phase \((-7+24i)/25\) on the spin-0 part of \((+,+)\), which does not affect the result. The relative phase is \(63/65-16i/65\). The JSON records \(\cos\theta\) and the relative phase.

## What `hurwitz_words.py` checks

This program asks one question. Take finite products of the 24 Hurwitz gates on the four triples of cells (any three of the four). Can such a product copy the record of pair \((1,2)\) completely onto pair \((3,4)\), that is, with write probability \(w=1\)? Pair \((3,4)\) starts in the singlet, as in `four_cells.py`. The program prints one JSON object with an `ok` flag for each check. Every value below appears in `hurwitz_words.expected.json`. The results are hand derivations with exact checks in \(\mathbb Z[\sqrt{-2}][1/3]\). There is no Lean declaration for them.

**The answer is no.** On the four-dimensional basis with exactly one cell down, every Hurwitz gate has entries \((m+n\sqrt{-2})/3\) with integers \(m,n\). Modulo \(\sqrt{-2}\), each gate reduces to the identity or to a cyclic relabelling of its triple. So every product reduces to an even relabelling of the four cells. From this, a product of \(L\) gates has \(w\ne1\) and \(1-w\ge1/(4\cdot9^L)\). If the product commutes with \(S_{12}\), then \(1-w\ge9^{-L}\), and the reduced numerator of \(w\) is divisible by 8. One gate reaches equality: \(g(-1)=2P-1\) gives \(w=8/9\).

**What the program checks.** It has 17 checks.

- The four triples give \(4\times24\) gates, with 92 distinct gates other than the identity.
- Every gate has entries of the form \((m+n\sqrt{-2})/3\) and is unitary.
- The gates multiply like quaternions. The cyclic relabelling of a triple is a Hurwitz gate. Swapping cells 1 and 2 keeps the set of gates. The gate \(x=-1\) equals \(2P-1\).
- Modulo \(\sqrt{-2}\), on each triple, 8 gates reduce to the identity, 8 to the cyclic relabelling and 8 to its inverse.
- All 4560 distinct products of at most two gates reduce to even relabellings. For each of them \(w<1\) and \(4(1-w)\cdot81\) is a positive integer. The largest \(w\) among them is \(25/27\). These products need not commute with \(S_{12}\).
- The products of at most four gates that commute with \(S_{12}\): one gate gives only \(w=8/9\); two gates give \(0\), \(32/81\) and \(8/9\). For up to four gates there are 170 distinct such gates. For each, \(1-w\ge9^{-4}\), its denominator is a power of 3, and the numerator of \(w\) is divisible by 8. Their write probabilities are:

| \(w\) | 0 | 32/243 | 64/243 | 200/729 | 32/81 | 1048/2187 | 1496/2187 | 8/9 | 6272/6561 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Gates | 10 | 24 | 24 | 12 | 24 | 16 | 16 | 40 | 4 |

- Two explicit products: four gates give \(w=6272/6561\), and five gates give \(w=6536/6561\), so \(1-w=25/6561\).
- A complete copying gate with entries in \(\mathbb Q(\sqrt{-2})\) exists: \(I-E_1-E_2+\sqrt{-2}\,(T+T^*)\). On this basis its entries have denominator 4. So what blocks the Hurwitz gates is integrality at 2, not the number field.

**Relation to `hurwitz_gates.py`.** The gate formula is the frame of `hurwitz_gates.py` with \(-i\,s_k\) written out, using \(\sqrt{-2}=i\sqrt2\). The program re-checks three facts from there: quaternion multiplication, that the cyclic relabelling is a Hurwitz gate, and that the gate set is unchanged when cells 1 and 2 are swapped.

## What `ray_gates.py` checks

The result of `hurwitz_words.py` assumes that the gates are only the 24 Hurwitz gates. This program asks whether it still holds for the gates of the mother model on all rational rays. Such a gate has \(x=q/\lvert q\rvert\), where \(q\) is a nonzero integer quaternion, and \(N=\lvert q\rvert^2\). The program prints one JSON object in the same format as `hurwitz_words.py`. Every value below appears in `ray_gates.expected.json`. There is no Lean declaration for these results.

**The answer is yes.** Let \(q\) be a primitive integer quaternion and write \(N=2^eN'\) with \(N'\) odd. Then \(e\) is 0, 1 or 2. In each of the three cases, the parities of \(q\) make \(2q_0/\sqrt N\), \((q_0\pm(q_1+q_2+q_3))/\sqrt N\) and \(\sqrt{-2}\,(q_i-q_j)/\sqrt N\) integral at 2. Here integral at 2 is meant for algebraic numbers: no prime above 2 appears in the denominator. So on the basis with exactly one cell down, every such gate has entries that are integral at 2. The same holds for any finite product of such gates on the four triples. A complete copy needs \(U(e_3-e_4)=b\,(e_1+e_2-e_3-e_4)\) with \(\lvert b\rvert^2=1/2\). If \(b\) and its complex conjugate are integral at 2, so is \(\lvert b\rvert^2\), and \(1/2\) is not. So the write probability is never 1.

**Comparison with continuous gates.** Four continuous chirality gates can copy completely. On the curve of `chirality_copy.py`, the points \(\tau=7\) and \(\tau=41\) give values of \(\cos\theta\) with opposite signs, so a zero lies between them. This step is an intermediate-value argument, not a check in either program. The gates on rational rays are dense among the continuous gates. So the supremum of the write probability is 1, and it is not attained.

**What the program checks.** It has 11 checks.

- All 5856 primitive \(q\) with entries of absolute value at most 4: 3240 have \(N\) odd, 2376 have \(N\) twice odd and 240 have \(N\) four times odd. None has \(e>2\). Each satisfies the parity conditions of its case.
- On each triple, the 48 gates of the binary octahedral group (\(N=1,2,4\)), computed exactly in \(\mathbb Z[i,\sqrt2][1/3]\). There are 188 distinct gates other than the identity. Their entries have the form \((a+bi+c\sqrt2+d\,i\sqrt2)/3\). They are unitary. The 48 gates of a triple are closed under multiplication. Modulo the prime above 2, each gate reduces to one of the 6 relabellings of its triple, with 8 gates for each.
- All 22800 distinct products of at most two of these gates: none copies completely. They give 334 distinct write probabilities.
- Products that commute with \(S_{12}\). One gate: 6 gates, with write probabilities \(4/9\) and \(8/9\). At most two gates: 60 gates, with write probabilities \(0\), \(8/81\), \(32/81\), \(4/9\), \(52/81\), \(8/9\) and \(80/81\). At most three gates: 438 gates, with 29 distinct write probabilities, none equal to 1. The largest is still \(80/81\).

## What `register_pairs.py` checks

This program asks whether a larger register helps. Cells 1 and 2 are the recorded pair. The register is \(m\) further pairs of cells, so there are \(n=2+2m\) cells. Each register pair is blank in the singlet. The writing gates are gates on rational rays that commute with \(S_{12}\). There are two kinds: a D gate on cells \((1,2,a)\) with \(x=(x_0;x_1,-x_1,0)\), and a gate that acts only on three register cells. For a D gate put \(z=x_0-\sqrt{-2}\,x_1\). The program prints one JSON object in the same format as `ray_gates.py`, with 16 checks. Every value below appears in `register_pairs.expected.json`. There is no Lean declaration for these results.

**The result.** Take any \(m\) and any finite product \(U\) of such gates. The two branches \(S_{12}=+1\) and \(S_{12}=-1\) leave register states with overlap amplitude \(A\). Then \(A\equiv1\) modulo every prime above 2. So \(A\ne0\), and no reading of the register tells \(S_{12}=+1\) from \(S_{12}=-1\) with certainty. For four cells (\(m=1\)), \(\lvert A\rvert^2=1-w\), which agrees with `ray_gates.py`.

**The proof has three steps.** The program checks the finite part of each.

- (i) Pauli order. Let \(O\) be the combinations of Pauli strings on the cells with coefficients integral at 2. Conjugation by every gate on a rational ray maps \(O\) to \(O\). The program checks this exactly for the 48 gates with \(N\in\{1,2,4\}\) (on 9 one-site strings) and for the ray \((0;1,1,1)\). For the class with \(q_0\) odd and \(q_1,q_2,q_3\) even, the argument is by hand. The program checks the Pauli form of the gate on 7 rays and the coefficients of \(\sqrt N\,g\) on 11 sample rays of this class. As a redundant test it checks the conjugation for 19 further rays. That these generate all gates on rational rays, up to scalars, is a hand argument. The program checks the parity bookkeeping of this reduction for all primitive \(q\) with \(\lvert q_i\rvert\le4\): with \(N\) odd, 1248 with three odd entries and 1992 with one odd entry; 2376 with \(N\) twice odd and 240 with \(N\) four times odd.
- (ii) D gates. On \(S_{12}=-1\) a D gate is the phase \(\bar z\). On \(S_{12}=+1\) it is \((z+2)/3-((z-1)/3)(S_{1a}+S_{2a}-1)\), and \(S_{1a}+S_{2a}-1=\sum_iJ_i\sigma_a^i\), where \(J\) is the spin 1 of the pair. The program checks this form on 13 rays.
- (iii) In a product of singlets, the normalised expectation of a Pauli string is \(0\), \(1\) or \(-1\). The program checks this.

The step that joins (i), (ii) and (iii) is a hand argument. It moves the register gates to the left, takes one third of the trace over the spin 1 of the pair, and applies (iii). The program cannot check it.

**The claim on random products.** The program also tests the claim itself. It draws random products of up to 10 gates with fixed seeds, for \(m=1,2,3,4\) (600, 600, 400 and 150 products; 4, 6, 8 and 10 cells). The register gates use the Hurwitz gates and six other rays. It computes \(A\) exactly in \(\mathbb Z[\sqrt{-2}]\) with odd denominators. In every product \(A-1\) has positive valuation at \(\sqrt{-2}\) and \(\lvert A\rvert^2\le1\). The smallest \(\lvert A\rvert^2\) found is \(33017/43046721\), \(19073099/80712601875\), \(1/6561\) and \(187/177147\) for \(m=1,2,3,4\).

**One gate per pair.** Take one D gate \(D(z_k)\) per register pair, on cells \((1,2,a_k)\) with \(a_k\) in pair \(k\). Then
\[
A=\prod_k\frac{z_k(z_k+2)}{3},\qquad \lvert A\rvert^2=\prod_k\frac{5+4\cos\varphi_k}{9}\quad(z_k=e^{i\varphi_k}).
\]
This is at least \(9^{-m}\), with equality exactly when every gate is \(g(-1)\). So \(m\) Hurwitz gates on \(m\) pairs leave the squared overlap \(\lvert A\rvert^2=9^{-m}\). In terms of readings: when the recorded pair is in the triplet, the probability that none of the \(m\) register pairs was written is \(9^{-m}\). The program checks the formula for \(A\) exactly, up to the phase of the singlet branch, on 7, 49, 343 and 60 choices of gates for \(m=1,2,3,4\), using seven D-gate phases. With \(g(-1)\) on each pair it finds \(\lvert A\rvert^2=1/9\), \(1/81\), \(1/729\) and \(1/6561\). The bound \(9^{-m}\) and its equality case follow from the formula by hand, since \(5+4\cos\varphi\ge1\).

## What `gap_height.py` checks

This program asks how small the overlap amplitude \(A\) can be. The setting is that of `register_pairs.py`, with D gates only. A ray is \(q=(q_0;q_1,-q_1,0)\) with \(N=q_0^2+2q_1^2\). The first four parts take rays whose \(N\) is a perfect square \(n^2\); the fifth part takes conjugate pairs on any rational ray. For a square \(N\), \(x=q/n\) is rational, and \(z=w/n\) with \(w=q_0-\sqrt{-2}\,q_1\) in \(\mathbb Z[\sqrt{-2}]\). The program prints one JSON object in the same format as `register_pairs.py`, with 10 checks. The values below are those in `gap_height.expected.json`. There is no Lean declaration for these results.

**Height bound for \(L\) gates.** Take \(L\) such gates on any number \(m\) of pairs. Then \(3^L\prod_j\bar w_j\,A\) lies in \(\mathbb Z[\sqrt{-2}]\) and is congruent to 1 modulo \(\sqrt{-2}\). So it is not zero, and \(\lvert A\rvert^2\ge1/(9^L\prod_jN_j)\). The reason is a hand argument. \(3n\,g\) is a combination of permutation matrices with coefficients in \(\mathbb Z[\sqrt{-2}]\), so \(3^L\prod_jn_j\,U\) has entries in \(\mathbb Z[\sqrt{-2}]\). The extra factors in \(A\) are \(\prod_jz_j=\prod_jw_j/n_j\) and \(1/2^m\), and \(n_j^2/w_j=\bar w_j\). That \(A\) is integral at 2 with \(A\equiv1\) is the result of the `register_pairs.py` section. The program checks the bound on random products with fixed seeds, using rays with \(n\le60\): 300, 300 and 150 products of at most 6, 6 and 5 gates for \(m=1,2,3\) (4, 6 and 8 cells). In each, \(3^L\prod_j\bar w_j\,A\) is in \(\mathbb Z[\sqrt{-2}]\) with odd real part, and \(\lvert A\rvert^2\cdot9^L\prod_jN_j\ge1\). The smallest values of this ratio are 1, 33 and 33. The ratio 1 comes from a single \(g(-1)\).

**Two gates on one pair.** Let \(U=D_3(z)D_4(z')\), where cells 3 and 4 form a pair. Then
\[
A=\frac{zz'(2+4z+4z'-zz')}{9},\qquad 81nn'\lvert A\rvert^2=37nn'+8q_0n'+8q_0'n+28q_0q_0'+72q_1q_1'.
\]
The program checks both formulas against the exact four-cell computation for the 22 rays with \(n\le20\), that is 484 ordered pairs of rays. The integer on the right is positive and odd, so \(\lvert A\rvert^2\ge1/(81nn')\). Oddness and positivity are checked for the 362 rays with \(n\le400\), that is 131044 ordered pairs. Positivity in general rests on \(A\ne0\) from the `register_pairs.py` section. Among these 362 rays, the five smallest values of the integer are 1, 9, 17, 19 and 25. Among them, the value 1 occurs only for the ray \((-7;40,-40,0)/57\) together with its conjugate, in either order. For continuous \(z,z'\), \(A=0\) exactly when \(z'=\bar z\) and \(\cos\varphi=-1/8\). This is a hand argument: \(\lvert2+4z\rvert=\lvert4-z\rvert\) is equivalent to \(\cos\varphi=-1/8\). That point involves \(\sqrt7\) and is not on a rational ray.

**Conjugate pairs and a Pell family.** When \(z'=\bar z\), the integer equals \((n+8q_0)^2\), and \(A=(n+8q_0)/(9n)\). The program checks this on all 362 rays. The condition \(n+8q_0=1\) is the Pell equation \(X^2-126Y^2=1\) with \(X=8-63q_0\) and \(Y=q_1\). The odd powers of \(449+40\sqrt{126}\) give one family of such solutions. The program checks powers 1 to 7. All satisfy the Pell equation. The even powers have \(X\equiv1\) modulo 63 and give no ray. The four odd powers give rays, and the exact four-cell computation gives \(A=1/(9n)\) for each:

| \((q_0,q_1,n)\) | \(A\) |
| --- | --- |
| \((-7,40,57)\) | \(1/513\) |
| \((-5747207,32256120,45977657)\) | \(1/413798913\) |
| \((-4634559321607,26011399680200,37076474572857)\) | \(1/333688271155713\) |
| \((-3737317906056883207,20975644724880384280,29898543248455065657)\) | \(1/269086889236095590913\) |

**Conjugate pairs on any rational ray.** Now let \(q=(q_0;q_1,-q_1,0)\) be any rational ray, whether or not \(N\) is a perfect square, and take \(z'=\bar z\). Then
\[
A=\frac{1+8\operatorname{Re}z}{9}=\frac{\sqrt N+8q_0}{9\sqrt N}.
\]
The two-gate formula holds for any \(z,z'\) on the unit circle. This is a hand argument: \(A\) is a polynomial in \(x_0,x_1,x_0',x_1'\) and agrees with the formula on the dense set of rational points. The program also checks \(A\) directly on 12 rays by an exact four-cell computation in \(\mathbb Z[\sqrt{-2}][\sqrt N]\). For most of these rays \(N\) is not a perfect square.

Put \(k=(\sqrt N+8q_0)(\sqrt N-8q_0)=N-64q_0^2=2q_1^2-63q_0^2\), an integer. It is not 0, 1 or \(-1\). Modulo 3, \(k\equiv2q_1^2\) is 0 or 2, so \(k\ne1\). Modulo 7, \(k\) is 0, 1, 2 or 4, so \(k\ne-1\). And \(k=0\) needs \(63q_0^2=2q_1^2\), which has no nonzero integer solution. This is a hand argument. The program checks it on the 729907 coprime pairs with \(0\le q_0\le400\) and \(0\le q_1\le3000\), where the smallest \(\lvert k\rvert\) is 2. Hence
\[
\lvert A\rvert=\frac{\lvert k\rvert}{9\sqrt N\,\lvert\sqrt N-8q_0\rvert}\ge\frac{2}{81N},
\]
because \(\lvert\sqrt N-8q_0\rvert\le9\sqrt N\). The program checks this bound with an integer inequality in the same range.

\(k=2\) holds exactly when \(q_0=\pm2t\), \(q_1=\pm s\) and \(s^2-126t^2=1\); this is a hand argument, since \(k=2\) forces \(q_0\) even. In the checked range it occurs only at \((q_0,q_1)=(0,1)\) and \((80,449)\). Take \(q_0=-2t\). Then \(N=256t^2+2\) and \(\lvert A\rvert=2/(9\sqrt N(\sqrt N+16t))\), so \(9N\lvert A\rvert\to1\) along this family. In the checked range the values with \(\lvert k\rvert\le8\) are \(k=-7\) once, at \((5,28)\), and \(k=2\) twice.

Among the 1094 rays with \(N\le3249\), \(q_0\le0\) and \(q_1\ge0\), the conjugate pair closest to zero is \(q=(-5;28,-28,0)\) with \(N=1593\) and \(k=-7\). There \(\lvert A\rvert^2=49/(81\cdot1593\,(\sqrt{1593}+40)^2)\), and the program places it between \(49/825811200\) and \(49/805294953\). It checks that this upper bound is below the lower bound of every other ray in the list. The runner-up is \((-7;39,-39,0)\) with \(N=3091\) and \(k=-45\). For comparison, the square family at \(N=3249\) gives \(\lvert A\rvert^2=1/263169\).

So with two gates on one pair, \(A\) can be as small as we like without being zero. Counting gates alone gives no lower bound; the bound must involve the height of the rays. For \(m=1\) the write probability is \(1-\lvert A\rvert^2\). The first ray gives \(1-1/513^2=1-1/263169\). Measured by the height \(N\), the square family gives \(\lvert A\rvert=1/(9\sqrt N)\). Conjugate pairs on general rational rays reach about \(1/(9N)\), and never go below \(2/(81N)\).

## What `medium_law.py` checks

This program asks what happens to the record amplitude when the register pair is not a perfect singlet. The setting is that of `register_pairs.py`. Let the register state \(R\) be invariant under common rotations, and let \(M=(1-2\langle S_{ab}\rangle)/3\) be the singlet content of the register pair \((a,b)\). The hand claim is that two D gates \(D_a(z)D_b(z')\) give
\[
A=\frac{zz'\,[(2+z)(2+z')-2M(1-z)(1-z')]}{9}.
\]
Two gates \(g(-1)\) give \(A=(1-8M)/9\), so \(A=0\) exactly when \(M=1/8\). The program has three parts and uses exact rational arithmetic only. It runs in about 4 seconds.

**Hurwitz-prepared registers.** The register is three singlet pairs on cells 3 to 8, followed by one Hurwitz gate on a register triple. There are 20 triples and 23 units other than 1. For each of the 15 register pairs, the program applies the two gates \(g(-1)\) (6900 cases) and one further pair of D gates with rational \(z,z'\) (6900 more cases). All 13800 cases match the formula. The singlet contents that occur are \(-1/3,0,1/9,2/9,1/3,4/9,2/3,1\). The value \(M=1/8\) does not occur in this family.

**An example with \(M=1/8\).** On four register cells, take \(R=\sqrt{11/32}\,\lvert ss\rangle+\sqrt{21/32}\,\lvert tt\rangle\). Here \(\lvert ss\rangle\) is two singlets and \(\lvert tt\rangle\) is the spin-0 state of two triplets. The pair \((3,4)\) has \(M_{ss}=1\), \(M_{tt}=-1/3\) and \(M=1/8\). The two gates \(g(-1)\) give \(A_{ss}=-7/9\) and \(A_{tt}=11/27\). The cross terms vanish exactly, and \(A=0\).

**Three unread comparisons.** There are seven cells. The register pair \((2,3)\) starts as a singlet, and cells 4, 5 and 6 are maximally mixed. Cell 3 is compared, unread, with cells 4, 5 and 6 in turn. After 0, 1, 2 and 3 comparisons, \(M\) is \(1,1/2,1/4,1/8\). Then \(g(-1)\) acts on \((0,1,2)\) and on \((0,1,3)\). The coherence between the triplet block and the singlet of the recorded pair is multiplied by \(-7/9,-1/3,-1/9,0\). These are the values of \((1-8M)/9\). The program uses exact density matrices on \(2^7\) states.

The formula for general \(z,z'\) and a general invariant register is a hand derivation. The program checks it on the finite sets above.

## What `gate_count.py` checks

This program checks the gate-count law for Hurwitz gates by an exhaustive search over short gate words. The setting is that of `register_pairs.py`. Cells 1 and 2 are the recorded pair, and the register is \(m\) singlets. A word has \(L_D\) gates \(g(-1)\) on \((1,2,a)\) and \(L_H\) Hurwitz gates on register triples, with \(L=L_D+L_H\). The hand claim is that \(3^{L_D}9^{L_H}A\) is a nonzero element of \(\mathbb Z[\sqrt{-2}]\). So \(\lvert A\rvert\ge3^{-L_D}9^{-L_H}\), and \(\lvert A\rvert\ge9^{-(L-1)}\) for \(L\ge2\).

The search is exhaustive within its range. It splits each word into a left part and a right part that ends in a D gate, and meets in the middle. States live in the smallest integer subspaces that contain the blank register and are invariant under the gates. The program verifies these subspaces exactly. For \(m=3\), left states are reduced modulo the 48 relabellings of the register that keep its pairing. For every pair of halves, the program asserts that \(9^L2^mA\) is divisible by \(2^m3^{L_D}\) and that \(A\ne0\). It computes with 64-bit integers. It uses 64-bit floats only for products in which every partial sum is an integer below \(2^{52}\). It asserts this bound, so no rounding occurs. Each reported minimum comes with a witness word, which the program recomputes from the definition. The values below are those in `gate_count.expected.json`.

| \(m\) | words up to | pairs of halves | smallest \(\lvert A\rvert^2\) for \(L=1,2,\dots\) |
| --- | --- | --- | --- |
| 1 | \(L=14\) | 315 | \(1/9\) at \(L=1\); D gates only, since no register triple exists |
| 2 | \(L=7\) | 177478624 | \(1/9,1/81,1/81,1/6561,1/59049,1/531441,1/531441\) |
| 3 | \(L=5\) | 53208576 | \(1/9,1/81,1/6561,1/531441,1/43046721\) |

For \(m=3\), the smallest \(\lvert A\rvert\) for \(L=2,\dots,5\) is exactly \(9^{-(L-1)}\). The bound \(3^{-L_D}9^{-L_H}\) is attained at \((L_D,L_H)=(2,0),(2,1),(2,2),(2,3),(3,0),(3,1),(4,1),(5,0)\). It is missed by a factor 7 at \((3,2)\) and \((4,0)\). For \(m=2\) the smallest \(\lvert A\rvert\) is \(3^{-L}\) or \(3^{-(L-1)}\).

Two further parts compute without the search. All 216 words with \((L_D,L_H)=(3,0)\) and all 49680 words with \((2,1)\) for \(m=3\) are computed one by one. Their smallest \(\lvert A\rvert^2\) are \(1/729\) and \(1/6561\). Take the Hurwitz gate on \((4,6,8)\) with \(x=(1/2,1/2,-1/2,1/2)\), then \(g(-1)\) on \((1,2,3)\) and on \((1,2,8)\). This word gives \(A=1/81\). Separate code computes it in the full \(2^8\)-dimensional basis and checks that each gate is unitary.

**Witnesses for \(L=6,7,8\).** Three longer words for \(m=3\) come from a search outside this program. The program only checks them. Each has \(L_D=2\) gates \(g(-1)\) at the end and \(L_H=L-2\) Hurwitz gates before them. The program checks that every \(x\) is a Hurwitz unit, that every gate acts on three distinct cells, and that every gate equals one of the gates of the exhaustive search. It computes \(A\) from the definition and again in the full \(2^8\)-dimensional basis. Both give exactly \(A=9^{-(L-1)}\), that is \(1/59049\), \(1/531441\) and \(1/4782969\). The words are listed in `gate_count.expected.json` under `witness.m3_L6_to_8`.

The default run takes about 85 seconds and uses NumPy. With `--full`, the program also searches \(m=2\) up to \(L=9\). One such run used about 3 GB of memory and had not finished after about an hour, when it was stopped. So the results for \(m=2\) at \(L=8\) and \(L=9\) have not been checked. The default run covers the ranges in the table, \(m=3\) up to \(L=5\) and \(m=2\) up to \(L=7\). The `--full` run has no expected file. The lower bound \(9^{-(L-1)}\) for general \(L\) is a hand argument from integrality. For \(m=3\) it is attained for \(L\le5\) by the exhaustive search and for \(L=6,7,8\) by the explicit witnesses. Whether it is attained for every \(L\) is not proved.

## What `two_gate_bound.py` checks

This program gives a lower bound for two D gates on any two rational rays. The rays need not form a conjugate pair, and \(N,N'\) need not be squares. A ray \(q=(q_0;q_1,-q_1,0)\) has \(z=\lambda/\sqrt N\) with \(\lambda=q_0-\sqrt{-2}\,q_1\). Two D gates on one register pair give \(A=zz'B(z,z')/9\) with \(B(z,z')=2+4z+4z'-zz'\). Put
\[
\Gamma=(4\bar\lambda\bar\lambda'+\lambda\lambda'-16\lambda\bar\lambda'-16\bar\lambda\lambda')^2-1296NN'\in\mathbb Z[\sqrt{-2}].
\]

**The identity.** \(N^2N'^2B(z,z')B(-z,z')B(z,-z')B(-z,-z')=\Gamma\lambda^2\lambda'^2\). The program expands both sides as polynomials in four independent variables \(\lambda,\bar\lambda,\lambda',\bar\lambda'\) and finds them equal. This proves the identity. As a check of the expansion code, it also evaluates the identity exactly on the 48 rays with \(\lvert q_0\rvert,\lvert q_1\rvert\le6\), that is 2304 pairs.

**\(\Gamma\ne0\) in a box.** The program takes the 3920 rays with \(\lvert q_0\rvert,\lvert q_1\rvert\le40\), which are 1960 up to sign. It checks \(\Gamma\ne0\) on all 1921780 unordered pairs. The smallest \(\lvert\Gamma\rvert^2\) is \(85264=292^2\), at \(q=q'=(0;1,-1,0)\). The search is exhaustive in this box. The program runs in about 6 seconds and uses exact arithmetic only.

The bound follows by a hand step. Each \(B(\pm z,\pm z')/9\) is the overlap amplitude of a pair of D gates, so \(\lvert B\rvert\le9\). And \(\Gamma\) is a nonzero element of \(\mathbb Z[\sqrt{-2}]\), so \(\lvert\Gamma\rvert\ge1\). Together, \(\lvert A\rvert\ge1/(6561NN')\). Outside the box, \(\Gamma\ne0\) rests on the hand argument that every \(B\) is nonzero, from the `register_pairs.py` section.

## What `two_adic.py` checks

This program checks integrality at the prime 2. A state is integral at 2 when every Pauli-string expectation is. The program runs in about 9 seconds and uses exact arithmetic only.

**Rational rotations.** Let \(q\) be a primitive integer quaternion of norm \(N\). The 2-part of \(N\) is 1, 2 or 4, and it divides the nine numerators of \(NR(q)\). The check is exhaustive over all 121280 primitive \(q\) with \(\lvert q_i\rvert\le9\). The 2-parts 1, 2 and 4 occur 63880, 47688 and 9712 times. So rational rotation matrices, and common gates on every cell, are integral at 2.

**Random words on stabilizer states.** This part is sampled with a fixed seed, `random.Random(36)`. Four cells start in one of six stabilizer states, and 20 words are drawn for each. A word mixes common gates, mother-model gates on ordered cell triples, relabellings, Pauli pinchings and unread pair comparisons. The gates use 20 rays: 8 Hurwitz units and 12 rational unit quaternions with odd denominators up to 9. The 120 words contain 130 common gates, 301 mother-model gates, 127 relabellings, 120 pinchings and 142 comparisons. A mother-model gate with rational \(x\) that is not a Hurwitz unit gives expectations \(a+b\sqrt2\) in \(\mathbb Q(\sqrt2)\), not rational ones. So the program measures valuations at \(\sqrt2\), as \(\min(2v_2(a),2v_2(b)+1)\). After every step it checks three things. Gates and relabellings keep the smallest valuation. A pinching does not lower it. A comparison lowers it by at most 2 units of \(\sqrt2\), that is one factor 2. In 545 steps some expectation has a \(\sqrt2\) part. The largest loss reached is 8 units of \(\sqrt2\). Comparisons lowered the valuation by 0, 1 and 2 units in 52, 8 and 82 cases. Rays with irrational \(x=q/\sqrt N\) are not covered here. The Heisenberg-picture statement for them is in the `register_pairs.py` section.

**Record amplitudes for other blank registers.** This part is sampled with a fixed seed, `random.Random(37)`. Cells 1 and 2 are the recorded pair, and cells 3 to 6 are the register in one of six stabilizer states. A word has \(L_D\) gates \(g(-1)\) on \((1,2,a)\) and \(L_H\) Hurwitz gates on register triples. The hand claim is that \(3^{L_D}9^{L_H}T=m+n\sqrt{-2}\) with integers \(m,n\) and \(m\) odd, so \(T\ne0\). The program checks this exactly on 720 words, 120 for each state. The smallest \(\lvert T\rvert^2\) among them is \(1/6561\).

## What `record_heights.py` checks

This program asks how small the record gap of a conjugate pair gets under a height cap. As in the `gap_height.py` section, a conjugate pair on the ray \(q=(q_0;q_1,-q_1,0)\) gives \(9\lvert A\rvert=\lvert1+8q_0/\sqrt N\rvert\). All comparisons are exact. The program writes \(9\lvert A\rvert=\lvert1+s\sqrt r\rvert\) with \(r=64q_0^2/N\), and decides each sign by squaring. Decimal values in the output are for reading only. The program runs in under a second.

**Height \(\max(\lvert q_0\rvert,\lvert q_1\rvert)\le M\), for \(M\le60\).** The smallest \(\lvert A\rvert\) changes at these caps:

| \(M\) | \((q_0,q_1)\) | \(N\) | \(\lvert A\rvert\) |
| --- | --- | --- | --- |
| 1 | \((0,1)\) | 2 | \(1/9\) |
| 3 | \((-1,3)\) | 19 | 0.0928140 |
| 4 | \((-1,4)\) | 33 | 0.0436246 |
| 5 | \((-1,5)\) | 51 | 0.0133582 |
| 6 | \((-1,6)\) | 73 | 0.00707454 |
| 11 | \((-2,11)\) | 246 | 0.00223586 |
| 17 | \((-3,17)\) | 587 | 0.00104600 |
| 28 | \((-5,28)\) | 1593 | 0.000243856 |
| 45 | \((-8,45)\) | 4114 | 0.000243339 |

**Third-layer reading.** Here \(N\) may contain only the primes 2, 3 and 11. The program builds every primitive \(\lambda\) of norm \(2^a3^b11^c\le10^{13}\) from these primes, 1333 rays in all. The records of \(\lvert A\rvert\), in order of \(N\), are at \(N=1,2,33,99,16038,88209,118098,7115526\).

The other two-gate facts of this group are replayed by `gap_height.py`. They are that \(81nn'\lvert A\rvert^2\) is an odd integer for square \(N\), and that \(\lvert A\rvert\ge2/(81N)\) for conjugate pairs.

## What `chsh_rays.py` checks

This program studies CHSH on the singlet when each correlation comes from a rational relative ray. The four correlations are \(\cos\theta_{ij}\), and \(S=E_{11}+E_{12}+E_{21}-E_{22}\). A relative ray \([m:n]\) is the angle with \(\tan(\theta/2)=n/m\). Write \(g=m+in\), so that \(\theta=2\arg g\). The program uses a realisability criterion as stated, without checking it. Four angles in \([0,\pi]\) belong to a CHSH configuration in three dimensions exactly when each is at most the sum of the other three, and the sum of any three minus the fourth is at most \(2\pi\). Each comparison of angle sums is exact. Away from a boundary, a float with a margin of \(10^{-9}\) decides. Near one, the sign of an imaginary part of a product of Gaussian integers decides. The program runs in about 36 seconds; most of it is the search over any rational correlations below.

**The perpendicular family.** Take a primitive Pythagorean triple \((a,b,c)\). The coplanar perpendicular family has \(S=2(a+b)/c\) and \(8-S^2=4(a-b)^2/c^2\). The program checks this on all 792 primitive triples with \(c\le5000\).

**Third-layer hypotenuses.** Allow only \(c=5^i13^j\). There are 438 primitive triples with such \(c\le10^{13}\). The records of \(S\) are \(14/5\) at \(c=5\), \(478/169\) at \(c=169\) and \(3944463317438/1394580078125\) at \(c=5^{11}13^4\).

The book issue names four readings of a bounded ray: 甲, 乙, 丙 and 丁. This README calls them readings A, B, C and D, in that order. Readings A and B are checked here, and readings C and D in `chsh_directions.py`.

**Reading A: Pythagorean correlations.** Each correlation is \(a/c\) with a Pythagorean triple and reduced denominator \(c\le M\), in any geometry. For \(M\le30\) the maximum is 2 for \(M<5\), \(14/5\) for \(5\le M<29\) and \(82/29\) from \(M=29\). A brute-force search confirms the ladder up to \(M=13\). Suppose instead the correlations may be any rationals with denominator at most \(M\). Then the ladder fails already at \(M=7\). The correlations \(5/7,5/7,5/7,-2/3\) are realisable, because the cosine of three times the first angle is \(-235/343\le-2/3\). They give \(S=59/21>14/5\). The largest value at \(M=7\) is \(197/70\), for example from \(3/4,3/4,5/7\) and \(E_{22}=-3/5\).

**Reading A with any rational correlations.** Now let each correlation be any rational in \([-1,1]\) with reduced denominator at most \(M\), not only a Pythagorean one. The program finds the largest \(S\) in any geometry for \(M=3,\dots,17\). It uses the same realisability criterion. The search is exhaustive and exact, with no restriction on the range of the correlations. The criterion is symmetric in the four angles, so the program takes \(E_{11}\le E_{12}\le E_{21}\) as a multiset and every \(E_{22}\). It takes the triples in decreasing order of their sum and stops when the sum plus 1 cannot beat the best value. Angle sums are compared with a float when they differ by more than \(10^{-9}\). Otherwise the sign of the sine of the difference decides. That sine lies in \(\mathbb Q(\sqrt{1-E_j^2})\), and the program finds its sign exactly by repeated squaring. The maxima are:

| \(M\) | 3 | 4 | 5, 6 | 7 to 9 | 10 | 11 to 15 | 16, 17 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| largest \(S\) | \(8/3\) | \(11/4\) | \(14/5\) | \(197/70\) | \(7099/2520\) | \(311/110\) | \(61751/21840\) |

So with Pythagorean correlations, which come from rational relative rays, the ladder is \(14/5\) for \(5\le M<29\). With any rational correlations, \(M=11\) to 15 already give \(311/110\approx2.827273\), for example from \(7/10,7/10,8/11\) and \(E_{22}=-7/10\). The maximum at \(M=16\) and 17 is \(61751/21840\approx2.827427\).

**Reading B: ray height.** Each relative ray has height \(\max(m,n)\le M\), in any geometry. For \(M\le45\), a pruned search gives these maxima:

| \(M\) | largest \(S\) | coplanar |
| --- | --- | --- |
| 1 | 2 | yes |
| 2 | \(12/5\) | no |
| 3 to 6 | \(14/5\) | yes |
| 7 to 16 | \(82/29\) | yes |
| 17 to 40 | \(478/169\) | yes |
| 41 to 45 | \(2786/985\) | yes |

The pruned search agrees with a brute-force search for \(M\le7\). For each coplanar maximum, the program also builds the configuration from rational vectors and checks it.

**Heights in the coplanar family.** Up to height 3000, the maximum changes at heights 3, 7, 17, 41, 99, 239, 577 and 1393. There it equals \(2H_{2k-1}/P_{2k-1}\), with Pell numbers \(P_k\) and \(H_k=P_k+P_{k-1}\). The program also checks \(H_k^2-2P_k^2=(-1)^k\) and \(10P_{2k-1}-H_{k+1}^2=H_{k-2}^2\) for \(k\le40\), with \(H_0=1\).

**The inner-product criterion.** Two rational unit vectors in three dimensions have inner product \(c\) exactly when \(1-c^2\) is a sum of two rational squares. The program takes all 1086 rational unit vectors with denominator at most 25. All 4709 inner products among them meet the criterion. Of the 401 rationals in \([-1,1]\) with denominator at most 25, 107 meet the criterion, and a pair in the set attains each of them. For example, \(2/3\) and \(6/7\) meet it and \(5/7\) does not.

The book compares these values with a measured CHSH value (Poh et al. 2015, *Phys. Rev. Lett.* 115, 180408). That value is a literature result. No program here reproduces it.

## What `chsh_directions.py` checks

This program studies CHSH on the singlet when the four measurement directions are rational unit vectors. Reading C takes all rational unit vectors with denominator at most \(C\). Reading D takes the directions of the rays \(P\lvert0\rangle+Q\lvert1\rangle\) with Gaussian integers \(\lvert P\rvert,\lvert Q\rvert\le M\). The largest \(S\) over a set is the maximum over \(b_1,b_2\) of \(\max_{a_1}a_1\cdot(b_1+b_2)+\max_{a_2}a_2\cdot(b_1-b_2)\). The program uses the symmetries of each set, so \(b_1\) runs over orbit representatives. Every reported value is an exact rational. The program uses NumPy.

**Unpruned brute force, reading C, \(C\le23\).** Coordinates are scaled to integers over a common denominator, so every \(S\) is computed exactly in 64-bit integers. The maximum is \(2,8/3,14/5,492/175,1244/441,2515/891,478/169\) at \(C=1,3,\dots,13\). It stays \(478/169\) up to \(C=23\).

**Pruned search above \(478/169\).** The search finds every configuration with \(S>478/169\). Conditions on \(b_1\cdot b_2\), and on the distance of \(a_1,a_2\) from the best directions, restrict the candidates. The points are hashed into cubes. The program asserts that the cube side exceeds every query radius, so the 27 cubes around a query contain every admissible point. Floats only select candidates, with a margin of \(10^{-9}\). Each candidate is recomputed with exact rationals and kept only if \(S>478/169\) exactly. Reading C up to \(C=101\) has 17094 points. Its maximum rises to \(4879/1725\) at \(C=69\), \(5706556/2017575\) at \(C=81\) and \(9314/3293\) at \(C=89\), and stays there up to 101. Reading D at \(M=13\) has 46966 points, and its maximum is \(70769392/25020765\).

The default run takes about 15 seconds. With `--full` it takes about 2 minutes 15 seconds and adds two things. It gives reading D at \(M=14\) and 15, with maxima \(1930669784/682594965\) and \(20656/7303\). And it runs an unpruned search with exact recheck for \(C=25,27,\dots,51\), which confirms the pruned maximum \(478/169\) there. `--brute-max=N` changes the upper end of that search.

## What `chain_rays.py` checks

This program studies the chained Bell quantity on the singlet when every jointly measured pair has a bounded relative ray. It is meant for comparison with published chained Bell experiments. Their numbers are not part of the checks; the book issue cites them. With \(n\) settings per side there are \(2n-1\) chain pairs and one closing pair. In the normalisation where the local bound is 1,
\[
I_n=1-\frac{\text{margin}}2,\qquad\text{margin}=(1-\cos\theta_L)-\sum_i(1-\cos\theta_i).
\]
Here \(\theta_i\) are the chain angles and \(\theta_L\) is the closing angle. A configuration needs \(\theta_L\le\sum_i\theta_i\). This condition is necessary but not sufficient: two steps of angle \(\pi\) cannot close at angle \(\pi\). The search uses only the necessary condition, so its optimum is a lower bound on \(I\). For each reported optimal chain the program then shows that the bound is attained. It propagates the interval of distances that the chain can reach from its start. It uses the spherical triangle fact that \(d(x,y)=d\) and \(d(y,z)=t\) allow every \(d(x,z)\) in \([\lvert d-t\rvert,\min(d+t,2\pi-d-t)]\). The upper end of the interval is \(\min(\text{prefix sum},\pi)\) only while each step has \(\pi-t\) larger than the current lower end. The program asserts this condition before every step. A self-test checks that the propagation rejects two steps of angle \(\pi\), which cannot close at angle \(\pi\). This existence step is a cited fact; the program only checks the inequalities. The program also reports a stricter polygon test: each side is at most the sum of the others, and the perimeter is at most \(2\pi\). That test is sufficient, but it fails for the optimal chains closed by \([0:1]\), because their perimeter exceeds \(2\pi\). This happens at \(M=12,15,19,34,41\), and the interval check covers these chains. A chain step may have angle 0; it costs nothing and is not counted, so there are at most \(K=2n-1\) steps. Each pair has a relative ray \([m:n]\) of height \(\max(m,n)\le M\), so each cost \(1-\cos\theta=2n^2/(m^2+n^2)\) is an exact rational.

The program finds the smallest \(I\) by branch and bound. Two lower bounds prune the search. A chain costs at least \(\kappa\) times its angle, where \(\kappa=(1-\cos\theta_{\min})/\theta_{\min}\) and \(\theta_{\min}=2\arctan(1/M)\). And \(k\) steps covering an angle \(R\le\pi\) cost at least \(k(1-\cos(R/k))\). Costs and margins are exact fractions. Angle sums are compared with floats when they differ by more than \(10^{-9}\). Otherwise the sign of an imaginary part of a product of Gaussian integers \(m+in\) decides exactly. Pruning only removes branches that a float bound excludes by more than \(10^{-9}\). The program checks the optimal chain again with Gaussian integers. It runs in about 5 seconds, with the standard library only.

**\(K=35\), that is \(n=18\).** For \(M=5,\dots,17\), the smallest \(I\) is

| \(M\) | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| \(I\) | \(4/13\) | \(10/37\) | \(42/185\) | \(1/5\) | \(472/2665\) | \(16/101\) | \(1801/12322\) |

| \(M\) | 12 | 13 | 14 | 15 | 16 | 17 |
| --- | --- | --- | --- | --- | --- | --- |
| \(I\) | \(19/145\) | \(21/170\) | \(3767/33490\) | \(12/113\) | \(5743/58082\) | \(27/290\) |

**No limit on \(K\).** An optimal chain needs at most \(j(M)\) steps, where \(j(M)\) is the smallest \(j\) with \(j\theta_{\min}\ge\pi\). With more steps, the smallest step could be dropped and the chain would still cover \(\theta_L\). So \(K=j(M)\) is the same as no limit. The program computes \(M=5,\dots,41\). For \(M\le17\) the values equal those for \(K=35\). Further values include \(85411/968890\) at \(M=18\), \(15/181\) at 19, \(10379/130325\) at 20, \(7/97\) at 22, \(1764/25705\) at 23, \(41/677\) at 26, \(55/1226\) at 35 and \(57092288998/1480607113445\) at 41. For \(M=5,\dots,9\) a brute-force listing of every covering multiset, with no cost bound, gives the same minima.

**Only the smallest step.** A chain of \(j(M)\) steps \([M:1]\) closed by \([0:1]\) gives the upper bound \(I=j(M)/(M^2+1)\). The program computes \(j(M)\) exactly as the smallest \(j\) with \(\operatorname{Re}((M+i)^j)\le0\). The bound equals the exact minimum at \(M=5,6,8,10,12,13,15,17,19,22,24,26,29,31,33,35,36,38,40\). At \(M=14\) it is \(23/197\), strictly above \(3767/33490\).

**A lower bound.** Every chain costs at least \(\kappa\theta_L\). So the margin is at most the largest value of \((1-\cos\theta)-\kappa\theta\), which is \(1+\sqrt{1-\kappa^2}-\kappa\pi+\kappa\arcsin\kappa\). This is a hand argument. The program checks that the exact minima for \(M=5,\dots,41\) obey it, with a smallest gap of about \(4.2\times10^{-4}\) in the margin.

**Correlations with bounded denominator.** In another reading, each correlation is a rational \(a/c\) with \(c\le M\), in any geometry. The smallest angle is then \(\arccos(1-1/M)\). The same bound, with this angle in place of \(\theta_{\min}\), needs no search. It gives \(I\ge0.20137,0.17007,0.14111,0.13082,0.12901\) at \(M=29,41,60,70,72\). The program evaluates it in floats and checks five decimals.

## What `chain_circle.py` checks

This program studies the same chained quantity when all \(2n\) directions lie in one plane, in one common frame, at points of the finite projective circle
\[
C([p:q])=\Bigl(\frac{q^2-p^2}{p^2+q^2},\frac{2pq}{p^2+q^2}\Bigr),\qquad\gcd(p,q)=1,\ \max(\lvert p\rvert,\lvert q\rvert)\le M.
\]
It is meant for the same comparison as `chain_rays.py`. A chain is a path through these points, and every path is a configuration. The program finds the largest margin by a min-plus matrix power, that is, shortest paths with at most \(K\) steps.

The evidence level differs from the other programs. The min-plus power and the choice of the best closing pair are computed in 64-bit floats. The program rebuilds one optimal path and recomputes its margin with exact rationals. It asserts that the float maximum and the exact value differ by less than \(10^{-9}\). So the reported margin is attained exactly. That no configuration exceeds it rests on the float search. The rounding error of the float sums is far below \(10^{-9}\), but there is no separate exact proof of optimality.

| \(M\) | points | margin, \(K=35\) | \(I\), \(K=35\) | margin, \(K=600\) | \(I\), \(K=600\) |
| --- | --- | --- | --- | --- | --- |
| 13 | 232 | 1.856676 | 0.071662 | 1.929463 | 0.035269 |
| 14 | 256 | 1.858574 | 0.070713 | 1.936211 | 0.031894 |
| 15 | 288 | 1.859600 | 0.070200 | 1.943045 | 0.028478 |

The exact fractions are in `chain_circle.expected.json`. The program runs in about 2 seconds and uses NumPy.

## What `chain_vectors.py` checks

This program studies the same chained quantity with \(K=35\) steps, that is \(n=18\). Now all \(2n\) directions are rational unit vectors in one common frame, in lowest terms with denominator at most \(C\). In the plane they are \((a/c,b/c)\) with \(c\le C\). In space they are \((a,b,c)/d\) with \(d\le C\). It is meant for the same comparison as `chain_rays.py`. Every chain of such directions is a configuration.

The search is exhaustive and exact. Let \(L\) be the least common multiple of the denominators and \(D=L^2\). Then \(D(1-p\cdot q)\) is an integer for every pair. The program runs a layered Bellman–Ford search on these integers, with at most \(K\) steps from each start. It uses 64-bit integers in space, and asserts that no sum can overflow. It uses Python integers in the plane, where \(L\) grows faster. Signed permutations of the coordinates keep the point set and all costs. So the start runs over points with coordinates in decreasing order and nonnegative. The program rebuilds the optimal chain and recomputes its margin with fractions. The program runs in about 3 seconds and uses NumPy.

| plane, \(C\) | points | smallest \(I\) |
| --- | --- | --- |
| 5 | 12 | \(11/25=0.440000\) |
| 13 | 20 | \(83/325\approx0.255385\) |
| 17 | 28 | \(1251/5525\approx0.226425\) |
| 25 | 36 | \(911/5525\approx0.164887\) |
| 29 | 44 | \(129981/929305\approx0.139869\) |
| 37 to 40 | 52 | \(23017101/171921425\approx0.133882\) |
| 41 | 60 | \(150229829/1409755685\approx0.106564\) |
| 65 | 92 | \(375520203777/4557740129605\approx0.082392\) |

No hypotenuse lies strictly between 37 and 41, so \(C=38,39,40\) give the same set as 37.

**Gap sum in the plane (hand derivation, checked).** The Farey closed form of `chain_single_beam.py` is a special case of a general claim. Take a finite set of directions in one common frame that is closed under taking the orthogonal polarization. With no step limit, the smallest \(I\) is the sum of \(\sin^2\) of the gaps between neighbouring polarizations over a quarter turn of polarization. It is attained exactly when \(2n\) is at least the number of gaps. This is a hand derivation, and the program does not use it. In the plane the polarization angle is half the angle of \((a/c,b/c)\). So a quarter turn of polarization is a half turn of the vector, and neighbours \(p,q\) cost \(\sin^2(\Delta/2)=(1-p\cdot q)/2\), an exact rational. The check `closed_form.gap_sum_plane` adds these costs over the half turn \([0^\circ,180^\circ]\) and gets \(G(C)\). It asserts that \(G(C)\) equals the exact \(I\) of `vectors.plane_K35`. Here \(K=35\) means \(n=18\), which is at least the smallest \(n\) for these \(C\). For \(C=5,13,17\), an exact dynamic programme over all starts gives exactly \(G(C)\) from the smallest \(n\) on, and a strictly larger value below.

| \(C\) | 5 | 13 | 17 | 25 | 29 | 41 |
| --- | --- | --- | --- | --- | --- | --- |
| gaps | 6 | 10 | 14 | 18 | 22 | 30 |
| smallest \(n\) | 3 | 5 | 7 | 9 | 11 | 15 |
| \(G(C)\) | \(11/25\) | \(83/325\) | \(1251/5525\) | \(911/5525\) | \(129981/929305\) | \(150229829/1409755685\) |

| space, \(C\) | points | smallest \(I\) |
| --- | --- | --- |
| 3 | 30 | \(1/2\) |
| 5 | 54 | \(11/30\approx0.366667\) |
| 7 | 102 | \(321/1225\approx0.262041\) |
| 9 | 174 | \(37279/198450\approx0.187851\) |
| 11 | 246 | \(2019707/12006225\approx0.168222\) |
| 13 | 318 | \(5008271/32207175\approx0.155502\) |
| 15 | 414 | \(4649/38025\approx0.122262\) |
| 17 | 510 | \(38846939/328513185\approx0.118251\) |
| 19 | 630 | \(246940523/2395823430\approx0.103071\) |
| 21 | 822 | \(13346919959/144744593994\approx0.092210\) |

## What `chsh_window.py` checks

This program finds the CHSH ceiling of reading B for every window of heights, in any three-dimensional geometry. Each of the four pairs has a relative ray \([m:n]\) of height \(\max(m,n)\le M\). The claim is that for \(H_k\le M<H_{k+1}\) and \(k\ge2\), the largest \(S\) is \(S^*=2H_{2k-1}/P_{2k-1}\). Here \(P_k\) are the Pell numbers \(0,1,2,5,12,29,\dots\) and \(H_k=P_k+P_{k-1}\).

The reduction is a hand argument, which the program uses as stated. Replace the ray of the fourth pair by its swap \([n:m]\). Then \(S=\sum_i\cos(\pi/4+u_i)\) with \(u_i=2\arg(m_i+in_i)-\pi/4\), and a configuration needs \(\sum_iu_i\ge0\). Put \(G(u)=1-\cos u+\sin u-u\ge0\). Then \(\sqrt2(2\sqrt2-S)=\sum_iu_i+\sum_iG(u_i)\ge G(u_j)\) for each \(j\). So a configuration with \(S\ge S^*\) uses only rays with \(G(u)\le B=4-\sqrt2\,S^*\). The program finds the interval of such \(u\) by bisection at 80 digits with mpmath, widened by a relative \(10^{-12}\). Listing extra rays would be harmless. It takes \(M=H_{k+1}-1\), the largest set in each window, and lists every coprime ray in the interval. For every multiset of four of these rays, it computes \(S\) as a fraction. It decides \(\sum_iu_i\ge0\) exactly from the sign of the imaginary part of \(\prod_i(1-i)z_i^2\), with \(z_i=m_i+in_i\). The program runs in about 7 seconds.

For \(k=2,\dots,18\), the last window ending at \(M=9369318\), the program finds exactly four admissible rays in each window. For \(k=2\) they are \([2:1],[3:1],[5:2],[5:3]\). For \(k\ge3\) they are \([P_k:P_{k-1}]\), \([H_k:H_{k-1}]\), \([P_{k+1}:P_k]\) and one ray with \(m^2-2mn-n^2=\pm17\). That ray is \([16:7]\) for \(k=3\), and each window maps it to \([2m+n:m]\). The multisets that satisfy \(\sum_iu_i\ge0\) number 25 for \(k=2\), 27 for odd \(k\ge3\) and 9 for even \(k\ge4\). The largest \(S\) is \(S^*\), attained only by \(\{[P_k:P_{k-1}],[P_k:P_{k-1}],[H_k:H_{k-1}],[H_k:H_{k-1}]\}\). The first values are \(14/5,82/29,478/169,2786/985,16238/5741\). That these values are attained is a separate step. For \(k=2\) to 5, `chsh_rays.py` builds coplanar witnesses from rational vectors and checks them (reading B ladder up to \(M=45\)). For \(k\ge6\), attainment rests on a hand argument together with the checked identity below. The reduction itself, \(S=\sum_i\cos(\pi/4+u_i)\) with \(\sum_iu_i\ge0\) and \(G\ge0\), is a hand argument. The program also checks \((P_k+iP_{k-1})(H_k+iH_{k-1})=(1+i)P_{2k-1}\) for \(k\le40\).

## What `chain_split4.py` checks

This program studies the chained quantity of `chain_rays.py` on reading E, the depth-\(L\) edge-sum direction set. The edge-sum subdivision splits a cell \((a,b,c)\) of three integer vectors into four cells,
\[
\operatorname{split4}(a,b,c)=\{(a,a+b,a+c),\ (a+b,b,b+c),\ (a+c,b+c,c),\ (a+b,b+c,c+a)\},
\]
without reducing the new vectors. It starts from the root cell \((e_1,e_2,e_3)\). The directions are either the vertices of depth \(L\), or the face directions, which are the sums of the three vertices of a cell divided by the gcd of their entries. Either set is taken in all eight octants. The directions are actual vectors, so every chain is a configuration and no realisability criterion is needed.

**Construction.** For \(L=0,\dots,4\), one octant has \(4^L\) cells and \(\binom{2^L+2}{2}\) vertices, and every vertex is primitive. At \(L=3\) there are 45 vertices. The primes dividing their squared norms are exactly 2, 3, 5, 7, 11 and 13. At \(L=4\) there are 153 vertices, and the primes are 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 41, 43 and 53. So 31, 37 and 47 do not occur. The program checks that each direction set is closed under all 48 signed coordinate permutations, for every direction. So every chain is the image of one that starts at an orbit representative.

**Search and evidence.** Inner products are exact integers. Each cosine is \(\mathrm{dot}/\sqrt{NN'}\), computed with elementwise IEEE operations, so the floats do not depend on a linear-algebra library. The search is single-source Bellman–Ford with a step limit, from each orbit representative. "No limit" means the search runs until no distance changes. The optimum itself is a float result. The program therefore gives a guaranteed lower bound by a second search. In it every edge cost is lowered by \(\delta=10^{-12}\), and every closing term \(1-\cos\theta_L\) is raised by \(\delta\). The argument is as follows:
- Each float cost differs from the true cost by at most \(8u\), with \(u=2^{-53}\).
- Each addition in the search adds at most \(4u\) to a partial sum below 2.
- Every nonzero step costs more than \(10^{-4}\), so it stays positive after lowering.
- So as long as \(12u<\delta\), which the program asserts, the float length of every chain is below its true cost.
- The raised closing term is above the true one.
- Hence the \(I\) of the second search is at most the true \(I\) of every chain.

For each reported chain, the program recomputes \(I\) with 40 digits and asserts that it lies between the lower bound and the lower bound plus \(10^{-9}\).

| set | directions | \(I\), \(K=35\) | \(I\), no limit | steps |
| --- | --- | --- | --- | --- |
| vertices, \(L=2\) | 66 | 0.313779021899 | same | 7 |
| faces, \(L=2\) | 128 | 0.271121532217 | same | 12 |
| vertices, \(L=3\) | 258 | 0.177017311767 | same | 15 |
| faces, \(L=3\) | 512 | 0.136104955160 | same | 27 |
| vertices, \(L=4\) | 1026 | 0.098970049580 | 0.097871696801 | 35, 42 |
| faces, \(L=4\) | 2048 | 0.082190589078 | 0.069312766516 | 35, 52 |

The guaranteed lower bounds lie below these values by less than \(3\times10^{-11}\). For the \(L=3\) vertices, the optimal chain lies in the plane \(z=0\). It traverses the intervals \((1,0)\to(3,1)\to(2,1)\to(3,2)\to(1,1)\) and their images, and its 40-digit value equals \(8-6/\sqrt{10}-14/\sqrt{50}-16/\sqrt{65}-10/\sqrt{26}\) to within \(10^{-30}\). The output lists each optimal chain, its number of steps and its closing angle. Other chains with the same value exist, so the reported chain is one of them.

**CHSH.** The program also finds the largest CHSH value over each set, in floats. It recomputes the attaining four directions with 40 digits. On every vertex set the maximum is \(2\sqrt2\), attained for example by \((1,0,0)\), \((0,1,0)\), \((1,1,0)\) and \((1,-1,0)\), and the program asserts this. On the face sets the maxima are about 2.821194, 2.826711 and 2.828318 for \(L=2\), 3 and 4.

The program runs in about 80 seconds and uses NumPy and mpmath.

## What `chain_visibility.py` checks

This program compares one published chained Bell experiment with the bounded readings of `chain_rays.py`, `chain_split4.py`, `chain_circle.py` and `chain_vectors.py`, allowing for the reported visibility. The quantity is the one of `chain_rays.py`. With \(n\) settings per side there are \(2n-1\) chain pairs and one closing pair, and
\[
I_n=\sum_{\text{chain pairs }i}\frac{1-E_i}2+\frac{1+E_L}2 .
\]
On the singlet \(E=\cos\theta\), and the ideal quantum value is \(q_n=n(1-\cos(\pi/2n))\).

**White noise (exact).** If every correlation is multiplied by the same visibility \(V\), as for a Werner state, then for any angles
\[
I_n(V)=n(1-V)+V\,I_n(1).
\]
The program checks this identity with exact rationals on 200 random choices of \(n\le45\), rational cosines and rational \(V\), with a fixed seed.

**Anisotropic noise (hand argument, sampled).** Let the in-plane correlation matrix have singular values \(v_1\ge v_2\ge0\). After both sides are aligned with its axes, \(E(\alpha,\beta)=v_1\cos\alpha\cos\beta+v_2\sin\alpha\sin\beta=\bar v\cos(\alpha-\beta)+\delta\cos(\alpha+\beta)\), with \(\bar v=(v_1+v_2)/2\) and \(\delta=(v_1-v_2)/2\). So each chain term satisfies \((1-E)/2\ge(1-v_1)/2+\bar v(1-\cos\theta)/2\), the closing term likewise, and
\[
I_n\ge n(1-v_1)+\bar v\,I_n(\text{ideal, same relative angles}).
\]
This is a hand argument, not a proof by the program. The program samples it in floats with a fixed seed: 20000 random \(n\), \(v_1\ge v_2\ge0\) and setting angles, one in ten with \(v_1=v_2\), where equality holds. It asserts that the smallest margin is at least \(-10^{-12}\). The output gives it as about \(-7\times10^{-15}\), a rounding error of the equality case. Below, white noise is assumed. Under anisotropic noise the bound is \(I_n\ge n(1-v_1)+\bar v g\) instead, and the program does not evaluate it against the data.

**Data (literature, transcribed).** The input is Table III in Appendix C of Christensen, Liang, Brunner, Gisin and Kwiat, "Exploring the limits of quantum nonlocality with entangled photons", *Phys. Rev. X* 5, 041052 (2015), doi:[10.1103/PhysRevX.5.041052](https://doi.org/10.1103/PhysRevX.5.041052). The columns \(n\), \(I_n\) and \(\Delta\delta_n\) for \(n=2,\dots,45\), 44 rows, were transcribed by hand from the PDF into the program. The paper states that "the uncertainty of \(I_n\) is approximately twice as large as the \(\Delta\delta_n\)", so the program takes \(\sigma_n=2\Delta\delta_n\). Section III of the paper reports "an interference visibility of 0.997 ± 0.0005 in all bases". The program does not reproduce these numbers.

**Quantum mechanics plus white noise (floats).** The model is \(I_n=ne+(1-e)q_n\) with \(e=1-V\). Weighted least squares with weights \(1/\sigma_n^2\) gives \(e\) as the mean of \(e_n=(I_n-q_n)/(n-q_n)\) with weights \(((n-q_n)/\sigma_n)^2\). The result is \(e=0.00339\), that is \(V=0.99661\), with formal error \(1.13\times10^{-5}\) and \(\chi^2=37.3\) for 44 points and one parameter. The single-row values \(e_n\) range from 0.00279 at \(n=4\) to 0.00517 at \(n=2\).

**Needed visibility.** Suppose a reading's ideal minimum for \(n\) settings per side is at least \(g\). Under white noise the data then require \(I_n\ge n(1-V)+Vg\), that is
\[
1-V\le e_n(g)=\frac{I_n-g}{n-g}.
\]
With \(e^*=\min_ne_n(g)\), the needed visibility is \(V_{\min}=1-e^*\). A value above 1 means that some \(I_n\) is below \(g\) itself, so no visibility fits. Against the reported \(V=0.997\pm0.0005\), the program gives the number of standard deviations
\[
z=\max_n\frac{0.003-e_n(g)}{\sqrt{0.0005^2+(\sigma_n/(n-g))^2}} .
\]
The data are decimals, so \(e_n\) and \(V_{\min}\) are exact rationals when \(g\) is; \(z\) is a float. The \(n\) that gives \(V_{\min}\) and the \(n\) that gives \(z\) are reported separately. The program prints \(V_{\min}\) to five decimals and \(z\) to two, and asserts every printed value.

The values of \(g\) are read from the expected files in this directory. No other program is run.
- Rays of height at most \(M\): `chain_rays.expected.json`, `chain.ladder_unlimited`, the exact minimum with no step limit. Zero-angle steps cost nothing, so it bounds every \(n\).
- Edge-sum direction sets: `chain_split4.expected.json`, the `no_limit` entry `I_lower_bound`, the guaranteed lower bound of the float optimum. It bounds every \(n\).
- Finite projective circle: `chain_circle.expected.json`. The \(K=35\) value is the case \(n=18\), so only the \(n=18\) row is used. The \(K=600\) value bounds \(g_n\) for every \(n\le300\) and is used with the rows \(n=19,\dots,45\). These values are attained exactly, but their optimality rests on a float search.
- Rational unit vectors in one common frame with denominator at most \(C\): `chain_vectors.expected.json`, `vectors.plane_K35` and `vectors.space_K35`, exact minima for \(K=35\). Only the \(n=18\) row is used.

| reading | \(g\) | \(V_{\min}\) | \(n\) for \(V_{\min}\) | \(z\) | \(n\) for \(z\) |
| --- | --- | --- | --- | --- | --- |
| rays, \(M=12\) | \(19/145\) | 1.00027 (above 1) | 18 | 6.50 | 18 |
| rays, \(M=13\) | \(21/170\) | 0.99985 | 18 | 5.67 | 18 |
| rays, \(M=14\) | \(3767/33490\) | 0.99929 | 23 | 4.51 | 23 |
| rays, \(M=15\) | \(12/113\) | 0.99902 | 23 | 3.97 | 23 |
| rays, \(M=16\) | \(5743/58082\) | 0.99870 | 25 | 3.36 | 25 |
| rays, \(M=17\) | \(27/290\) | 0.99847 | 25 | 2.90 | 25 |
| rays, \(M=18\) | \(85411/968890\) | 0.99827 | 25 | 2.51 | 25 |
| rays, \(M=19\) | \(15/181\) | 0.99806 | 25 | 2.09 | 25 |
| rays, \(M=20\) | \(10379/130325\) | 0.99794 | 33 | 1.86 | 33 |
| rays, \(M=21\) | \(6637/88621\) | 0.99779 | 33 | 1.58 | 33 |
| rays, \(M=22\) | \(7/97\) | 0.99771 | 33 | 1.41 | 33 |
| rays, \(M=23\) | \(1764/25705\) | 0.99761 | 38 | 1.21 | 38 |
| rays, \(M=24\) | \(38/577\) | 0.99753 | 38 | 1.06 | 38 |
| rays, \(M=25\) | \(11423/180601\) | 0.99747 | 38 | 0.92 | 38 |
| rays, \(M=26\) | \(41/677\) | 0.99739 | 38 | 0.78 | 38 |
| edge-sum vertices, \(L=3\) | 0.177017 | 1.00301 (above 1) | 15 | 11.63 | 18 |
| edge-sum faces, \(L=3\) | 0.136105 | 1.00055 (above 1) | 18 | 7.06 | 18 |
| edge-sum vertices, \(L=4\) | 0.097872 | 0.99866 | 25 | 3.28 | 25 |
| edge-sum faces, \(L=4\) | 0.069313 | 0.99763 | 33 | 1.24 | 38 |
| circle, \(M=13\), \(n=18\) | 0.071662 | 0.99696 | 18 | −0.08 | 18 |
| circle, \(M=14\), \(n=18\) | 0.070713 | 0.99691 | 18 | −0.19 | 18 |
| circle, \(M=15\), \(n=18\) | 0.070200 | 0.99688 | 18 | −0.25 | 18 |
| circle, \(M=13\), \(n=19\) to 45 | 0.035269 | 0.99678 | 45 | −0.44 | 45 |
| circle, \(M=14\), \(n=19\) to 45 | 0.031894 | 0.99670 | 45 | −0.59 | 45 |
| circle, \(M=15\), \(n=19\) to 45 | 0.028478 | 0.99663 | 45 | −0.74 | 45 |
| space vectors, \(C=15\), \(n=18\) | \(4649/38025\) | 0.99978 | 18 | 5.52 | 18 |
| space vectors, \(C=17\), \(n=18\) | \(38846939/328513185\) | 0.99956 | 18 | 5.08 | 18 |
| space vectors, \(C=19\), \(n=18\) | 0.103071 | 0.99871 | 18 | 3.39 | 18 |
| space vectors, \(C=21\), \(n=18\) | 0.092210 | 0.99810 | 18 | 2.19 | 18 |
| plane vectors, \(C=41\), \(n=18\) | 0.106564 | 0.99890 | 18 | 3.78 | 18 |
| plane vectors, \(C=65\), \(n=18\) | 0.082392 | 0.99756 | 18 | 1.10 | 18 |

The smaller values of \(C\), up to 13 in space and up to 40 in the plane, give \(V_{\min}\) above 1. The output lists every \(C\). A negative \(z\) means that the reported visibility leaves room to spare, so the reading is not constrained by these data.

The conclusions depend on the assumptions. White noise is an assumption about the experiment; the anisotropic bound is a hand argument that the table does not use. The visibility is the one the paper reports, not a fit. The data are transcribed literature values. The readings with \(n=18\) only use one row, because their programs give only \(K=35\). The program runs in about one second, with the standard library only.

## What `chain_single_beam.py` checks

This program studies reading three, the finite projective circle in one common frame, with half angles. The points are the rays \([p:q]\) with \(p,q\) coprime, \(\max(\lvert p\rvert,\lvert q\rvert)\le M\) and \([p:q]=[-p:-q]\). The polarization angle of \([p:q]\) is \(x=\operatorname{atan2}(q,p)\) modulo \(\pi\). For two points,
\[
\sin^2(x_1-x_2)=\frac{(p_1q_2-p_2q_1)^2}{(p_1^2+q_1^2)(p_2^2+q_2^2)},
\]
which is rational. This is the point set of `chain_circle.py`. There are 232, 256, 288 and 320 points for \(M=13,14,15,16\). The program checks that the grid is closed under \([p:q]\to[q:p]\) and \([p:q]\to[-q:p]\).

It compares two set-ups.
- **Chain of pairs.** The chained quantity is \(I=\sum_i\sin^2(\Delta x_i)+\cos^2(\Delta x_L)\), summed over the chain pairs, with the closing pair last. This is the \(I\) of `chain_rays.py`, because \((1-\cos2y)/2=\sin^2y\). The set-up assumes that the weights of the mixture of states do not depend on which pair is chosen.
- **Polarizer fan.** One beam passes polarizers at grid points \(y_0,\dots,y_N\) in turn, and \(y_N\) is orthogonal to \(y_0\). The cost is \(\sum_i-\ln\cos^2(\Delta x_i)\), the negative logarithm of the transmission. The quantum value with \(N\) equal steps is \(-2N\ln\cos(\pi/2N)\). The set-up assumes three things. Each photon leaving a polarizer is in the state of that polarizer's grid point. The orthogonality of the first and last polarizers is given by a separate extinction measurement. The insertion loss is normalised by the arrangement with all polarizers parallel.

**Evidence.** The program replaces every weight \(w\) by the integer \(\lfloor2^{60}w\rfloor\), computed exactly from the rational value. For the fan, \(w=s+s^2/2\) with \(s=\sin^2(\Delta x)\). This is a lower bound for \(-\ln(1-s)\), because every term of the series is positive. An edge between orthogonal points cannot be passed; it gets the weight \(2^{61}\), and the program checks that no fan minimum uses it. Shortest paths on these integers are exact. They come from int64 Floyd–Warshall for any number of steps, and from min-plus powers for at most \(K\) steps. So each minimum divided by \(2^{60}\) is a guaranteed lower bound. For the chain with no step limit, the program also rebuilds a path that attains the integer minimum. It adds the exact rational costs of that path, so the true minimum lies between the two numbers. They differ by less than \(10^{-16}\). The float minima are a comparison only. They match an independent computation to six decimals at \(M=13,14,15\), and the program asserts this. It also checks the triangle inequality of the integer distances on 20000 sampled triples per matrix.

| \(M\) | chain, \(K=35\) | \(K=89\) | \(K=179\) | no limit | fan, \(N=45\) | \(N=90\) | \(N=180\) | no limit |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 13 | 0.071662 | 0.038146 | 0.035269 | 0.035269 | 0.059310 | 0.038188 | 0.035310 | 0.035310 |
| 14 | 0.070713 | 0.036118 | 0.031894 | 0.031894 | 0.058289 | 0.036151 | 0.031926 | 0.031926 |
| 15 | 0.070200 | 0.034351 | 0.028478 | 0.028478 | 0.057280 | 0.034376 | 0.028501 | 0.028501 |
| 16 | 0.069762 | 0.033250 | 0.025955 | 0.025955 | 0.056780 | 0.033270 | 0.025974 | 0.025974 |
| quantum | 0.068495 | 0.027413 | 0.013707 | 0 | 0.054842 | 0.027417 | 0.013708 | 0 |

The table gives the float minima to six decimals. The guaranteed lower bounds, rounded down to 15 decimals, and \(K=45,90\) for the chain are in `chain_single_beam.expected.json`. The quantum row is \(n(1-\cos(\pi/2n))\) for the chain with \(K=2n-1\), and \(-2N\ln\cos(\pi/2N)\) for the fan. For the chain with no limit, the optimal paths have 115, 127, 143 and 159 steps. For \(M=13,14,15\) their exact costs equal the \(K=600\) values of `chain_circle.py`. The fan with no limit needs 116, 128, 144 and 160 steps. The program runs in about 15 seconds and uses NumPy.

The next table is the specification for the chain of pairs. All errors together, from the extinction ratio, the angles and the detection, must be smaller than the margin. With \(n\) settings per side, the step between neighbouring polarizer directions is \(45^\circ/n\). There are \(2n\) terms: the \(2n-1\) blocked fractions and the passed fraction of the closing pair. The quantum value per term is \(\sin^2(\pi/4n)\). The threshold is the guaranteed lower bound of `chain.steps` with \(K=2n-1\), truncated here to six decimals. The margin is that lower bound minus the float quantum value, minus a guard of \(10^{-12}\), truncated down to six decimals. It is not an exact number. The margin per term is the margin divided by \(2n\), truncated down to two significant digits. The program computes these values in the check `spec.pair_chain`, also for \(M=14\) and 16, together with the margin per term divided by the quantum value per term. The check passes when every margin is positive.

| \(n\) | step | terms | quantum total | threshold, \(M=13\) | \(M=14\) | \(M=15\) | margin, \(M=15\) | margin per term, \(M=15\) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 18 | \(5/2^\circ\) | 36 | 0.068495 | 0.071661 | 0.070712 | 0.070200 | 0.001704 | \(4.7\times10^{-5}\) |
| 45 | \(1^\circ\) | 90 | 0.027413 | 0.038145 | 0.036118 | 0.034350 | 0.006938 | \(7.7\times10^{-5}\) |
| 90 | \(1/2^\circ\) | 180 | 0.013707 | 0.035268 | 0.031894 | 0.028477 | 0.014770 | \(8.2\times10^{-5}\) |

These margins hold only for the chain of pairs, and they depend on the assumptions stated at the start of this section. The program simulates no apparatus.

**Closed form (hand derivation, checked).** Let \(a/b<c/d\) run over neighbours in the Farey sequence \(F_M\) from \(0/1\) to \(1/1\), so \(bc-ad=1\). Put
\[
S(M)=2\sum\frac1{1+(ac+bd)^2}.
\]
The claim is that \(I_n\ge S(M)\) for every \(n\), with equality exactly when \(n\ge\lvert F_M\rvert-1\). The argument is a hand derivation, and the program does not use it. It runs as follows. Neighbouring Farey directions have \(\sin^2=1/(1+(ac+bd)^2)\), because \((a^2+b^2)(c^2+d^2)=(ac+bd)^2+(bc-ad)^2\). The grid is invariant under a rotation by \(90^\circ\). The closing term \(\cos^2D\) is the cost of one more step to the direction orthogonal to the start. And \(\sin^2(x+y)\ge\sin^2x+\sin^2y\) when \(x+y\le90^\circ\), so a step across several gaps costs at least as much as one step per gap. The check `closed_form.farey` computes \(S(M)\) exactly. For \(M=13\) to 16 it asserts three things. \(S(M)\) equals the exact cost of the optimal path with no limit. The guaranteed lower bound for \(n=90\) is at most \(S(M)\) and within \(10^{-12}\) of it. The bound for \(n=45\) is strictly above \(S(M)\). For \(M=2\) to 6, an exact dynamic programme over all starts and \(n=2,\dots,\lvert F_M\rvert+1\) gives exactly \(S(M)\) for \(n\ge\lvert F_M\rvert-1\), and a strictly larger value below. For \(M=6\), for example, the minima for \(n=11\) and 12 are 0.137195 and \(S(6)=1997163253/14826740825\approx0.134700\).

| \(M\) | \(\lvert F_M\rvert\) | smallest \(n\) with equality | \(S(M)\), rounded down |
| --- | --- | --- | --- |
| 13 | 59 | 58 | 0.035268530899829 |
| 14 | 65 | 64 | 0.031894462371202 |
| 15 | 73 | 72 | 0.028477565038831 |
| 16 | 81 | 80 | 0.025955213476954 |

## Scope

These results are consequences of standard quantum mechanics on this structure. They give no number that separates the model from the standard theory.

Two statements are written arguments and lie outside `verify.py`. The first is the Haar average \(1/3\) of \(\mu\) over all background-free gates. The second is that a record covariant under the continuous common gates must use projectors in the commutant. `verify.py` checks two rational gates, not the whole group.

For the 24 Hurwitz gates, the classification of the permuted bases is a written argument. It says the following. A line's stabilizer can only be one of the four cyclic groups of order six. The eight lines split as \(8=4+4\). The stabilizer acts with character \(e^{\pm i\pi/3}\). The whole family is given by a line \(\ell\) on the relational cell and two phases. No basis in the family is kept by a nontrivial cell permutation, and no line has a Gaussian rational projection. `finite_gates.py` does not enumerate the family. It checks the explicit construction for three parameter choices and the properties listed above.

Why the third cell's state does not enter the diagonal correlations is also a written argument. The half-turns about the three coordinate axes, as common gates, form a Klein four-group with the identity. They keep the projection onto \(\Phi^+\) and each \(\sigma_1^a\sigma_2^a\), and their average sends any state of cell 3 to \(I/2\). Background-free gates commute with common gates. So the three diagonal correlations do not depend on the state of cell 3. A consequence follows. Start from the seed \(\lvert000\rangle+\lvert110\rangle\). Background-free gates, their mixtures and pinchings covariant under the common gates all keep \(\langle Z_1Z_2\rangle=\langle X_1X_2\rangle\). So a fixed-basis pinched state with \(\langle Z_1Z_2\rangle=1\) and \(\langle X_1X_2\rangle=1-\eta\), \(\eta>0\), cannot be reached by these operations. `finite_gates.py` checks the independence only for three gates and four states of cell 3.

The four-cell results are hand derivations with exact rational checks. `four_cells.py` checks them at four values of \(\cos\theta\) and, for the joint statistics, four input states. There is no Lean declaration for them.

In `chirality_copy.py`, the step from the block check to "no gate with real rational entries copies completely" is a hand argument. The program checks the block for all 24 relabellings and the copy probabilities of the listed example gates. The general statement about complex gates that commute with \(S_{12}\) is a hand argument from the block decomposition. The program checks the decomposition itself and one example.

In `hurwitz_words.py`, the bounds for a general number \(L\) of gates are a hand argument from integrality and reduction modulo \(\sqrt{-2}\). The program checks products of at most two gates, products of at most four gates that commute with \(S_{12}\), and two explicit products. A floating-point search found no value above \(6536/6561\) among products of at most six gates. That search is not in this program and is not checked exactly. Restricting the gates to the Hurwitz gates is an assumption, not a result.

In `ray_gates.py`, the result for a general \(q\) and a product of any length is a hand argument from parity and integrality at 2. The program checks exactly only the octahedral gates and the parities listed above. Gates with \(N\) other than 1, 2 and 4 have entries containing \(\sqrt N\). Their products were not computed exactly. A floating-point search over the 544 primitive \(q\) with entries of absolute value at most 2 found a largest write probability of about 0.99985 for products of two gates. That search is not in this program and is not checked exactly. The lower bound \(9^{-L}\) of the Hurwitz case does not hold for general rational rays. The frame of the gates is the one in `hurwitz_gates.py`, with the plus sign. With another frame the result may fail.

`register_pairs.py` is a calculation in standard quantum mechanics for a given gate set. It gives no number that separates the model from the standard theory. The blank register is only a product of singlets. Products in which single gates do not commute with \(S_{12}\) but the product does are not covered.

In `gap_height.py`, the lower bound for \(L\) gates and the integer identity for two gates are checked only on rays whose \(N\) is a perfect square. When \(N\) is not a square, only conjugate pairs are checked. Two gates that do not form a conjugate pair, with \(N\) not a square, are not checked. The integrality argument for \(L\) gates and the location of the zero for two continuous gates are hand arguments.

`hurwitz_gates.py` is a conditional calculation: it restricts the gates to the 24 Hurwitz gates. When \(x\) runs over all rational unit quaternions, \(\lambda\) is still rational, but its values are dense and there is no such finite table.

The general formulas for \(\mu\) and \(\nu\) are written derivations. `finite_gates.py` checks them on three rational gates. The common factor \(\lvert1+2z\rvert^2/9\) for in-plane correlations holds only for a seed of the \(\Phi^+\) type and measurements in the \(Z\)–\(X\) plane.

The fourteen later programs replay hand derivations. Their checks cover finite ranges, and two parts of `two_adic.py` are sampled with fixed seeds. None of them proves a theorem. Only one of these results has a Lean declaration: integrality at 2 of rational rotations, the first part of `two_adic.py`. It is frozen in the module `D5/S3/Geometry/Rotations/QuaternionRotationTwoIntegrality` of [trureturing](https://github.com/the-omega-institute/trureturing) on `dev`, merge commit `32969bf08fcfa377ae0a7af623863c881e35c0b3`, as `two_dvd_of_eight_dvd_normSq`, `two_pow_dvd_normSq_iff_row` and `two_pow_dvd_normSq_iff_col`, with the axioms `propext`, `Classical.choice` and `Quot.sound`. The other results have no Lean declaration. The general statements for any number of gates, any ray height and any register are hand arguments; each section names them. The realisability criteria for CHSH and chained configurations are used as stated and are not checked. The measured CHSH value and the chained Bell experiments that the book compares with are literature results; no program here reproduces them. `chain_visibility.py` takes one table of such results as transcribed input and only compares it with the readings.

## Replay

Use Python 3.11 or later without optimization. The expected files of the later programs were produced with Python 3.13.18, NumPy 2.5.3 and mpmath 1.3.0. An independent rerun with Python 3.13, NumPy 2.5.3 and mpmath 1.3.0 reproduced them byte for byte. Each program checks its identities exactly and exits with a nonzero status if any fails.

~~~sh
run_dir=$(mktemp -d)
python3 -B verify.py > "$run_dir/background-free-records.json"
cmp expected.json "$run_dir/background-free-records.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B finite_gates.py > "$run_dir/finite-gates.json"
cmp finite_gates.expected.json "$run_dir/finite-gates.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B four_cells.py > "$run_dir/four-cells.json"
cmp four_cells.expected.json "$run_dir/four-cells.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B hurwitz_gates.py > "$run_dir/hurwitz-gates.json"
cmp hurwitz_gates.expected.json "$run_dir/hurwitz-gates.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B chirality_copy.py > "$run_dir/chirality-copy.json"
cmp chirality_copy.expected.json "$run_dir/chirality-copy.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B hurwitz_words.py > "$run_dir/hurwitz-words.json"
cmp hurwitz_words.expected.json "$run_dir/hurwitz-words.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B ray_gates.py > "$run_dir/ray-gates.json"
cmp ray_gates.expected.json "$run_dir/ray-gates.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B register_pairs.py > "$run_dir/register-pairs.json"
cmp register_pairs.expected.json "$run_dir/register-pairs.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B gap_height.py > "$run_dir/gap-height.json"
cmp gap_height.expected.json "$run_dir/gap-height.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B medium_law.py > "$run_dir/medium-law.json"
cmp medium_law.expected.json "$run_dir/medium-law.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B gate_count.py > "$run_dir/gate-count.json"
cmp gate_count.expected.json "$run_dir/gate-count.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B two_gate_bound.py > "$run_dir/two-gate-bound.json"
cmp two_gate_bound.expected.json "$run_dir/two-gate-bound.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B two_adic.py > "$run_dir/two-adic.json"
cmp two_adic.expected.json "$run_dir/two-adic.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B record_heights.py > "$run_dir/record-heights.json"
cmp record_heights.expected.json "$run_dir/record-heights.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B chsh_rays.py > "$run_dir/chsh-rays.json"
cmp chsh_rays.expected.json "$run_dir/chsh-rays.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B chsh_directions.py > "$run_dir/chsh-directions.json"
cmp chsh_directions.expected.json "$run_dir/chsh-directions.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B chain_rays.py > "$run_dir/chain-rays.json"
cmp chain_rays.expected.json "$run_dir/chain-rays.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B chain_circle.py > "$run_dir/chain-circle.json"
cmp chain_circle.expected.json "$run_dir/chain-circle.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B chain_vectors.py > "$run_dir/chain-vectors.json"
cmp chain_vectors.expected.json "$run_dir/chain-vectors.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B chsh_window.py > "$run_dir/chsh-window.json"
cmp chsh_window.expected.json "$run_dir/chsh-window.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B chain_split4.py > "$run_dir/chain-split4.json"
cmp chain_split4.expected.json "$run_dir/chain-split4.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B chain_visibility.py > "$run_dir/chain-visibility.json"
cmp chain_visibility.expected.json "$run_dir/chain-visibility.json"
~~~

~~~sh
run_dir=$(mktemp -d)
python3 -B chain_single_beam.py > "$run_dir/chain-single-beam.json"
cmp chain_single_beam.expected.json "$run_dir/chain-single-beam.json"
~~~

`gate_count.py`, `chsh_directions.py`, `chain_circle.py`, `chain_vectors.py`, `chain_split4.py` and `chain_single_beam.py` need NumPy, and `chsh_window.py` and `chain_split4.py` need mpmath. The expected files hold the default runs. `chsh_directions.py --full` prints the larger ranges described in its section and passes. `gate_count.py --full` has not been run to completion. Neither option has an expected file.

[Chapter 39 background-free records](https://github.com/the-omega-institute/trureturing-books/issues/10592) · [Chapter 39 rational rays and CHSH ceilings](https://github.com/the-omega-institute/trureturing-books/issues/10650)
