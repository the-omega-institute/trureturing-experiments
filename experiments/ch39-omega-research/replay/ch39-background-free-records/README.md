# Background-free records on three two-level cells

The carrier is three two-level cells, \(\mathbb C^2\otimes\mathbb C^2\otimes\mathbb C^2\). A common gate acts as \(u\otimes u\otimes u\). The commutant of all common gates is \(\mathbb C\oplus M_2(\mathbb C)\). A record is a pinching \(\rho\mapsto\sum_k\Pi_k\rho\Pi_k\) by orthogonal projectors that sum to \(I\).

Notation. \(S_{ij}\) swaps cells \(i\) and \(j\). \(P=(S_{12}+S_{23}+S_{31})/3\) projects onto spin \(3/2\), and \(Q=I-P\). Put \(X_{ij}=S_{ij}-P\), \(K=X_{12}X_{23}-X_{23}X_{12}\), \(\chi=2iK\) and \(D=X_{23}-X_{31}\). For a state \(\rho\), put \(m_{ij}=\operatorname{Tr}(S_{ij}\rho)\), \(s=(m_{12}+m_{23}+m_{31})/3\), \(d_{ij}=m_{ij}-s\) and \(\chi=\operatorname{Tr}(\chi\rho)\). The pair record \((i,j)\) uses the projectors \((I\pm S_{ij})/2\).

Nine standard-library programs check these results exactly. `verify.py` works over the Gaussian rationals. `finite_gates.py` works over \(\mathbb Q(i,\sqrt3)\). `four_cells.py` works over the rationals. `hurwitz_gates.py` works over \(\mathbb Q(i,\sqrt2)\). `chirality_copy.py` works over the rationals. `hurwitz_words.py` works over \(\mathbb Z[\sqrt{-2}][1/3]\). `ray_gates.py` works over \(\mathbb Z[i,\sqrt2][1/3]\) and the integers. `register_pairs.py` works over \(\mathbb Q(\zeta_8)\) with square roots of odd numbers, and over \(\mathbb Z[\sqrt{-2}]\) with odd denominators. `gap_height.py` works over the integers, \(\mathbb Q(\sqrt{-2})\) and \(\mathbb Z[\sqrt{-2}][\sqrt N]\). None uses floating point in its checks.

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

## Replay

Use Python 3.11 or later without optimization. Each program checks its identities exactly and exits with a nonzero status if any fails.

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

[Chapter 39 background-free records](https://github.com/the-omega-institute/trureturing-books/issues/10592)
