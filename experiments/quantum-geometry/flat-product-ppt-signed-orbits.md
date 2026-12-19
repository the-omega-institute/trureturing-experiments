# The two signed five-rectangle PPT orbits

Let \(A\) and \(B\) be real Euclidean spaces of dimension five. A real product-flat raw Gram \(C\) is symmetric positive semidefinite on \(A\otimes B\) and obeys
\[
\langle x\otimes y,C(x\otimes y)\rangle=\|x\|^2\|y\|^2
\]
for all real \(x,y\). Its trace is 25. Set \(X=C-I\). Polarizing the zero product readout of \(X\) gives alternation in the two factors, hence \(X\in\mathfrak{so}(A)\otimes\mathfrak{so}(B)\). Its complexified Gram has partial transpose \(I-X\), so the PPT condition in this model is \(-I\preceq X\preceq I\). The invariant below is defined on the entire centered linear space.

## The trace contraction

For a decomposition \(X=\sum_j A_j\otimes B_j\), define
\[
F(X)=
\sum_{i_0,\ldots,i_4}
\operatorname{tr}(A_{i_0}A_{i_1}A_{i_2}A_{i_3}A_{i_4})
\operatorname{tr}(B_{i_0}B_{i_2}B_{i_4}B_{i_1}B_{i_3}).
\tag{1}
\]
The product of traces is multilinear in the ten local entries. Regrouping them into five tensor slots defines a linear functional on \((\operatorname{End}(A)\otimes\operatorname{End}(B))^{\otimes5}\), and (1) evaluates it on \(X^{\otimes5}\). Thus \(F\) is a well-defined homogeneous polynomial of degree five. Under \(U\otimes V\) conjugation, the first matrix word is conjugated by \(U\) and the second by \(V\). Both traces stay fixed under arbitrary independent orthogonal actions.

Write \(J_{ab}=e_a e_b^{\mathsf T}-e_b e_a^{\mathsf T}\) in each factor's orthonormal basis. With labels in \(\mathbb Z/5\mathbb Z\), the packing in PR #2480 has all \(s_r=1\) in the family
\[
X_s=\sum_{r=0}^4 s_r J_{r,r+1}\otimes J_{r+2,r+4}.
\]
A term of the left trace in (1) is a closed walk of length five on the left cycle. Each step gives \(+1\) or \(-1\) in the cyclic labeling. The sum of the five steps is a multiple of five and is odd, hence equals \(+5\) or \(-5\). All increments have the same sign. The ten nonzero left words therefore have \(i_k=a+\epsilon k\), with \(a\in\mathbb Z/5\mathbb Z\) and \(\epsilon=\pm1\), and left trace \(\epsilon\) for each word. The right trace reads the same edge labels in slot order \(0,2,4,1,3\). Its edges join \(r+2\) to \(r+4\), so the right word follows the right cycle with increment \(2\epsilon\) and trace \(\epsilon\). Each of the ten products of traces is \(1\) and each uses every coefficient once. This proves
\[
F(X_s)=10\prod_{r=0}^4 s_r.
\]
In particular \(F(X_0)=10\) and \(F(-X_0)=-10\), where \(X_0\) denotes the all-positive anchor. This separates the two ambient \(SO(5)\times SO(5)\) orbits, and also their \(O(5)\times O(5)\) orbits. Geometrically, (1) multiplies the traces around the two local edge cycles and sums over the compatible orders and directions. [Original orbit replay](replay/flat-product-ppt-orbit.py)

Every signed cyclic packing therefore lies in one of the two orbits, determined by the parity of its coefficient signs. Degree five is minimal for an invariant polynomial separating these anchors. On the real weighted slice \(s\mapsto X_s\), a diagonal conjugation on \(A\) changes each \(s_r\) by \(u_ru_{r+1}\) with \(u_r=\pm1\). Every even number of coefficient sign flips is realized, by solving the ratios around the cycle. Replacing all \(u_r\) by their negatives when necessary gives determinant one. Thus the restriction of any invariant polynomial is unchanged by every pair of sign flips. Comparing monomial coefficients shows that each surviving exponent vector has all exponents of the same parity. A monomial that distinguishes \(s=(1,1,1,1,1)\) from its negative has all five exponents odd and degree at least five. The restriction of a homogeneous quintic invariant is consequently a scalar multiple of \(\prod_r s_r\).

## The centered kernel and stabilizers

For \(s_r=\pm1\), each rectangle is two disjoint symmetric blocks of the form \(\left(\begin{smallmatrix}0&\pm1\\\pm1&0\end{smallmatrix}\right)\). Their twenty cells are the off-diagonal cells. Thus \(X_s^2=I-P_K\) for \(K=\ker X_s=\operatorname{span}\{e_i\otimes f_i\}_{i=0}^4\), where each local list is orthonormal. In either raw Gram \(I\pm X_s\), the eigenvalue multiplicities for \(2,1,0\) are \(10,5,10\). The Grams are PPT and have raw trace-square 45, giving normalized purity \(9/125\) for \(C/25\).

The nonzero simple tensors in \(K\) lie on exactly five lines. In the paired bases this follows because a rank-one diagonal matrix has exactly one nonzero entry. Therefore \(K\) intrinsically recovers the matched pairs of local axis lines. Any local orthogonal symmetry of an anchor maps these product lines among themselves and must be a simultaneous permutation of these labels with independent signs in the two factors. The underlying permutation preserves the row five-cycle, so belongs to the dihedral group of order ten. Each dihedral permutation, acting simultaneously in the two factors, preserves the anchor. Rotations preserve both edge orientations and reflections reverse both. Each such permutation is even in dimension five.

The projection of the stabilizer in \(SO(5)\times SO(5)\) to this dihedral group splits via these simultaneous permutations. Its kernel consists of the diagonal signs satisfying \(u_ru_{r+1}v_{r+2}v_{r+4}=1\) for every \(r\), with both local products \(+1\). The sixteen even sign choices of \(v\) give consistent ratios for \(u\). The two solutions for \(u\) differ by a global sign and exactly one is even. Projection to \(v\) identifies this kernel with \((\mathbb Z/2)^4\). The dihedral group acts on it by permuting the five even-sign coordinates. Hence the full special orthogonal stabilizer of either anchor is \((\mathbb Z/2)^4\rtimes D_5\) of order 160, where \(D_5\) has order ten. Allowing local determinant \(-1\) gives order 640 since each of the two central sign matrices acts trivially by conjugation.

## Local purity bound

For either \(Y=X_0\) or \(Y=-X_0\), let \(d=\operatorname{dist}_F(X,(SO(5)\times SO(5))\cdot Y)\), with the group acting by conjugation on the two factors. Then
\[
45-\operatorname{tr}(C^2)\ \ge\ \sqrt{560/199}\,d-d^2\ \ge\ d-d^2.
\]
Both inequalities also hold for distance to the union of the two orbits. The strengthened bound gives strict purity loss for \(0<d<\sqrt{560/199}\). For \(\rho=C/25\) and \(\delta=d/25\), it reads \(9/125-\operatorname{tr}(\rho^2)\ge(\sqrt{560/199}/25)\delta-\delta^2\).

## Aligning the perturbation

The flat law fixes the diagonal of \(C\) at one and puts \(X\) in the 100-dimensional space \(L=\Lambda^2\mathbb R^5\otimes\Lambda^2\mathbb R^5\) by double polarization. In the sorted-pair rectangle basis each coefficient contributes four disjoint entries of equal magnitude. The complex partial transpose equals \(I-X\) by alternation in the second index pair. For a real symmetric matrix, real PSD implies complex PSD by splitting a complex vector into real and imaginary parts. Thus PPT and raw PSD give \(-I\preceq X\preceq I\). [Frozen complex partial-transpose identity](https://github.com/the-omega-institute/trureturing/blob/a8c5977ed0e9c4e9c0c22905e766f97bb4b060a0/D5/S3/Quantum/Entanglement/AbsolutePPT/RealProductFlatTranspose.lean#L101)

Compactness gives a closest orbit point. Conjugate by its inverse and write \(D=X-Y\) in those coordinates. Then \(\|D\|_F=d\), the rectangle coefficient vector \(\theta\) of \(D\) satisfies \(d^2=4\|\theta\|_2^2\), and \(V\theta=0\) by first variation. The rows of \(V\) are the coefficients of the twenty local skew commutators at \(Y\). Let \(P_\pm\) denote the \(\pm1\) spectral projectors of \(Y\), and let \(D_{\pm\pm}\) denote the corresponding compressions in orthonormal bases. The matrices \(A=-D_{++}\) and \(B=D_{--}\) are PSD by contraction.

Each rectangle is a pair of disjoint signed edges with opposite weights. The five rectangles cover the 20 off-diagonal cells, so \(Y^2=P_++P_-\) is the coordinate projector onto these cells. The signed fixture gives spectrum \(2^{[10]},1^{[5]},0^{[10]}\) for \(I+Y\), squared trace 45, and trace 25. Since \(D\) has zero coordinate diagonal, \(\operatorname{tr}(Y^2D)=0\), so \(\operatorname{tr}A=\operatorname{tr}B=t\). Let \(M\theta\) list the entries of both compressions in the unnormalized signed edge bases, whose vectors have squared norm two. Then \(\|A\|_F^2+\|B\|_F^2=\|M\theta\|_2^2/4\), and
\[
45-\operatorname{tr}(C^2)=-2\operatorname{tr}(YD)-d^2=4t-d^2.
\]
The pinned exact bound \(M^TM+V^TV\succeq2I\) gives \(d^2/8\le\|A\|_F^2+\|B\|_F^2\le2t^2\) and hence \(d-d^2\). Negating \(Y\) swaps the two signed compression maps and negates \(V\). The same argument applies to either sign.

### Sharpening the linear coefficient

In each sign sector, order the two edge modes of a rectangle consecutively. If the anchor coefficient on rectangle \(r\) in sorted orientation is \(y_r\in\{-1,1\}\), set \(a_r=-y_r\theta_r\) and \(S=\sum_r a_r\). For each of \(A\) and \(B\), the \(r\)-th diagonal block is \(a_r I_2\). Its two diagonal entries come from the same rectangle coefficient with signs fixed by the anchor. Its off-diagonal entry is zero because the potential connections between opposite edge supports share a row or column. Thus \(a_r\ge0\) and \(t=2S\).

For a PSD block matrix with diagonal blocks \(a_r I_2\), write a Gram factorization with blocks \(W_r\) satisfying \(W_r^TW_r=a_r I_2\). Then each cross block \(W_r^TW_s\) has operator norm at most \(\sqrt{a_ra_s}\) and squared Frobenius norm at most \(2a_ra_s\). Applying this to \(A\) and \(B\) gives \(\|A\|_F^2+\|B\|_F^2\le4S^2\).

Using the same actual signed Gram and readouts as #2480, exact rational elimination in the companion replay gives
\[
M^TM+2V^TV\succeq 16P+(7/3)(I-P),
\]
where \(P\) is the coefficient-space coordinate projector onto the five witness rectangles. In the orbit-normal directions \(V\theta=0\), this yields
\[
\|A\|_F^2+\|B\|_F^2
\ \ge\ \frac{7}{48}d^2+\frac{41}{12}\sum_r a_r^2
\ \ge\ \frac{7}{48}d^2+\frac{41}{60}S^2.
\]
Combining the upper and lower estimates gives \((7/48)d^2\le(199/60)S^2\). Substituting \(4t=8S\) proves the coefficient \(\sqrt{560/199}\).

### Asymptotic slope at small distances

The coefficient \(1\) in \(d-d^2\) can be increased uniformly. At the fixed coefficient \(1\), even the linear bound \(45-\operatorname{tr}(C^2)\ge d\) holds for \(0\le d\le\sqrt{560/199}-1\). Thus the quadratic subtraction and the radius \(1\) can both be improved in their respective settings.

For an upper bound on the best asymptotic linear coefficient, take
\[
H=-J_{01}\otimes J_{24}+J_{23}\otimes J_{14}
   -2J_{02}\otimes J_{12}+2J_{13}\otimes J_{12}
\]
at \(X_0\), and take \(-H\) at \(-X_0\). Write \(H_Y\) for the signed direction. The replay checks normality, \(\|H_Y\|_F^2=40\), and \(\operatorname{tr}(YH_Y)=-8\). It also checks that the signed compressions \(-(H_Y)_{++}\) and \((H_Y)_{--}\) each have two PSD \(2\times2\) blocks with diagonal one and off-diagonal entry of magnitude one, with zeros elsewhere.

The path \(X_s=Y+sH_Y-80s^2Y\) is feasible for \(0\le s\le1/16\). In \(I\mp X_s\), split off the kernel of \(I\mp Y\). Its diagonal block is at least \(80s^2 I\). The complementary block is at least \((1-s\sqrt{40})I\succeq I/2\), since \(80s^2\le1\). The cross block has operator norm at most \(s\sqrt{40}\), so the Schur correction is at most \(80s^2 I\). This proves positivity in both signs, and flatness follows from \(X_s\in L\).

The orbit is a compact embedded manifold, obtained from the rotation group modulo the stabilizer. Its tangent at \(Y\) is generated by the commutators. For a normal direction \(H_Y\), the distance along this path is \(s\|H_Y\|_F+o(s)\). Indeed, closest orbit points are \(O(s)\) from \(Y\), and the local graph over the tangent space makes every limit of their scaled displacements tangent. Orthogonality then gives the lower bound on distance to first order, and \(Y\) gives the matching upper bound. The deficit is \(16s+O(s^2)\), so the ratio of deficit to distance tends to \(8/\sqrt{10}\). The previously classified orbits are distinct and compact, so the same limit holds with distance to their union.

The best asymptotic slope is the same at both signs and belongs to \([\sqrt{560/199},8/\sqrt{10}]\). It equals the minimum of \(-2\operatorname{tr}(YK)\) over \(K\in L\) of unit Frobenius norm with \(K\) orbit-normal and \(-K_{++}\succeq0,\ K_{--}\succeq0\). The domain is compact and contains \(H_Y/\sqrt{40}\). Every aligned nonzero difference gives such a direction after normalization. Conversely, every direction in this domain is realized to first order by \(Y+sK-2s^2Y\) for sufficiently small \(s>0\), by the same Schur argument with \(\|K\|_F=1\). The minimum characterizes the sharp slope without evaluating it in closed form.

## Scope and replay

The full five-by-five PPT maximum stays in $[9/125,49/625]$ in trace-one units. The local estimate concerns distance to the union of the two signed packing orbits. By the flat partial-transpose identity, both packings have zero negativity. [Frozen PPT upper bound](https://github.com/the-omega-institute/trureturing/pull/42512)

Run the standard-library replay from the repository root. It evaluates the crossed contraction and checks two independent rational rotations, enumerates the signed stabilizer constraints, and verifies the signed compressions and their rational matrix inequality. It also checks positivity of the explicit path at two rational values. The Schur argument covers the full interval.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-ppt-signed-orbits.py
~~~
