# Rational label counts for isotropic planar reset endpoints

At the boundary, let \(p_j>0\), \(j=0,1,2\), sum to one. Let \(A_j,B_j\) be arbitrary qubit CPTP maps with both standalone averages equal to the completely depolarizing map \(\mathcal D\). Suppose the matched average \(\sum_jp_j B_j\circ A_j\) is the unital map with Bloch transfer \(R\Pi/2\), where \(\Pi=\operatorname{diag}(1,1,0)\) and \(R\) is the positive quarter turn about \(Z\).

Every solution has \(p_j=1/3\). Its branches are unital and, for a common unit midpoint vector \(b\), their Bloch matrices have the form
\[
 M_j=b a_j^{\mathsf T},\qquad N_j=(Ra_j)b^{\mathsf T},
\]
where \(a_j\) are planar unit vectors with \(a_i\cdot a_j=-1/2\) for \(i\ne j\). Each stage contains an irrational Pauli-transfer entry in the fixed Pauli coordinates, even if the allowed probabilities and the other stage start out as arbitrary reals. Three labels attain the boundary over \(\mathbb Q(\sqrt{3})\) in Pauli coordinates. Four labels attain it over \(\mathbb Q\).

## The zero Choi eigenvalue forces unital branches

Undo \(R\) on the output, writing \(B_j\) for the de-rotated second branch until the end of the proof. With the output first and \(|K\rangle=(K\otimes I)(|00\rangle+|11\rangle)/\sqrt{2}\), use the normalized Choi matrix \(J(T)\). The target \(J\) has Bell weights \((1/2,1/4,1/4,0)\) at \(I,X,Y,Z\). Put \(z=-i Z\) and define
\[
 X_j=4p_jJ(A_j),\qquad Y_j=4p_jJ(B_j^\dagger\circ\operatorname{Ad}_z).
\]
The symbol \(\dagger\) on a map denotes the Hilbert–Schmidt adjoint, and \(\operatorname{Ad}_z\) is unitary conjugation. The two resets give \(\sum X_j=\sum Y_j=I_4\) and each pair has common trace \(4p_j\). A Kraus pair \(K,L\) of \(A_j,B_j\) contributes a nonnegative squared overlap of \(|LK\rangle\) with \(|z\rangle\) to the target's zero Bell weight. Each overlap vanishes. Equivalently \(\langle L^\dagger z|K\rangle=0\), so \(X_jY_j=0\).

For a Choi matrix \(H\) define its spin flip \(\widetilde H=(\sigma_y\otimes\sigma_y)\bar H(\sigma_y\otimes\sigma_y)\), where the bar is entrywise conjugation. It preserves positivity, reverses each single-qubit Pauli term, and preserves the two-qubit correlations. The input marginal of \(J(A_j)\) is \(I/2\) by trace preservation. The output marginal of \(J(B_j^\dagger\circ\operatorname{Ad}_z)\) is \(I/2\) by unitality of that adjoint composition. Thus \(X_j-\widetilde X_j\) has only an output single-qubit term and \(\operatorname{tr}[(X_j-\widetilde X_j)Y_j]=0\). Positivity and \(\operatorname{tr}(X_jY_j)=0\) give \(\widetilde X_jY_j=0\). A nonzero traceless Hermitian qubit term tensored with \(I\) is invertible. Since \(Y_j\ne 0\), \(X_j=\widetilde X_j\), making \(A_j\) unital. Applying the same reasoning to \(Y_j-\widetilde Y_j\), now using the input marginal of \(X_j\), gives \(Y_j=\widetilde Y_j\). The adjoint composition is then trace preserving, so \(B_j\) is unital.

The spin flip is conjugation in the orthonormal matrix basis \(1=I,\ x=-iX,\ y=-iY,\ z=-iZ\) up to an irrelevant global antiunitary phase. In this basis the six Choi matrices are real symmetric. The real coordinate space is the quaternions with their usual multiplication. A real unit vector represents a unitary. From a unit eigenvector \(q\) of \(X_j\) and \(r\) of \(Y_j\), the matched composite unitary has quaternion \(z r^*q\), where \(r^*\) is quaternion conjugation. The orthogonality \(X_jY_j=0\) makes \(r^*q\) purely imaginary. Multiplication on the left by \(z\) is orthogonal and maps the imaginary space onto the Choi support of the target. On the imaginary space the covariance of \(r^*q\) therefore needs eigenvalues \(1/2,1/4,1/4\). If the chosen Choi eigenvalues in \(X_j,Y_j\) are \(\xi,\upsilon\), the weight of this vector in the covariance is \(\xi\upsilon/(4t_j)\), where \(t_j=\operatorname{tr}X_j=\operatorname{tr}Y_j=4p_j\).

## Common reducing subspaces

The following argument applies to any real symmetric positive semidefinite \(X_j,Y_j\) on a four-dimensional space with both triples summing to identity and \(X_jY_j=0\). All six matrices have eigenvalues in \([0,1]\).

An eigenspace of \(Y_i\) at eigenvalue one reduces all six matrices. For a vector \(v\) in that eigenspace, \(Y_jv=Y_kv=X_iv=0\) for the other indices \(j,k\), and \(X_jv+X_kv=v\). Both \(Y_j\) and \(Y_k\) kill \(X_jv\), by orthogonality and this last equality. Thus \(X_jv\), and likewise \(X_kv\), remains in the eigenspace. There they sum to identity and can be diagonalized together. The same reasoning interchanges \(X,Y\). Peel off the resulting common orthogonal lines until the remaining space has no eigenvalue one in either triple. On each removed line at least one triple is deterministic, with the other triple supported on its other two labels.

On the remaining space, any two \(X\) supports span because the sum of the two is \(I-X_k>0\). They have zero intersection because a vector in both supports is killed by the corresponding two \(Y\)'s, which would make it a unit eigenvector of \(Y_k\). The same holds for \(Y\). Consequently the remaining dimension is even and every member of each triple has rank half that dimension. Dimension two is already a common plane. In dimension four, write \(X_j=F_jF_j^{\mathsf T}\) with two independent columns per \(F_j\). Let \(F=[F_0\ F_1]\) and \(F^{-1}F_2=\binom{C}{D}\). The pairwise complementarity of the \(X\) supports makes \(F,C,D\) invertible. Set \(P=C^{\mathsf T}C,\ Q=D^{\mathsf T}D,\ W=(I+P+Q)^{-1}\). The identity \(\sum X_j=I\) gives
\[
 G=F^{\mathsf T}F
   =I-\binom CD W \begin{pmatrix} C^{\mathsf T}&D^{\mathsf T}\end{pmatrix}.
\]
The matrices \(\widehat Y_j=F^{\mathsf T}Y_jF\) sum to \(G\). The first block row and column of \(\widehat Y_0\) and the second block row and column of \(\widehat Y_1\) vanish. Hence the off-diagonal block of \(\widehat Y_2\) is \(-CWD^{\mathsf T}\), and \(\widehat Y_2\binom CD=0\). Its upper diagonal block is \(CWQ C^{-1}\) and its lower diagonal block is \(DWP D^{-1}\). Symmetry of the upper block gives \(PWQ=QWP\). Substituting \(Q=W^{-1}-I-P\) yields \(PW=WP\) and then \(PQ=QP\).

Choose an orthogonal rotation of the columns of \(F_2\) to diagonalize \(P,Q\) together. Separate orthogonal rotations of the columns of \(F_0,F_1\) now make \(C,D\) positive diagonal. In these coordinates the pairs of equal-index columns from \(F_0,F_1\) span two orthogonal planes, by \(G\). Each \(X_j\) preserves the planes, since its two columns lie separately in them. The congruences \(\widehat Y_j\) have no cross terms between the planes, by the block formula for \(\widehat Y_2\) and by the sum and support identities for the other two. Thus the planes also reduce every \(Y_j\). The possible full decompositions are two such planes, one such plane and two peeled lines, or four peeled lines.

## The cases containing a plane

In each plane remaining after the peeling step, all three \(X_j\) supports are distinct lines. The corresponding \(Y_j\) support is the orthogonal line. Write \(X_j|_{\mathrm{plane}}=a_j'P_j\) and \(Y_j|_{\mathrm{plane}}=c_j'(I-P_j)\) for rank-one projections \(P_j\). Both trace sums are two. The reset implies \(\sum_j(a_j'-c_j')P_j=0\). The three distinct rank-one projections are independent as real symmetric \(2\times 2\) matrices. They are points on a circle in the trace-one affine plane, and three distinct points of a circle are affinely independent. Therefore \(a_j'=c_j'\), and each is strictly between zero and one.

Pair the two peeled lines, when present, into the complementary plane. On any such orthogonal decomposition into planes the traces within each plane agree between the triples for each label. This follows from the preceding result on the regular plane or planes and equality of total traces. Write the two traces at label \(j\) as \(\alpha_j,\beta_j\), with \(t_j=\alpha_j+\beta_j\).

For any orthogonal quaternion planes, write them as \(u\operatorname{span}\{1,n\}\) and \(u\operatorname{span}\{m,nm\}\) for a unit \(u\) and orthogonal imaginary units \(n,m\). For \(q,r\) in the same plane and orthogonal, \(r^*q\) lies on the \(n\)-axis. For \(q,r\) in different planes it lies in the perpendicular imaginary plane. It follows that \(n\) is a covariance eigenvector with eigenvalue
\[
 \lambda_n=\sum_j\frac{\alpha_j^2+\beta_j^2}{4(\alpha_j+\beta_j)}
 =\frac12+\sum_j\frac{(\alpha_j-\beta_j)^2}{8(\alpha_j+\beta_j)}.
\]
The target eigenvalues force equality, so \(\alpha_j=\beta_j\) for every \(j\). If one plane consists of peeled lines, at least one label has trace at least one in one of the triples on that plane, by the deterministic property. Its trace in the regular plane is strictly less than one. This rules out the mixed case. With two regular planes, \(X_j\) and \(Y_j\) each have two equal positive eigenvalues at every label.

## The case of four common lines

Use a common orthonormal quaternion basis \(q_0,\ldots,q_3\). Common left multiplication by \(q_0^*\) leaves \(q_k^*q_h\) unchanged and turns the basis into \(1\) and an orthonormal imaginary triple. The three imaginary axes correspond to the three perfect matchings \(\sigma\) of the four lines. Each matched unordered pair contributes on its axis, independently of signs and orientation.

Write the diagonal entries in each column as probability vectors \(f_h,g_h\) on the three labels. They have disjoint supports and at least one of the two is deterministic. Write \(f_{jh}=(f_h)_j\) and similarly for \(g\). For each label the trace balance is \(t_j=\sum_h f_{jh}=\sum_h g_{jh}>0\). The covariance is diagonal on the matching axes, with
\[
4\lambda_\sigma=\sum_{j,h} f_{jh}g_{j,\sigma(h)}/t_j.
\]
We show that some eigenvalue vanishes or some eigenvalue exceeds \(1/2\).

In each column fix one deterministic side and its label, choosing either side if both are deterministic. The other side has a split between the remaining two labels. In the cube of four split coordinates, the feasible set consists of the points with trace balance. It has a vertex because it is nonempty and compact. Every vertex is binary. In fact, each split coordinate has coefficients \(+1,-1\) in two label balance equations. In the multigraph of fractional coordinates each incident vertex has degree at least two because the constant and all binary contributions to that balance equation are integers. A cycle, including a pair of parallel edges, would allow a small signed change in both directions along the cycle. This contradicts extremality.

At a binary balanced vertex draw one arrow per column, from its \(f\)-label to its \(g\)-label. There are four arrows, no loops, and the indegree and outdegree at each label agree. Subtract directed cycles until the graph is empty. Each cycle has length two or three and a three-cycle would leave one unbalanced arrow. The four arrows thus form two pairs of opposite arrows. Starting at this vertex, any feasible point is obtained by four switches of size in \([0,1]\). Each column can change just its unfixed label to the third label. Regard the change in \(f-g\) as a flow from the old to the new label for a change in \(f\), and from the new to the old label for a change in \(g\). The four switch flows sum to a nonnegative circulation because the vertex and the point both obey trace balance. Every positive-flow edge belongs to a directed cycle of positive-flow edges. This follows by successively subtracting the minimum flow around a simple directed cycle.

If the two pairs use the same two labels \(A,B\), pair the two \(A\to B\) columns together and the two \(B\to A\) columns together. Only the third label \(C\) can contribute to the axis of this matching. A positive contribution requires both switches in one of the two pairs, one putting mass at \(C\) on the \(f\) side and the other on the \(g\) side. For the \(A\to B\) columns these flows are \(A\to C\) and \(C\to B\), and for the \(B\to A\) columns they are \(B\to C\) and \(C\to A\). Balance requires the two opposite flows from the other pair of columns, with equal amounts on opposite flows. Pairing the initial opposite arrows with equal switches now gives a perfect matching \(\sigma\) with \(g_{\sigma(h)}=f_h\) for every column \(h\).

If the pairs use distinct edges \(A\rightleftarrows B\) and \(A\rightleftarrows C\), pair \(A\to B\) with \(A\to C\) and \(B\to A\) with \(C\to A\). Its axis is zero when every positive switch fixes the center \(A\). In that event the pair with \(A\) at the tail still has both tails at \(A\) and both heads off \(A\), and the pair with \(A\) at the head still has both heads at \(A\) and both tails off \(A\). A switch fixing a leaf comes in opposite directions on the edge joining \(A\) to the other leaf. For example \(A\to C\) is available only in the column \(A\to B\) with \(B\) fixed. It cannot be part of a directed triangle. A triangle would also use \(B\to A\) from the column \(C\to A\) with \(C\) fixed. Its third edge \(C\to B\) is available only from one of those two columns with \(A\) fixed, which is incompatible with its already specified fixed leaf. Reversing all initial arrows and interchanging \(B,C\) covers the other three switch directions involving \(A\). Thus every positive leaf-fixed switch is paired with an equal opposite switch in its own pair of initial opposite arrows. If such a switch occurs, both columns in that pair are leaf-fixed. In the other pair any center-fixed switches must then balance within the pair, so they either both occur in equal amounts or are both zero. On each pair the final columns are therefore exact reversals. This yields a matching \(\sigma\) with \(g_{\sigma(h)}=f_h\) again.

It remains to bound the covariance when a matching \(\sigma\) reverses both pairs of columns. For each pair \(S\), let \(m_{j,S}=\sum_{h\in S}f_{jh}\). Reversal gives \(f_{jh}f_{j,\sigma(h)}=0\), so for the two pairs \(S,T\) we have
\[
\lambda_\sigma=\sum_j\frac{m_{j,S}^2+m_{j,T}^2}{4t_j}
=\frac12+\sum_j\frac{(m_{j,S}-m_{j,T})^2}{8t_j}.
\]
Here \(\sum_j t_j=4\). Each pair has \(m_{j,S}=1\) at some deterministic label, since one \(f\)-column in the pair is deterministic and the opposite \(f\)-column has disjoint support. If the same deterministic label can be chosen on both pairs, pair the two \(f\)-columns supported on that label with one another and pair the other two together. This gives a zero axis. Otherwise choose the distinct deterministic labels. Equality in the displayed bound would give mass one on both of those labels in each pair, leaving trace zero for the third. Positive traces exclude equality. The spectrum of the four-line covariance thus has a zero eigenvalue or an eigenvalue strictly larger than \(1/2\). Either excludes the target spectrum \((1/2,1/4,1/4)\).

## Trine rigidity and exact witnesses

We are left with two equal Choi eigenvalues in each stage at every label. This means a half-and-half mixture of two orthogonal unitary conjugations. Their relative unitary is traceless and induces a Bloch half turn. The half-and-half mixture thus has rank-one Bloch transfer with singular value one. Write the first branch as \(b_ja_j^{\mathsf T}\) for unit vectors. With \(N_j\) denoting the de-rotated second Bloch transfer, the endpoint gives
\[
 1=\sum_jp_j\,a_j^{\mathsf T}\Pi N_j b_j.
\]
All summands before weighting are at most one. Saturation at every label gives \(a_j\) planar and \(N_j b_j=a_j\). Since \(N_j\) is also rank one with singular value one, \(N_j=a_jb_j^{\mathsf T}\).

The endpoint implies that the \(a_j\) span the plane. Their relation space is one-dimensional. The reset \(\sum_jp_j b_ja_j^{\mathsf T}=0\) puts each coordinate row of the matrix with columns \(p_j b_j\) in that relation space. This matrix has rank one. Absorbing each sign into \(a_j\) gives a common unit \(b\), and \(\sum_jp_j a_j=0\). The planar matrix \(V\) with columns \(\sqrt{2p_j}\,a_j\) has orthonormal rows from the endpoint, and its unit null vector is \(s=(\sqrt{p_j})_j\). Hence \(V^{\mathsf T}V=I-ss^{\mathsf T}\). Its diagonal gives \(p_j=1/3\), and off-diagonal entries give \(a_i\cdot a_j=-1/2\).

Choose a coordinate \(k\) with \(b_k\ne0\). If all \(M_j=b a_j^{\mathsf T}\) were rational, two planar \(k\)-rows would have common positive rational squared length \(d=b_k^2\) and rational dot product \(-d/2\). Their determinant has magnitude \(\sqrt{3}\,d/2\), which is irrational. The second-stage de-rotated matrices are the transposes of the first, so the same obstruction holds. Restoring \(R\) preserves rationality since \(R\) and \(R^{-1}\) are rational. Rationality here is entrywise in fixed Pauli-transfer coordinates, equivalently over \(\mathbb Q(i)\) for the Choi or matrix-unit coordinates.

To attain the boundary with exact algebraic coefficients, take \(b=e_z\) and use the axes
\[
 (1,0,0),\quad (-1/2,\sqrt{3}/2,0),\quad (-1/2,-\sqrt{3}/2,0)
\]
with uniform weights. For each \(a\), \(A\) measures \((I\pm a\cdot\sigma)/2\) and prepares \((I\pm Z)/2\) with matched signs. \(B\) measures \((I\pm Z)/2\) and prepares \((I\pm (Ra)\cdot\sigma)/2\). This gives CPTP branches with exactly specified measurement and state matrices. The axes average to zero and their second moment is \(\Pi/2\). The same recipe with the four axes \(\pm e_x,\pm e_y\) and uniform weights has rational states and maps and the same reset and endpoint moments. Fewer than three labels could be split into three positive labels by duplicating branches, contrary to the three distinct axes forced above. The exact minimum at the boundary is therefore three for algebraic data and four for rational data.

## Rational targets below the boundary

The [fixed-probability simulator](ch39-planar-midpoint-memory.md) allows one label at \(\eta=0\), two for \(0<\eta\le1/4\), and rules out two above \(1/4\), even with nonunital CPTP branches. In the binary range use the opposite transfers \(\pm\Pi/2\) and \(\pm 2\eta R\Pi\) with equal weights. The Pauli inequalities make them CPTP, both averages vanish, and the matched transfer is \(\eta R\Pi\). All entries are rational for rational \(\eta\).

For rational \(1/4<\eta<1/2\), choose rational \(h,s>0\) on the unit circle with \(1/2<h<1-\eta\). For an explicit choice take \(n=\lfloor 4/(1/2-\eta)\rfloor+1\) and \(q=\lfloor n/\sqrt3\rfloor/n\). The integer in the numerator is the integer square root of \(\lfloor n^2/3\rfloor\). Set \(h=(1-q^2)/(1+q^2)\) and \(s=2q/(1+q^2)\). The first function has derivative of magnitude at most four on \([0,1]\), so \(1/2<h<1/2+4/n<1-\eta\).

Take unit axes \(a_0=(1,0,0)\) and \(a_\pm=(-h,\pm s,0)\), with probabilities \(h/(1+h)\) and \(1/[2(1+h)]\) twice. Their first moment vanishes and their second moment is \(\operatorname{diag}(h,1-h,0)\). Put \(b=e_z\) and \(C=\operatorname{diag}(\eta/h,\eta/(1-h),0)\). In the first stage measure \(a_j\) and prepare the matching-sign state along \(b\). In the second stage measure \(b\) and prepare the matching-sign state with Bloch vector \(RCa_j\). The vector has length at most one. Positive qubit effects followed by positive preparations give CPTP branches. Both standalone averages vanish on the Bloch vector, and the matched linear part is \(RC\operatorname{diag}(h,1-h,0)=\eta R\Pi\).

The minimum numbers of rational labels are therefore one at zero, two on \((0,1/4]\), three on \((1/4,1/2)\), and four at \(1/2\). The coefficients and rationality claim use the stated Pauli frame. Unitary conjugations with rational Pauli-transfer matrices preserve the conclusion.

Run from the repository root.

    python3 -IBS experiments/ch39-omega-research/replay/ch39-rational-planar-labels.py
