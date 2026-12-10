# PPT purity with a degree-four block center

Let \(E=F=\mathbb R^5\). Assume \(C=C^{\mathsf T}\succeq0\) and
\((x\otimes y)^{\mathsf T}C(x\otimes y)=\|x\|^2\|y\|^2\) for all real \(x,y\).
For \(X=C-I_{25}\), double polarization gives \(X\in\Lambda^2E\otimes\Lambda^2F\).
In particular \(\operatorname{tr}C=25\) and \(C^\Gamma=I_{25}-X\) for complex
second-factor partial transpose. The additional PPT assumption is
\(C^\Gamma\succeq0\). Together with Gram positivity it gives \(-I\preceq X\preceq I\)
and \(\operatorname{tr} C^2=25+\|X\|_F^2\). The physical state \(C/25\) has purity
\(\operatorname{tr} C^2/625\) and zero negativity under PPT.

The support graph uses nonzero skew first-factor blocks as edges. The accepted
degree-three result applies when **some** orthonormal first-factor basis has
maximum degree at most three. Its maximal support templates are \(K_4\) with an
isolated vertex and \(K_{3,2}\) with one edge in the triple. The bound below
treats a different support template with a universal vertex and two possible
edges among its four leaves. [Accepted #2512](https://github.com/the-omega-institute/trureturing-experiments/pull/2512)

## Four leaves with a matching

In some first-factor basis, label the center \(0\), set \(X_{0i}=A_i\) for
\(1\le i\le4\), and allow only \(B=X_{12}\) and \(D=X_{34}\) among the leaves.
The skew matrices \(A_i,B,D\) are unrestricted in rank and may vanish. For
\(H=B,D\) define
\[
 Q_H=I+H^2,\qquad M_H=\sum_{i\in I_H}A_iQ_H^\dagger A_i^{\mathsf T},
 \qquad I_B=\{1,2\},\quad I_D=\{3,4\},
\]
where \(\dagger\) denotes the Moore–Penrose inverse. Let \(q_{H,\alpha}\) be the
eigenvalues of \(Q_H\), with the entries of each \(A_i\) below taken in the
corresponding orthonormal eigenbasis. Then
\[
\begin{split}
 M_B+M_D&\preceq I,\\
 45-\operatorname{tr}C^2
 &=2\sum_{H=B,D}\left[
  \operatorname{tr}\!\big(Q_H(I-M_H)\big)
  +\sum_{i\in I_H}
   \sum_{\substack{\alpha<\beta\\q_{H,\alpha}q_{H,\beta}>0}}
   \frac{(q_{H,\alpha}-q_{H,\beta})^2}{q_{H,\alpha}q_{H,\beta}}
   |(A_i)_{\alpha\beta}|^2
 \right].
\end{split}
\tag{1}
\]
All deficit terms are nonnegative. In fact,
\[
\operatorname{tr}C^2\le 43+\frac{4}{3\sqrt3}<44 .
\tag{2}
\]

To prove (1), write \(X=\left(\begin{smallmatrix}0&U\\ U^{\mathsf T}&T\end{smallmatrix}\right)\)
with \(U=(A_1,A_2,A_3,A_4)\). The leaf compression \(T\) is the direct sum of
the symmetric dilations of \(B,D\). Thus \(I-T^2=\operatorname{diag}(Q_B,Q_B,Q_D,Q_D)\).
For a vector in \(\ker(I\pm T)\), the vector extended by zero at the center
has zero quadratic form in the PSD matrix \(I\pm X\), so \(U\) kills it.
Their sum is \(\ker(I-T^2)\). Consequently \(A_i\) kills \(\ker Q_H\) for
\(i\in I_H\), and skewness also puts its range in \(\operatorname{im}Q_H\).
Restrict the two leaf Schur complements to the positive subspace of
\(I-T^2\). Averaging them gives \(U(I-T^2)^\dagger U^{\mathsf T}\preceq I\)
because \(((I+T)^{-1}+(I-T)^{-1})/2=(I-T^2)^{-1}\) there.

In \(\operatorname{tr}(Q_H M_H)\), the two entries of \(A_i\) on
\(\{\alpha,\beta\}\) have joint weight \(q_{H,\alpha}/q_{H,\beta}
+q_{H,\beta}/q_{H,\alpha}\). Subtracting their Frobenius weight of two gives
the summand of (1). Also \(\operatorname{tr}Q_H=5-\|H\|_F^2\) and
\(\|X\|_F^2=2(\|B\|_F^2+\|D\|_F^2+\sum_i\|A_i\|_F^2)\).

Let \(q_H\) denote the second largest eigenvalue of \(Q_H\). The spectrum is
\((1,q_H,q_H,r_H,r_H)\) by the normal form of a real skew matrix. Let
\(\delta=\min(q_B,q_D)\) and write \(R\) for the sum of the two trace terms in (1).
The top-three spectral subspaces have a common unit vector \(v\). As
\(Q_H\succeq\delta vv^{\mathsf T}\), the bound \(M_B+M_D\preceq I\) yields
\(R\ge\delta\).

For the matrix \(H\) with \(q_H=\delta\), take a unit eigenvector \(u\) at
eigenvalue one and put \(m=u^{\mathsf T}M_Hu\). Its trace term alone gives
\(R\ge1-m\). In the pairing loss, keep the pairs containing \(u\). Every
positive transverse eigenvalue is at most \(\delta\), so the pairing loss is at
least \(km\), where \(k=(1-\delta)^2\). At \(\delta=0\) the incident skew
blocks vanish and \(m=0\). At \(\delta=1\), the pairing loss is nonnegative
and \(k=0\).

Weight the two bounds on \(R\) by \(1-k\) and \(k\). The total deficit in (1)
divided by two is at least
\[
 R+km\ge(1-k)\delta+k=\delta+(1-\delta)^3
   \ge 1-\frac{2}{3\sqrt3}.
\]
The last inequality follows by factoring
\(z^3-z+2/(3\sqrt3)=(z-1/\sqrt3)^2(z+2/\sqrt3)\) at \(z=1-\delta\).
Doubling the deficit proves (2).
The best constant for the matching pattern remains open here.

## A path and an isolated leaf

Suppose the only allowed leaf edges are (12) and (23). Set (B=X_{12}) and (D=X_{23}). Compressing \(I-X^2\succeq0\) to row 2 gives
\[
P+R+A_2A_2^T\preceq I_5,\qquad P=BB^T,\quad R=DD^T.
\]
The skew normal form gives eigenvalues \(p,p,p',p',0\) of \(P\), with \(p\ge p'\ge0\), and \(r,r,r',r',0\) of \(R\). Choose a two-dimensional top spectral subspace of \(P\) and a four-dimensional subspace of \(R\) with eigenvalues at least \(r'\). They meet in a unit vector, giving \(p+r'\le1\). Exchanging the roles gives \(p'+r\le1\). This reasoning continues to apply when singular values vanish or coincide. Hence
\[
\|B\|_F^2+\|D\|_F^2=2(p+p'+r+r')\le4.
\tag{2}
\]
\[
\frac{43-\operatorname{tr}C^2}{2}
=\operatorname{tr}(I-UU^T)+4-\|B\|_F^2-\|D\|_F^2\ge0 .
\]
The center compression of \(I-X^2\) gives \(UU^T\preceq I\). The same support bound holds for physical purity after dividing by 625.

If equality holds, \(UU^T=I_5\) and \(\|B\|_F^2+\|D\|_F^2=4\). The top diagonal block of \(I-X^2\) is zero, so its off-diagonal block \(-UT\) must vanish by PSD. Columns 1 and 3 of \(UT\) give \(A_2B=A_2D=0\). A nonzero real skew \(A_2\) has rank at least two, so both ranges \(\operatorname{im}B,\operatorname{im}D\) would lie in \(\ker A_2\) of dimension at most three. That would give \(\operatorname{rank}(P+R)\le3\) and \(\operatorname{tr}(P+R)\le3\), contrary to equality in (2).

### Sharpness and the six-edge class

Set
\[
B=J_{01},\quad D=J_{23},\quad
A_1=J_{24}/\sqrt2,\quad A_2=0,\quad
A_3=J_{04}/\sqrt2,\quad A_4=J_{13}+J_{02}/\sqrt2.
\]
The three half-weight planes 24, 04 and 02 sum to the projection onto coordinates 0, 2 and 4 in \(UU^T\). The unit plane 13 supplies the complementary projection, so \(UU^T=I_5\). The leaf dilation has \(T^3=T\) because its two edge planes are disjoint and unit. Also \(UT=0\) by the displayed block supports. Thus \(X_*^2=\operatorname{diag}(I_5,U^TU+T^2)\) is a projection: \(U^TU\) and \(T^2\) are orthogonal projections with orthogonal ranges. This proves the contraction and gives \(\operatorname{tr}X_*^2=18\). Equivalently \(X_*^3=X_*\), with sign multiplicities nine and zero multiplicity seven by trace zero.

Let \(H\) have only first-factor edge 02, with block \(J_{01}\), and its transpose. Then \(\|H\|_{\rm op}=1\), \(\|H\|_F^2=4\), and \(\langle H,X_*\rangle_F=0\). For every real \(t>0\) set \(X_t=(X_*+tH)/(1+t)\). The triangle inequality proves \(\|X_t\|_{\rm op}\le1\), and all six required blocks are nonzero. Its raw purity is exactly \(25+(18+4t^2)/(1+t)^2\), converging to 43 as \(t\downarrow0\). Thus strictness at every point of the exact-support stratum does not provide a uniform improvement below 43 on that stratum.

### Allowing the union of the edges

A model with either of the two stated leaf templates has raw purity at most
\(43+4/(3\sqrt3)\). Allowing each edge in their union gives the additional leaf
edge pattern \(12,23,34\). This larger graph allows the five cyclic rectangles.
With indices modulo five they use
\(J_{i,i+1}\otimes J_{2i,2i+1}\) for \(0\le i<5\). The supports are disjoint,
so their sum is a contraction of squared Frobenius norm 20 and gives raw
purity 45 in the union support. The replay checks this distinction.

### Positivity and finite real calibration

The proof uses PPT in addition to PSD and exact real product flatness. For example, the triangle operator \(Y=\sum_{0\le i<j\le2} J_{ij}\otimes J_{ij}\) has diagonal-cell compression the three-vertex all-positive adjacency matrix, with eigenvalues 2 and -1 (twice). The off-diagonal exchanged pairs have eigenvalues \(\pm1\), with zeros elsewhere. Add \(tZ\), where \(Z\) has unit skew blocks \(J_{01}\) on 03,04,23, and divide by \(1+3t\). For \(0<t<1/3\), \(I+(Y+tZ)/(1+3t)\) is PSD by \(Y\succeq-I\) and \(\|Z\|\le3\). Its partial transpose is NPT by the all-ones unit direction in the triangle diagonal cells, whose centered Rayleigh quotient is \(2/(1+3t)>1\). This exact-support example distinguishes the premises.

For a near-flat trace-25 real symmetric PSD and PPT Gram, use the accepted #2505 decomposition \(C=I+V+X\), with \(V=(C+C^\Gamma)/2-I\) and \(X=(C-C^\Gamma)/2\). If \(\|V\|_{\rm op}\le\eta\) and \(\|V\|_F\le\xi\), then \(X/(1+\eta)\) is an exact centered contraction. If the odd part itself has the same support template, scaling preserves that premise and orthogonal parity gives
\[
\operatorname{tr}C^2\le 25+18(1+\eta)^2+\xi^2.
\]
For the source's 225 unit settings with raw common absolute error \(\epsilon\), take \(\eta=81\epsilon\), \(\xi=85\epsilon\). In particular \(\epsilon\le1/2000\) gives the exact bound \(177957323/4000000<45\). This extension requires actual PPT and the exact support of the odd part. The finite real readouts alone control the even part. The signed phase interval of #2524 can separately certify PPT if its spectral lower endpoint is nonnegative.

## Three independent leaves

Suppose a first-factor basis has a universal vertex and three other vertices
are pairwise nonadjacent. Group the two remaining vertices first, so that
\(X=\left(\begin{smallmatrix}T&Y\\Y^{\mathsf T}&0\end{smallmatrix}\right)\)
with \(T\) the symmetric dilation of their mutual skew block \(B\).
The Schur complements give \(L=I_{10}-YY^{\mathsf T}\succeq\pm T\).
Taking each diagonal entry of \(L\) in an eigenbasis of \(T\) yields
\(\operatorname{tr}L\ge\operatorname{tr}|T|=2\|B\|_*\), where \(\|\cdot\|_*\)
is the nuclear norm. Therefore
\[
45-\operatorname{tr}C^2=2\operatorname{tr}L-2\|B\|_F^2
\ \ge\ 4\|B\|_*-2\|B\|_F^2\ \ge\ 2\|B\|_* .
\tag{3}
\]
The last step uses the contraction bound on each singular value of \(B\).
The universal vertex forces \(B\ne0\), so this excludes raw purity 45.

## Sharp bound for the isolated four-leaf star

If there are no leaf edges, \(X\) is a symmetric dilation of the \(5\times20\)
block row \(U\). Its nonzero eigenvalues are \(\pm\sigma_j(U)\). Then
\(\operatorname{tr} C^2=25+2\operatorname{tr}(UU^{\mathsf T})\le35\), with
equality precisely when \(UU^{\mathsf T}=I_5\). In this special support pattern
Gram positivity already implies PPT by spectral symmetry.

Use \(J_{ab}=f_af_b^{\mathsf T}-f_bf_a^{\mathsf T}\) on the second factor and set
\[
(A_1,A_2,A_3,A_4)=(J_{01}/\sqrt2,\ J_{12}/\sqrt2,\ J_{20}/\sqrt2,\ J_{34}).
\]
The first three squared contributions sum to the projection onto
\(\operatorname{span}(f_0,f_1,f_2)\), and the fourth contributes the complementary
two-plane projection. The raw Grams \(I\pm X\) have spectrum
\(2^{[5]},1^{[15]},0^{[5]}\). The physical purity is \(35/625=7/125\).

For this example, contraction of the first two indices defines a map
\(\Phi_X:\Lambda^2E\to\Lambda^2F\) with
\(\ker\Phi_X=\Lambda^2(e_0^\perp)\), since the four outgoing blocks are
linearly independent. For any orthonormal basis, choose a basis vector \(x\)
with \(\langle e_0,x\rangle\ne0\). For every other basis vector \(y\), the
contraction of \(x\wedge y\) by \(e_0\) is
\(\langle e_0,x\rangle y-\langle e_0,y\rangle x\ne0\).
Thus \(\Phi_X(x\wedge y)\ne0\) and \(x\) has degree four in every such choice
of basis. The individual degrees can change. For instance rotating in the
\((e_0,e_1)\) plane with cosine \(3/5\) and sine \(4/5\) changes
\((4,1,1,1,1)\) to \((4,4,2,2,2)\).

For \(X=\sum_j L_j\otimes R_j\), the degree-five crossed trace from #2496 is
\[
\mathcal F(X)=\sum_{j_0,\ldots,j_4}
\operatorname{tr}(L_{j_0}L_{j_1}L_{j_2}L_{j_3}L_{j_4})\,
\operatorname{tr}(R_{j_0}R_{j_2}R_{j_4}R_{j_1}R_{j_3}).
\]
This invariant is zero on the star. Each term
contains a first-factor trace of a length-five word of edge matrices. Every
factor in the word exchanges the two sides of the bipartition, so the word
has zero diagonal. Local orthogonal invariance gives the same value in the
rotated basis. More generally a fixed-basis degree-four observation gives no
orbit test. For any nonzero centered tensor, the full graph occurs on an
open dense set of first-factor bases. For each pair of slots, its squared
block norm is a nonzero real analytic function on the connected group
\(SO(5)\). It is nonzero somewhere because a nonzero block can be moved to
that pair of slots by an oriented permutation. The finitely many zero sets
have empty interior. [Accepted #2496](https://github.com/the-omega-institute/trureturing-experiments/pull/2496)

An intrinsic sufficient test for degree four in every first-factor basis is
\(\operatorname{rank}\Phi_X\ge8\). The #2512 templates have at most seven edges,
so a degree-at-most-three basis would span the image of \(\Phi_X\) by at most
seven blocks.

The hypotheses of (2) and (3) each ask for existence of an orthonormal
first-factor basis of the prescribed form. They also give second-factor
versions by exchanging the roles of the factors. A degree-four vertex with
an unrestricted leaf graph remains outside these two bounds. Neither
estimate settles whether the full PPT class has additional raw-purity-45
orbits.

## Exact replay

The replay verifies the matching identities at regular and singular leaf weights, the sharp isolated-star fixture, and the path sharpness and exact-support family. It also checks positivity of the displayed finite examples.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-ppt-degree-four.py
~~~
