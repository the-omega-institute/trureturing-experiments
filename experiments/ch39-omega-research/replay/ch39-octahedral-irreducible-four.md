# Finite octahedral gates on a qubit and an irreducible four-cell

Let \(A=\mathbb C^2\), \(B=\mathbb C^4\), and \(K\leq\mathrm{PU}(A)\times\mathrm{PU}(B)\) be finite. Suppose its first projection is octahedral, \(G\simeq S_4\), and its second projection is irreducible on \(B\). Irreducibility and commutation can be tested with any unitary lifts. Set
\[
N=\ker(K\to G),\qquad Q=\operatorname{End}(B)^N,\qquad D=\operatorname{End}(A\otimes B)^K .
\]
The center ranks in the table refer to the actions on the eight-dimensional tensor carrier. Every row occurs.

| Kernel fixed algebra \(Q\) | Condition on the quotient action | Full joint algebra \(D\) | Center ranks |
| --- | --- | --- | --- |
| \(\mathbb C\) | all | \(\mathbb C\) | \(8\) |
| \(\mathbb C^2\) | all | \(\mathbb C\) | \(8\) |
| \(\mathbb C^4\) | all | \(\mathbb C\) | \(8\) |
| \(M_2(\mathbb C)\) | nonfaithful on \(Q\) | \(\mathbb C\) | \(8\) |
| \(M_2(\mathbb C)\) | faithful on \(Q\) | \(\mathbb C\oplus\mathbb C\) | \(2,6\) |
| \(M_2(\mathbb C)\oplus M_2(\mathbb C)\) | all | \(\mathbb C\oplus\mathbb C\) | \(2,6\) |
| \(M_4(\mathbb C)\) | \(N=1\) | \(\mathbb C^3\) | \(2,3,3\) |

In particular the sharp complex dimension bound is three. All the algebras are commutative, so a balanced mother algebra \(\mathbb C\oplus M_2(\mathbb C)\) with center ranks \(4,4\) requires a reducible four-cell projection in the finite octahedral setting. The claim concerns finite images with octahedral qubit projection and irreducible four-cell projection. The other factor patterns and the global Pell crossing are separate open questions. [Finite gate question #9441](https://github.com/the-omega-institute/trureturing-books/issues/9441) · [Chapter roadmap #8453](https://github.com/the-omega-institute/trureturing-books/issues/8453)

## Reduction to the qubit kernel

The finite inverse image in \(\mathrm{SU}(2)\times\mathrm{SU}(4)\) gives ordinary representations for purposes of Schur's lemma. Alternatively, each endomorphism action is defined directly on the projective image by conjugation. Write \(\operatorname{End}(A)=\mathbf1\oplus T\), with \(T\) the complexified rotation representation. The octahedral group acts on the four body diagonals and thereby identifies with \(S_4\). In the class order \(1,(12),(12)(34),(123),(1234)\), the numbers of elements are \(1,6,3,8,6\) and the rotation character is \((3,-1,-1,0,1)\). This follows from the rotation angles of orders \(1,2,2,3,4\). In particular \(T\) is faithful, self-dual and irreducible by the squared character average. It is the sign twist of the deleted permutation representation \(S\) with character \((3,1,-1,0,-1)\).

Taking \(N\)-fixed endomorphisms first gives
\[
 D=(\operatorname{End}(A)\otimes Q)^G,\qquad
 \dim D=1+\dim\operatorname{Hom}_{G}(T,Q),
\]
where \(Q^G=\mathbb C I_B\) uses irreducibility on \(B\). As a unital finite-dimensional complex \(*\)-algebra, \(Q\) acts on \(B\) via its isotypic decomposition for the kernel lifts. The action of \(G\) on its minimal central projections is transitive, since each orbit sum is in \(Q^G\). In particular all those projections have the same rank and their matrix algebras have the same degree. If there are \(e\) blocks \(M_d(\mathbb C)\), each acting with multiplicity \(r\), then \(edr=4\). This yields exactly the six kernel algebra types in the table.

- For \(Q=\mathbb C\) or \(\mathbb C^2\), its dimension precludes \(T\). For \(Q=\mathbb C^4\), its action is a transitive permutation action on four labels. Every four-cycle has order four in this action. Otherwise its square is killed, so all double transpositions are killed and the action factors through a group of order six, which cannot act transitively on four labels. Thus the permutation character is zero at a four-cycle. The only degree-four candidate containing \(T\) would be \(\mathbf1\oplus T\), with value two there.
- For \(Q=M_2(\mathbb C)\), the quotient acts by a homomorphism \(\alpha:G\to\mathrm{PU}(2)\) because its action preserves the \(*\)-algebra structure. A nonfaithful action cannot contain the faithful \(T\). A faithful action has traceless character \(T\), since the orders fix the rotation traces for orders \(1,2,3,4\). This gives dimension two.
- For \(Q=M_2(\mathbb C)\oplus M_2(\mathbb C)\), the stabilizer of a block is \(A_4\). Denote one block by \(Q_0\). By transitivity \(Q_0^{A_4}\) is scalar, since any fixed element on one block extends equivariantly to both. The induced map \(A_4\to\mathrm{PU}(2)\) is faithful. A nontrivial kernel would contain the normal Klein four group or all of \(A_4\), by the conjugacy classes of double transpositions and three-cycles. The resulting cyclic or trivial image would fix a nonscalar element in \(Q_0\). The traceless character on \(Q_0\) equals \(T|_{A_4}\), again by the orders. This restricted character is irreducible, of squared norm \((9+3)/12=1\). Since \(Q\) as a module is induced from \(Q_0\), Frobenius reciprocity gives \(\dim\operatorname{Hom}_{G}(T,Q)=1\).

In the two dimension-two cases the quotient acts by the same rotation character on the qubit and on the degree-two matrix block, either over \(G\) or over \(A_4\). Equal irreducible real rotation characters give a real orthogonal intertwiner. Indeed a complex character intertwiner has a nonzero real or imaginary part, which is invertible by real irreducibility. Polar decomposition gives an orthogonal intertwiner and its sign can be chosen for determinant one. The resulting rotation is implemented by a unitary on the two-dimensional block. In the aligned bases the two invariant projections on the two doublets are the antisymmetric and symmetric projections of ranks one and three. For \(Q=M_2(\mathbb C)\) a rank-two multiplicity space in \(B\) doubles these ranks. For two exchanged matrix blocks, the projections on one four-dimensional tensor block are transported to the other by an odd element, and adding the two copies again doubles the ranks. These projections span the two-dimensional algebra in each case.

## The graph and its projective multiplier

If \(Q=M_4(\mathbb C)\), \(N\) acts projectively trivially on \(B\), hence \(N=1\) in \(K\). There is an irreducible projective representation of \(S_4\) on \(B\). To account for its multiplier, take unitary lifts \(X_i\) of the adjacent transpositions \(s_i=(i,i+1)\) for \(i=1,2,3\). Rescale them to \(X_i^2=I\). The scalar \((X_iX_{i+1})^3\) is then its own inverse, since \(X_i\) conjugates \(X_iX_{i+1}\) to its inverse. Successive sign choices make both of these scalars \(+1\). The distant lifts satisfy \(X_1X_3=\epsilon X_3X_1\) where \(\epsilon=\pm1\), by \(X_1^2=I\). If \(\epsilon=1\), the Coxeter presentation gives a linear \(S_4\) representation. The irreducible degrees of \(S_4\) are \(1,1,2,3,3\), so this branch cannot act irreducibly in dimension four. These degrees follow from the trivial and sign characters, \(S,T\), and the deleted permutation character from the action on the three pairings of four labels. The last has values \((2,0,2,-1,0)\) and squared norm one. Their squared degrees sum to 24. [Wilson, *The Finite Simple Groups*, §2.8.1](https://beckassets.blob.core.windows.net/product/readingsample/498890/9781848009875_excerpt_001.pdf#page=21)

For \(\epsilon=-1\), write \(Y_i=iX_i\). The \(Y_i\) satisfy \(Y_i^2=-I\), \((Y_iY_{i+1})^3=-I\), and \(Y_1Y_3=-Y_3Y_1\). These relations with central \(z\) in place of \(-I\) and \(z^2=1\) present the binary octahedral group \(2O\). Indeed quotienting by \(z\) gives the Coxeter presentation of \(S_4\), so the presented group has order at most 48. It maps onto the inverse image of the qubit group in \(\mathrm{SU}(2)\). To see this, use the unit quaternions
\[
 (j+k)/\sqrt2,\qquad (i-j)/\sqrt2,\qquad (j-k)/\sqrt2 .
\]
On the four diagonal lines represented by \((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)\), these half-turns act as the three adjacent transpositions. Their squares are \(-1\), adjacent products have real part \(1/2\) and cube \(-1\), and the first and third anticommute. They generate the inverse image because they generate the quotient and contain \(-1\). Thus the lifts on \(B\) give a representation of this same group with \(z=-1\) acting by \(-I_B\).

Let \(V\) be the defining doublet of \(2O\). If \(t=\operatorname{Tr}V\) and \(u=t^2\), then \(u=(4,0,0,1,2)\) on the five quotient classes. The character of \(W=\operatorname{Sym}^3 V\) is \(t^3-2t\) by the two eigenvalues \(\lambda,\lambda^{-1}\). Its squared norm is the quotient average of \(u(u-2)^2=(16,0,0,1,0)\), hence one. The representations \(V\) and \(V\otimes\mathrm{sgn}\) are irreducible by the squared trace average of \(V\) and distinct on lifts of four-cycles. Together with \(W\) they account for all irreducibles on which \(z\) acts by \(-1\), because the inflated \(S_4\) irreducibles account for 24 in the degree-squared sum and \(2^2+2^2+4^2=24\). Thus \(B\) carries \(W\) up to projective equivalence. On \(V\otimes W\), the center acts trivially and the descended character is
\[
u(u-2)=(8,0,0,-1,0)=\chi_{\mathbf2}+\chi_S+\chi_T.
\]
The three constituents are inequivalent and occur once each, giving the full algebra \(\mathbb C^3\) and ranks \(2,3,3\). This graph attains the bound, with joint projective order 24 and a binary lift of order 48 in the product of the factors.

## Explicit kernel examples and exact replay

For each example use the same qubit matrices \(V(g)\) projectively. Let \(X=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\) and \(Z=\operatorname{diag}(1,-1)\), and let \(P\) be the projective Pauli group generated by \([X]\) and \([Z]\). The examples are generated by the stated graph gates and gates trivial on \(A\) with the displayed action on \(B\).

| Four-cell graph action | Supported kernel on \(B\) | \(Q\) | Projective joint order |
| --- | --- | --- | ---: |
| Scalar | \(P\otimes P\) | \(\mathbb C\) | 384 |
| Swap the two planes for odd permutations | Two independent block copies of the quaternion group generated by \(iX,iZ\), modulo common scalars | \(\mathbb C^2\) | 768 |
| Permutation on four basis lines | Diagonal signs modulo common scalars | \(\mathbb C^4\) | 192 |
| \(L(\bar g)\otimes I_2\) for the quotient \(S_4\to S_3\) on three pairings | \(I_2\otimes P\) | \(M_2(\mathbb C)\), nonfaithful action | 96 |
| \(V(g)\otimes I_2\) | \(I_2\otimes P\) | \(M_2(\mathbb C)\), faithful action | 96 |
| \(X^{\epsilon(g)}\otimes V(g)\) with \(\epsilon(g)=0,1\) for even and odd \(g\) | Generated by \([Z\otimes I_2]\) | \(M_2(\mathbb C)\oplus M_2(\mathbb C)\) | 48 |
| \(W(g)\) | Trivial | \(M_4(\mathbb C)\) | 24 |

In the \(S_3\) example \(L\) is the real dihedral doublet. The adjacent transpositions of \(S_4\) act on the pairings by two distinct transpositions, with the first and third equal, so one can use \(Z,ZR,Z\) where \(R\) is the planar rotation through \(2\pi/3\). In every row the displayed kernel is normalized by the graph gates and their intersection in the joint projective group is trivial since the graph projects isomorphically to the qubit group. The commutants of the kernel actions follow from the displayed blocks and the irreducibility of the Pauli doublet. The graph action fixes only the scalars in each \(Q\), by transitivity of its block action, irreducibility on a degree-two block, or the squared trace computation for \(W\). This verifies irreducibility of each four-cell projection.

Run the adjacent replay with the Python standard library and assertions enabled.

~~~sh
python3 -EBS experiments/ch39-omega-research/replay/ch39-octahedral-irreducible-four.py
~~~

The replay checks the class weights, character norms and graph branching with integers. It also builds the reduced projective gate images, confirms the kernel orders and independently checks ranks of the commutator equations for the kernel on \(B\), the full projection on \(B\), and the joint action on \(A\otimes B\). The gate entries are in \(\mathbb Z[1/2,i,\sqrt2,\sqrt3]\), and reduction modulo 73 sends \(i,\sqrt2,\sqrt3\) to \(27,32,21\). The ranks in the reduction are lower bounds for the characteristic-zero ranks by the minor criterion. The algebra types and support ranks follow from the complex proofs above. [Exact Python replay](ch39-octahedral-irreducible-four.py)
