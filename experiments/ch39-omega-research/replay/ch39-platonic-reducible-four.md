# Reducible four-cells over finite platonic qubit images

Let \(K\leq\mathrm{PU}(2)\times\mathrm{PU}(4)\) be finite. Write \(p:K\to G\) for the qubit projection and \(N=\ker p\), where \(G=A_4,S_4,A_5\) acts by tetrahedral, octahedral or icosahedral rotations. Suppose the four-cell \(B=\mathbb C^4\) is reducible. A partition records the dimensions of its irreducible summands, counting multiplicities. The joint commutant is the algebra of complex endomorphisms of \(\mathbb C^2\otimes B\) that commute with every lifted joint gate.

For gates presented as pairs \(k_i=([a_i],[b_i])\), take \(K=\langle k_i\rangle\) in the projective product. In a word applied in order \(i_1,\ldots,i_s\), the product is \(([a_{i_s}\cdots a_{i_1}],[b_{i_s}\cdots b_{i_1}])\). Each factor uses the same word. In a finite image positive words already give the group, since the inverse of each generator is a positive power. The tensor conjugation action is independent of the scalar choices, and commuting with the tensor lifts of the generating pairs is equivalent to commuting with the entire image. The classification concerns this full commutant on the eight-dimensional carrier.

| Partition | Criterion | Joint commutant blocks \((m,r)\) |
| --- | --- | --- |
| \(2+2\) | Neither doublet matches the qubit rotations, and the doublets are inequivalent with their common lift | \((1,4),(1,4)\) |
| \(2+2\) | Neither matches, and the doublets are equivalent with their common lift | \((2,8)\) |
| \(2+2\) | Exactly one matches | \((1,1),(1,3),(1,4)\) |
| \(2+2\) | Both match and have trivial relative character | \((2,2),(2,6)\) |
| \(2+2\) | Both match and the relative character is a nontrivial cubic character from \(A_4\) via \(p\) | \((1,1),(1,1),(2,6)\) |
| \(2+2\) | Both match and the relative character is any other nontrivial character | \((1,1),(1,1),(1,3),(1,3)\) |
| \(2+1+1\) | The doublet fails to match and the lines are equal as characters | \((1,4),(2,4)\) |
| \(2+1+1\) | The doublet fails to match and the line characters differ | \((1,2),(1,2),(1,4)\) |
| \(2+1+1\) | The doublet matches and the lines are equal as characters | \((1,1),(1,3),(2,4)\) |
| \(2+1+1\) | The doublet matches and the line characters differ | \((1,1),(1,2),(1,2),(1,3)\) |
| \(1+1+1+1\) | The equal-character classes have sizes \(m_1,\ldots,m_s\) | \((m_j,2m_j)\) for each \(j\) |

Here \((m,r)\) means a summand \(M_m(\mathbb C)\) whose minimal central projection has rank \(r\) on the joint carrier. A match means conjugacy of the entire projective doublet action to \(p\), using the original labels in \(K\). The \(3+1\) classification and its comparison with the earlier octahedral and icosahedral result appear below. The global Pell crossing remains open. [Finite gates issue #9441](https://github.com/the-omega-institute/trureturing-books/issues/9441) · [Chapter roadmap #8453](https://github.com/the-omega-institute/trureturing-books/issues/8453)

Combining the two tables, the exact algebra \(\mathbb C\oplus M_2(\mathbb C)\) with central ranks \(4,4\) occurs in precisely two situations. In \(2+1+1\) the line characters agree and the doublet fails to match. In \(3+1\) the line-normalized triplet equals the pulled-back Bloch representation up to unitary equivalence and \(G=S_4\) or \(A_5\). In both situations the normalized carrier trace is \(\tau(z,M)=z/2+\operatorname{Tr}(M)/4\).

## A common lift and the doublet test

Work with the finite full inverse image of \(K\) in \(\mathrm{SU}(2)\times\mathrm{SU}(4)\). Let \(V\) denote the qubit doublet and let \(T\) denote the complexified Bloch rotation module pulled back along \(p\). Both are irreducible. An invariant line in \(V\) would make the projective qubit image commute. The trace of \(T\) at angle \(\theta\) is \(1+2\cos\theta\). Counting rotations gives the following table, which also gives \(\langle T,T\rangle=1\) in each group.

| Angle up to sign | Trace | \(A_4\) | \(S_4\) | \(A_5\) |
| --- | ---: | ---: | ---: | ---: |
| \(0\) | \(3\) | 1 | 1 | 1 |
| \(\pi\) | \(-1\) | 3 | 9 | 15 |
| \(2\pi/3\) | \(0\) | 8 | 8 | 20 |
| \(\pi/2\) | \(1\) | 0 | 6 | 0 |
| \(2\pi/5\) | \(\phi=(1+\sqrt5)/2\) | 0 | 0 | 12 |
| \(4\pi/5\) | \(1-\phi\) | 0 | 0 | 12 |

All four-cell summands carry the same scalar action of the central lift kernel. Equivalence of two doublets means equivalence on this common lift. Equality of line characters is likewise literal equality on the common lift, or on \(K\) after normalizing by one line. For two summands \(U,W\), the representation \(\operatorname{Hom}(U,W)\) therefore descends to \(K\). The identification \(\operatorname{End}(V)=1\oplus T\) gives
\[
\dim\operatorname{Hom}(V\otimes U,V\otimes W)
=\dim\operatorname{Hom}(U,W)+\dim\operatorname{Hom}_K(T,\operatorname{Hom}(U,W)).
\]
The Homs without a subscript are taken on the common lift. This identity follows by taking invariants in \(\operatorname{End}(V)\otimes\operatorname{Hom}(U,W)\) and using \(T^*\simeq T\).

For an irreducible doublet \(U\), write \(\operatorname{End}(U)=1\oplus T_U\), where \(T_U\) is the complex rotation representation of the projective doublet action. The commutant dimension of \(V\otimes U\) is \(1+\dim\operatorname{Hom}_K(T,T_U)\). Both rotation modules have degree three, so the dimension is two exactly when \(T_U\simeq T\). The representations come from real rotations. A nonzero real or imaginary part of an invertible complex intertwiner gives an invertible real intertwiner, by irreducibility. Its polar factor can be chosen in \(\mathrm{SO}(3)\) by changing its sign if necessary. This proves the match criterion in the original labels. In a matched basis \(U=\alpha V\) for a scalar character \(\alpha\) on the common lift, and \(V\otimes U=\alpha(1\oplus T)\) by the alternating form of the qubit. In every other case \(V\otimes U\) is irreducible of degree four.

For distinct one-dimensional four-cell characters \(\ell,\ell'\), the doublets \(V\ell,V\ell'\) are inequivalent because \(\operatorname{End}(V)=1\oplus T\) has only the trivial character. This gives the \(1+1+1+1\) row.

## Two doublets

When both doublets match, their scalar characters on the common lift have a ratio \(\chi\) that descends to \(K\). The joint decomposition, up to a common twist, is \(1\oplus T\oplus\chi\oplus T\chi\). If \(T\chi\simeq T\), the trace at any \(n\in N\) is \(3\chi(n)=3\), so \(\chi\) descends further to \(G\). The character groups of \(A_4,S_4,A_5\) are respectively \(C_3,C_2,1\), as follows from their commutator subgroups \(V_4,A_4,A_5\). The table shows that both cubic twists preserve \(T\) on \(A_4\), while the sign twist on \(S_4\) changes the trace at a quarter turn. This yields the three matched rows. When exactly one matches, the constituent degrees \(1,3,4\) distinguish all three summands.

In the twice-matched case, \((p,\chi):K\to G\times\mathrm U(1)\) is injective. An element trivial in both coordinates acts by a common scalar on the cell. In particular \(N\) is cyclic and the full joint image is a graph over \(G\) exactly when \(\chi\) factors through \(p\).

Suppose neither doublet matches. Equivalent doublets yield two copies of one irreducible four-space. For inequivalent doublets \(U,W\), an equivalence of \(V\otimes U,V\otimes W\) would force \(\operatorname{Hom}(U,W)=T\oplus\lambda\) for a character \(\lambda\) of \(K\), since the Hom on the joint spaces would have dimension one. The one-dimensional submodule gives a nonzero intertwiner \(U\otimes\lambda\to W\). It is invertible, so \(\lambda\ne1\) and \(T\simeq\lambda T_U\). For \(n\in N\), the real rotation trace \(\operatorname{tr}T_U(n)\) lies in \([-1,3]\) and has absolute value three. It equals three, so \(U\) is projectively trivial on \(N\) and \(\lambda(n)=1\). Thus the projective action of \(U\) and \(\lambda\) both descend to \(G\). On \(A_4\) every cubic twist preserves \(T\), which would force a match. On \(S_4\) the sign twist would give \(T_U\) trace \(+1\) at a transposition, whereas a rotation of order dividing two has trace \(3\) or \(-1\). The \(A_5\) character group is trivial. All alternatives contradict the hypothesized equivalence.

## One doublet and two lines

Normalize the four-cell lifts to fix one invariant line pointwise. This gives an ordinary representation \(U\oplus1\oplus\chi\) of \(K\). The two line constituents lift on the joint space as \(V,V\chi\). They are equal exactly when \(\chi=1\). They cannot coincide with the constituents of the doublet tensor, whose degrees are either \(4\) or \(1,3\). Thus the balanced algebra \(\mathbb C\oplus M_2(\mathbb C)\) with ranks \(4,4\) occurs exactly when the doublet fails to match and the lines are equal as characters.

For a match, the image of \(k\mapsto(p(k),[U(k)])\) is a graph. The qubit projection of the full \(K\) has nontrivial kernel. Indeed two elements of the platonic Klein four group are commuting perpendicular half turns. Any unitary lifts of those half turns anticommute. If \(k,h\in K\) map to them, then \([k,h]\in N\) has \(U([k,h])=-I_2\) and \(\chi([k,h])=1\). Consequently the image of \(N\) under the scalar character on the \(U\)-block contains \(-1\). This implies \(|N|\) is even. If \(G=A_5\) and \(\chi\ne1\), then \(\chi(N)\ne1\), since \(A_5\) has no nontrivial character. The element \([k,h]\) proves \(\ker(\chi|_N)\ne1\), so \(|N|\ge4\). The graph quotient witnesses below attain the lower bounds.

## A triplet and a line

Normalize the lifts using the invariant line to obtain \(U\oplus1\). The following list is exhaustive for an irreducible triplet \(U\). Write \(T'\) for the other \(A_5\) triplet, obtained by swapping the two fivefold traces in the table.

| Criterion | Joint commutant blocks \((m,r)\) |
| --- | --- |
| \(N\) acts nonscalarly on \(U\), or \(G=A_5\) and \(U\) is a character twist of \(T'\circ p\) | \((1,2),(1,6)\) |
| \(G=A_4\) and \(U\simeq T\) | \((1,2),(1,2),(2,4)\) |
| \(G=A_4\) and \(U\) is a character twist of \(T\) inequivalent to \(T\) | \((1,2),(1,2),(1,2),(1,2)\) |
| \(G=S_4,A_5\) and \(U\simeq T\) | \((1,4),(2,4)\) |
| \(G=S_4,A_5\) and \(U\) is a character twist of \(T\) inequivalent to \(T\) | \((1,2),(1,2),(1,4)\) |

Here \(T\) already denotes the pullback via \(p\). For the nonscalar case, the irreducible \(N\)-types in \(U|_N\) form one \(K\)-orbit with equal multiplicities. Since \(\dim U=3\), the options are an irreducible three-space or three distinct lines. In the first case the endomorphisms of \(V\otimes U\) invariant under the inverse image of \(N\) are \(\operatorname{End}(V)\otimes1\), and taking the remaining invariants gives scalars. In the second case each isotypic space in the product is a doublet. The rotation image of the stabilizer of its type has index three in \(G\). Such a subgroup in \(A_4\) or \(S_4\) contains the Klein four group of half turns. For \(S_4\) this follows by mapping the order-eight subgroup to \(S_4/V_4\simeq S_3\). There is no index-three subgroup in \(A_5\) by simplicity. The stabilizer therefore acts irreducibly on each doublet, by the anticommutation of the lifted half turns. A joint endomorphism must preserve each \(N\)-type and act by the same scalar on all three by transitivity. In both cases \(V\otimes U\) is irreducible of degree six.

If \(N\) acts by scalars, \(U\) yields a projective map \(G\to\mathrm{PU}(3)\). It lifts to an ordinary \(U_0\) of \(G\). To see this, let \(E\) be the pullback of \(\mathrm{SU}(3)\) with central kernel \(\mu_3\). The preimage of a Sylow three subgroup is abelian since it is a central extension of a cyclic group of order three. A faithful character of \(\mu_3\) extends to a character on this preimage. Induce this character to \(E\) and take the determinant. On \(\mu_3\) the resulting character is the chosen faithful character raised to the index, which is coprime to three. A power of the determinant character agrees with the scalar action of \(\mu_3\) in the defining three-space. Dividing by that power gives the lift \(U_0\). It follows that \(U=\xi(U_0\circ p)\) up to equivalence for a character \(\xi\) of \(K\).

The degree-square sum shows \(T\) is the only \(A_4\) triplet. For \(S_4\) the two line characters and \(T,T\otimes\operatorname{sgn}\) leave a degree-square sum of four. For \(A_5\) the five conjugacy classes give five irreducibles. The trivial character and \(T,T'\) leave 41 for two squares, giving degrees four and five. The conjugate \(T'\) is realized by applying \(\sqrt5\mapsto-\sqrt5\) to the icosahedral rotation matrices below, which exchanges the two fivefold traces.

For \(U_0=T\), the binary decomposition \(V\otimes T=V\oplus\operatorname{Sym}^3 V\) follows by contracting two factors using the alternating form. With \(t=\operatorname{tr}T\), the squared cube trace is \((t+1)(t-1)^2\), since the cube trace is \(x^3-2x\) for \(x=\operatorname{tr}V\). Its averages are \(2,1,1\) for \(A_4,S_4,A_5\). On \(A_4\) the two nontrivial cubic characters \(\omega,\omega^2\) preserve \(T\). Adjunction gives one copy of each of \(V,V\omega,V\omega^2\) in \(V\otimes T\), which accounts for all six dimensions. For the \(A_5\) triplet \(T'\), averaging \((1+t)(\operatorname{tr}T')^2\) gives \((36+12+12)/60=1\), so the product is irreducible. Twisting preserves the internal constituent degrees and multiplicities. A new copy of the line's qubit \(V\) occurs in \(V\otimes U\) precisely when \(U\simeq T\), by \(\operatorname{Hom}(V,V\otimes U)\simeq\operatorname{Hom}_K(1\oplus T,U)\).

Whenever \(U\simeq T\), the normalized \(U\oplus1\) factors through \(G\), so the embedding of \(K\) forces \(N=1\). This reproduces the earlier \(3+1\) balanced classification for \(S_4,A_5\) and the split into ranks \(2,2,4\) when an independent relative sign is added. For \(A_4\) the matched symmetric cube splits into two doublets. [Earlier octahedral and icosahedral proof](ch39-polyhedral-three-plus-one.md)

## Sharp examples and exact replay

Take \(V\) to be the defining doublet of the binary rotation group \(\widetilde G\) of order \(2|G|\). Use the actual joint projective image of the indicated representations as \(K\). The independent doublet \(W\) is the defining representation of a separate quaternion group \(Q_8\). A spectator character \(c\) is the faithful character of a separate cyclic group, of order two unless otherwise specified. A descended character \(d\) is cubic for \(A_4\) or the sign for \(S_4\). Use the following four-cell modules in addition to the fixed qubit \(V\).

| Partition | Modules realizing the rows |
| --- | --- |
| \(2+2\) | \(W\oplus Wc,\ W\oplus W,\ V\oplus W,\ V\oplus V,\ V\oplus Vd\) for the tetrahedral exception, and \(V\oplus Vc\) |
| \(2+1+1\) | \(W\oplus1\oplus1,\ W\oplus1\oplus c,\ V\oplus1\oplus1,\ V\oplus1\oplus c\) |
| \(1+1+1+1\) | Four lines chosen with the desired multiplicities from characters of the cyclic group of order equal to the number of distinct lines |
| \(3+1\) | A triplet of an independent \(A_4\) plus a trivial line, the \(A_5\) alternative \(T'\oplus1\), and \(T\oplus1,\ Tc\oplus1\), using an order-three spectator for the tetrahedral \(Tc\) |

For the last \(2+1+1\) row, \(V\oplus1\oplus d\) attains \(|N|=2\) for \(A_4,S_4\). The independent sign construction attains \(|N|=4\) for \(A_5\). In \(2+2\), \(V\oplus Vd\) over \(S_4\) is a full graph with identical projective plane actions and four inequivalent joint constituents. The balanced \(2+1+1\) construction \(W\oplus1\oplus1\) gives \(K=G\times Q_8\), with the \(Q_8\) center detectable as a relative sign. The construction \(W\oplus W\) gives \(K=G\times V_4\), since that center acts as a common scalar on the cell.

Over \(A_5\), applying \(\sqrt5\mapsto-\sqrt5\) to the defining unit quaternions gives a doublet \(V'\) with the other fivefold angle assignment. The full graph from \(V\oplus V'\) has one matched doublet. The full graph from \(V'\oplus V'\) has two inequivalent qubit and plane rotation representations and yields \(M_2(\mathbb C)\) on rank eight. The \(2+1+1\) cell \(V'\oplus1\oplus1\) gives another balanced witness, now with \(|N|=2\).

Run the replay with the standard library from the experiments root.

~~~sh
python3 -EBS experiments/ch39-omega-research/replay/ch39-platonic-reducible-four.py
~~~

The code generates all binary units in each example by exact quaternion multiplication. It verifies their action on the vertices of a tetrahedron, octahedron or icosahedron and counts rotations by trace. It uses real quadratic pairs and the relations of roots of unity of orders two, three and four. Exact character sums certify the cell blocks, each displayed joint decomposition, constituent equivalences, commutant dimensions, support ranks and projective kernel orders. The two \(3+1\) balanced controls use the character average in place of a commutator-matrix rank calculation. The replay certifies witnesses. The representation argument gives exhaustiveness for arbitrary finite \(K\) in the stated scope.
