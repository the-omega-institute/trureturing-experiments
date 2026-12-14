# Finite diagonal common gates on three identical doublets

Let \(G\) be a finite subgroup of the unit quaternions and let \(V=\mathbb C^2\) be the defining representation restricted to \(G\). The world is \(V^{\otimes3}\), with \(g\) acting by three copies of the same unitary. Its complex commutant is isomorphic to \(\mathbb C\oplus M_2(\mathbb C)\) exactly for the binary octahedral and binary icosahedral groups. The two groups have orders 48 and 120. Their phase images have orders 24 and 60. This gives the finite diagonal subclass of the factorwise gate problem. [Book #9441](https://github.com/the-omega-institute/trureturing-books/issues/9441)

## Phase image and tensor decomposition

If the eigenvalues of \(g\) on \(V\) are \(\lambda,\lambda^{-1}\), its cube has eigenvalues \(\lambda^3,\lambda,\lambda^{-1},\lambda^{-3}\) with multiplicities \(1,3,3,1\) before coincidences. Scalarity therefore forces \(\lambda^2=1\). The phase image \(K\) agrees with the image of quaternion conjugation on imaginary quaternions, which acts by rotations. If \(K\) includes a half-turn, its lift has square \(-1\) and \(G\) contains both lifts of every element of \(K\).

The usual decomposition for the determinant-one doublet gives
\[
V^{\otimes 3}=\operatorname{Sym}^{3}V\oplus V\oplus V.
\]
It follows from \(\wedge^2 V=\mathbb C\) and the identity \(V\otimes\operatorname{Sym}^2V=\operatorname{Sym}^3V\oplus V\). It also follows by comparing the characters on the two eigenvalues above. At a gate whose doublet trace is \(t\), the symmetric-cube trace is \(t^3-2t\).

The finite rotation possibilities are cyclic, dihedral, and the rotations of the tetrahedron, octahedron or icosahedron. For a nontrivial \(K\) of order \(N\), let \(m_i\) be the stabilizer order of a representative in each orbit of poles fixed by a nonidentity rotation. Each nonidentity rotation has precisely two poles. The orbit count of rotation-pole pairs gives
\[
\sum_i (1-1/m_i)=2-2/N.
\]
Two pole orbits give a cyclic group. Three give signatures \((2,2,n)\), \((2,3,3)\), \((2,3,4)\) or \((2,3,5)\), with \(n\geq2\). In the noncyclic cases there is a half-turn, so \(G\) is the full quaternion inverse image. A cyclic phase group of order \(d\) has its full inverse image \(C_{2d}\), and for odd \(d\) also an order-\(d\) lift. [Etingof et al., Introduction to Representation Theory, finite subgroups of \(SO(3)\)](https://math.mit.edu/~etingof/representationtheorybook.pdf#page=92)

## Cyclic and binary dihedral cases

For cyclic phase order \(d\), all four weight labels differ successively by 2 in the quaternion lift. Thus their coincidences depend on the labels \(0,1,2,3\) modulo \(d\), with weights \(1,3,3,1\). The commutant block sizes for \(d=1,2,3\) and \(d\geq4\) are respectively \((8)\), \((4,4)\), \((2,3,3)\) and \((1,1,3,3)\).

For phase signature \((2,2,n)\), the order-\(2n\) axial generator of the quaternion lift has exponents \(3,1,-1,-3\). A half-turn lift \(j\) interchanges opposite weights and satisfies \(j^2=-1\) on the cube. For \(n=2\), the weights collapse to one opposite pair, each with multiplicity four. The interchange ties the two weight-space endomorphisms, which gives \(M_4(\mathbb C)\). For \(n=3\), the exponents \(3,-3\) coincide and \(j\) has eigenvalues \(i,-i\) on their two-dimensional space. The weights \(1,-1\) contribute a separate doublet with multiplicity three. For \(n\geq4\), the two opposite pairs are disjoint and each forms a doublet. They have multiplicities one and three. The three commutants have block sizes \((4)\), \((1,1,3)\) and \((1,3)\).

## The three polyhedral averages

Set \(z=t^2\), which depends only on the phase image. Write \(S=\operatorname{Sym}^3V\). By character orthogonality, the averages of \(z\), \(z(z-2)\) and \(z(z-2)^2\) over \(K\) give \(\langle V,V\rangle\), \(\langle V,S\rangle\) and \(\langle S,S\rangle\). The same averages hold over \(G\) because the integrands take the same value on both lifts.

The replay counts \(z\) from the pole signatures. In an orbit with stabilizer order \(m\), each of the \(N/m\) poles contributes \(m-1\) rotations with squared traces \(2+2\cos(2\pi k/m)\) for \(1\leq k<m\). Divide each count by two, then add the identity with \(z=4\). For fifth-turns the two values of \(z\) are the roots of \(z^2-3z+1\). They occur equally often. The sums of the three integrands at the two roots are \(3,1,2\), so all averages use rational arithmetic.

| Phase group | Phase order | \(\langle V,V\rangle\) | \(\langle V,S\rangle\) | \(\langle S,S\rangle\) |
| --- | ---: | ---: | ---: | ---: |
| Tetrahedral | 12 | 1 | 0 | 2 |
| Octahedral | 24 | 1 | 0 | 1 |
| Icosahedral | 60 | 1 | 0 | 1 |

The tetrahedral tensor cube has six-dimensional commutant. In the last two cases \(S\) is irreducible and inequivalent to \(V\). Schur's lemma on \(S\oplus2V\) gives the stated commutant.

On \(S\oplus(V\otimes\mathbb C^2)\), place each point \(q\in S^3\) as identity on \(S\) and as \(I_V\otimes q\) on the repeated doublet. Here \(q\) acts on the multiplicity space by the defining two-dimensional representation of the unit quaternions. These points commute with the gates and preserve ternary transport. Their normalized whole-space trace pairing is
\[
\frac{4+2\operatorname{Tr}(\bar x y)}8
=\frac{1+\operatorname{Re}(\bar x y)}2,
\]
where the complex matrix trace of a unit quaternion is twice its real part. The complex span of the point operators is the full commutant, because \((1,I_2)\) and \((1,-I_2)\) separate off the scalar summand and the four quaternion basis matrices span \(M_2(\mathbb C)\) over \(\mathbb C\).

## Localizing the point algebra in a four-dimensional factor

Use one of the qualifying finite diagonal groups. Write \(S=\operatorname{Sym}^3 V\), so \(H=S\oplus(V\otimes\mathbb C^2)\), and let \(P=\operatorname{End}_G(H)\) be the full point algebra. Seek a factorization \(H=A\otimes B\) with \(\dim A=4\), \(\dim B=2\), \(P\subseteq\operatorname{End}(A)\otimes I_B\), and each common gate acting by a tensor product. A phase of the entire gate can be absorbed into the first factor.

The two central projections of \(P\) have rank four on \(H\), so they induce two rank-two orthogonal planes \(A_S,A_V\) on \(A\). All of \(M_2(\mathbb C)\) acts on \(A_V\). Since the common gate commutes with \(P\), its first factor acts on \(A_V\) as a scalar \(\lambda(g)\). The restriction of the full representation to \(A_V\otimes B\) is the tensor product of the multiplicity identity and the defining doublet. Fix an identification of \(B\) with that doublet. The second gate factor is then \(\lambda(g)^{-1}V(g)\). Absorb its scalar into the first factor. The new first factor is a representation because the full gate and \(V\) are representations and the second factor is now fixed as \(V\).

The quaternion \(-1\) acts by \(-I\) on both \(H\) and \(B\). It therefore acts by \(I\) on \(A\). On \(A_S\), the first factor must be a two-dimensional representation \(E\) of the rotation image \(K=G/\{\pm1\}\) with \(S\cong E\otimes V\). Conversely, such an \(E\) yields the required factorization \(H\cong(E\oplus\mathbb C^2)\otimes V\). In it the point algebra acts on the first factor.

For the octahedral rotation group \(K\cong S_4\), let \(E\) be the standard two-dimensional representation of \(S_3\) pulled back along the action on the three partitions of the four body diagonals into pairs. At the identity, rotations of order three and rotations of order four, its trace is respectively \(2,-1,0\). These are \(t^2-2\) at the three types, where \(t\) is the defining doublet trace. Half-turns have \(t=0\). Thus the character of \(E\otimes V\) equals \(t^3-2t\) at every lift. This also recovers the order-48 example.

For the icosahedral rotation group \(K\cong A_5\), a nontrivial two-dimensional complex representation would be faithful by simplicity, with determinant one by perfectness. A faithful homomorphism \(A_5\to SU(2)\) is impossible since \(A_5\) has more than one involution and \(SU(2)\) has exactly one. Hence \(E\) would be trivial, and \(E\otimes V\) would consist of two doublets, whereas \(S\) is irreducible. The icosahedral diagonal example has the full point algebra and mother trace pairing. It cannot confine that algebra to a four-dimensional factor while preserving factorwise gates.

## Replay

From the experiments repository root, run

~~~sh
python3 -EBS experiments/ch39-omega-research/replay/ch39-finite-diagonal-gates.py
~~~

The scope is a single finite group acting through the same defining doublet on each factor. The remaining finite cases allow distinct projective actions on the factors. [Connected classification and octahedral example](https://github.com/the-omega-institute/trureturing-books/blob/da6635c59a888bd844aa4a8778fc366acca456f4/books/quantum-geometry/en/appendix-e-s08-s03-orbits-and-structure.md#appe-composition-gates)
