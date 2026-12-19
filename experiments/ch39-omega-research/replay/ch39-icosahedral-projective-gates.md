# Finite three-doublet gate images with an icosahedral projection

Let \(K\) be a finite subgroup of \(\mathrm{PU}(2)^3\simeq\mathrm{SO}(3)^3\). It acts on the endomorphisms of \(H=(\mathbb C^2)^{\otimes3}\) by conjugation with tensor products of unitary lifts. Suppose at least one of the three coordinate images is icosahedral. The fixed algebra is \(\mathbb C\oplus M_2(\mathbb C)\) precisely when all three projections are icosahedral, \(K\) is the graph of isomorphisms from one projection to the other two, and both isomorphisms preserve the rotation angle of the order-five elements. Equivalently, independent projective changes of basis on the three factors carry \(K\) to the diagonal icosahedral group.

The existing diagonal quaternion calculation identifies \(\operatorname{Sym}^3 V\oplus2V\), where \(V\) is the defining doublet of the full binary lift. The present statement treats all joint phase images with at least one icosahedral projection, including independent factors and outer identifications. The 4-by-4 and 2-by-7 examples use different factor dimensions. [Issue #9441](https://github.com/the-omega-institute/trureturing-books/issues/9441) · [Diagonal classification](ch39-finite-diagonal-gates.md)

## Scalar lifts, reducible factors and independent projections

The fixed algebra depends only on \(K\). Multiplying any lifted gate by scalars does not change its conjugation. A finite group giving honest two-dimensional factor representations is the full inverse image of \(K\) in \(\mathrm{SU}(2)^3\). For any finite unitary representation the commutant has matrix block sizes equal to the irreducible multiplicities, so a commutant \(\mathbb C\oplus M_2(\mathbb C)\) requires three constituents counted with multiplicity. In particular, each two-dimensional factor must be irreducible as a representation of the inverse image. If a factor splits into two characters, its tensor product with the other factors is the sum of two character twists of the same representation. The total constituent count is even.

Separate the coordinates whose images are \(A_5\) from the others. The image \(P\) on the former coordinates is subdirect and perfect. To see this, project successively onto the first one or two \(A_5\) factors. A subgroup surjecting onto two groups relates their quotient groups by an isomorphism obtained by dividing out the elements supported in one coordinate alone. For a new simple \(A_5\) coordinate, either the relation is trivial and adds an independent \(A_5\), or the new coordinate is determined by a surjective map from the earlier image onto \(A_5\). When the earlier image is a direct product of independent copies of \(A_5\), the component images of this map are normal and commute. Hence exactly one component maps onto \(A_5\). This proves the description of \(P\) as a product of diagonal blocks, each linked internally by isomorphisms.

The image \(S\) on the remaining coordinates is solvable. Each non-icosahedral finite subgroup of \(\mathrm{SO}(3)\) is cyclic, dihedral, tetrahedral or octahedral, and subgroups of products of solvable groups are solvable. The same quotient argument for \(K\le P\times S\) gives a common quotient of \(P\) and \(S\). It is perfect and solvable, hence trivial. Thus \(K=P\times S\). In particular its independent blocks act on disjoint tensor factors. The invariant endomorphism algebra for independent blocks is the tensor product of their invariant endomorphism algebras. One can average separately over the blocks, which also proves multiplicativity of the fixed-algebra dimension. [Finite rotation groups](https://math.mit.edu/~etingof/representationtheorybook.pdf#page=92)

If there is an independent icosahedral singleton and two remaining factors, the singleton has scalar endomorphisms. The remaining four-dimensional tensor must then have the target commutant. Its two factors are irreducible by the parity observation above. The dimension equation \(4=d_1+2d_2\) would force the repeated constituent to be one-dimensional. A given character occurs in a tensor of two irreducible doublets with multiplicity at most one, by moving one factor to the dual side and applying Schur's lemma. This excludes the singleton case even if the other two projections are correlated. It also applies using the full inverse image, since independent projective blocks on disjoint coordinates lift independently. If the icosahedral coordinates form a two-factor diagonal block and an independent non-icosahedral singleton remains, the latter must be irreducible and has scalar commutant. The two-factor dimension below is one or two, so this also cannot give the target.

## Exact angle computation on one icosahedral block

An icosahedral image \(A_5\) has element class sizes \(1,15,20,12,12\), associated with orders \(1,2,3,5,5\). Its order-five classes distinguish the two rotation angles up to an inversion on the axis. If \(z=|\operatorname{Tr}U|^2\) for a doublet lift \(U\), these five classes have \(z=4,0,1,z_+,z_-\) with
\[
 z_\pm=(3\pm\sqrt5)/2,\qquad z_++z_-=3,\qquad z_+z_-=1.
\]
Indeed \(z=2+2\cos\theta\) for a rotation of angle \(\theta\). On the two order-five classes the possible angles are \(2\pi/5\) and \(4\pi/5\), and squaring an element interchanges them. An automorphism either preserves or exchanges the last two classes.

For a block linked by isomorphisms, the character of the joint conjugation action is the product of the lifted squared traces. This follows because conjugation on one matrix factor has character \(\operatorname{Tr}U\,\overline{\operatorname{Tr}U}\) and the action on endomorphisms is a tensor product. The dimension of its fixed algebra is therefore the class average of that product.

| Size of the icosahedral block | Class correspondence in the factors | Fixed-algebra dimension |
| --- | --- | ---: |
| 1 | one projection | 1 |
| 2 | both agree on the angle of each order-five class | 2 |
| 2 | the two angle assignments are opposite | 1 |
| 3 | all three agree on the angle of each order-five class | 5 |
| 3 | two angle assignments agree and the third is opposite | 2 |

For size two the contributions are \(16+20+12(7)\) and \(16+20+12(2)\). For size three they are \(64+20+12(18)\) and \(64+20+12(3)\). All four are divided by 60. Additional independent icosahedral blocks only give dimensions one or two with three factors. The independent possibility of a two-factor icosahedral block and a non-icosahedral factor was excluded above. Thus dimension five requires one block of size three and agreement of the order-five angle assignments.

For agreement, the three real three-dimensional rotation characters are identical. The rotation character is \(1+2\cos\theta=z-1\). The real icosahedral representation is irreducible because a proper invariant plane or line would put \(A_5\) in a group preserving an axis. Over \(\mathbb C\) identical characters give an invertible intertwiner. Either its real part or its imaginary part is nonzero, and irreducibility over \(\mathbb R\) makes that real intertwiner invertible. Polar decomposition gives an orthogonal intertwiner. Changing its sign if necessary gives determinant one without changing the conjugation. Consequently the three representations become the diagonal action under projective changes of basis. The prior binary-lift decomposition then gives the algebra \(\mathbb C\oplus M_2(\mathbb C)\) and the original rank-five normalized trace reading. [Diagonal decomposition and point trace](ch39-finite-diagonal-gates.md)

## Reproduction and scope

Run the exact Python calculation from the experiments repository root using the standard library.

~~~sh
python3 -EBS experiments/ch39-omega-research/replay/ch39-icosahedral-projective-gates.py
~~~
 It constructs the five conjugacy classes of \(A_5\) and verifies the class action of conjugation by all 120 permutations. These exhaust the automorphisms. An automorphism permutes the five Sylow 2-subgroups. If it induces the identity on those subgroups, then every inner conjugation by \(g\) has the same permutation as inner conjugation by its image. The action of \(A_5\) on the five subgroups is faithful, so the automorphism fixes \(g\) for every \(g\). Conjugation by \(\mathrm S_5\) is faithful too, since a permutation centralizing all double transpositions fixes their five possible fixed points. The exact replay uses integer pairs in \(\mathbb Z[\sqrt5]\) and confirms the five rows of the table. [Character tables, §2.7](https://ems.press/content/serial-article-files/30579#page=16)

The classification assumes three complex doublets. Finite phase images with no icosahedral projection remain outside this result. The gate assumption is part of the model.
