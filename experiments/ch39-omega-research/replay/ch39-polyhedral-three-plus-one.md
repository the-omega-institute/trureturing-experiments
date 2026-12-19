# Balanced finite gates with a three-plus-one four-cell

Let \(A=\mathbb C^2\), \(B=\mathbb C^4\), and \(K\leq\mathrm{PU}(A)\times\mathrm{PU}(B)\) be finite. Let \(p:K\to G\) be the qubit projection, where \(G\) is the octahedral rotation group \(S_4\) or the icosahedral rotation group \(A_5\). Suppose the four-cell is the sum of an irreducible three-space \(W\) and an invariant line \(L\). Dividing each four-cell lift by its eigenvalue on \(L\) gives an ordinary unitary representation \(U\oplus 1\) on \(W\oplus L\). Write \(T\) for the complexified Bloch rotation representation on the traceless matrices of \(A\).

The joint complex commutant is \(\mathbb C\oplus M_2(\mathbb C)\) with minimal central support ranks \(4,4\) if and only if \(U\simeq T\circ p\) as representations of \(K\). Then \(p\) is an isomorphism and \(K\) is the graph of \(g\mapsto[1\oplus T(g)]\) on the original qubit labels, up to a unitary choice of four-cell basis. Both groups occur with two generator pairs, composed as pairs in \(\mathrm{PU}(2)\times\mathrm{PU}(4)\). The global Pell crossing remains open. [All reducible partitions](ch39-platonic-reducible-four.md) · [Finite gate question #9441](https://github.com/the-omega-institute/trureturing-books/issues/9441) · [Chapter roadmap #8453](https://github.com/the-omega-institute/trureturing-books/issues/8453)

## The invariant line and the repeated doublet

The lift that fixes \(L\) pointwise is unique. A product of these lifts fixes \(L\) pointwise, giving the representation \(U\oplus1\). Work on the pullback of the qubit \(\mathrm{SU}(2)\) cover to \(K\) and write \(V\) for its defining doublet. The joint action is \(V\oplus(V\otimes U)\). The qubit image is nonabelian, so \(V\) is irreducible. The squared character norm of \(T\) is \((9+9+6)/24=1\) for \(S_4\) and \((9+15+12(\phi^2+(1-\phi)^2))/60=1\) for \(A_5\), where \(\phi=(1+\sqrt5)/2\). The rotation traces are listed below.

If the commutant has the specified algebra and ranks, the multiplicity-one irreducible has dimension four and the multiplicity-two irreducible has dimension two. The copy \(A\otimes L\) of \(V\) therefore lies in the multiplicity-two summand. Its partner is detected by
\[
\operatorname{Hom}(V,V\otimes U)
 \simeq \operatorname{Hom}_K(\operatorname{End}(A),U)
 \simeq \operatorname{Hom}_K(T\circ p,U),
\]
where the first Hom is taken on the pullback cover. Tensor–Hom adjunction and the trace pairing give the first isomorphism. The central lift sign cancels on \(\operatorname{End}(A)\). The second uses \(\operatorname{End}(A)=1\oplus T\circ p\) and irreducibility of \(U\) of dimension three. Schur's lemma gives a one-dimensional Hom exactly when \(U\simeq T\circ p\). In this case every element in \(\ker p\) fixes \(W\) and \(L\) in the normalized lifts. The embedding in the product of projective groups forces the kernel to be trivial.

Conversely let \(U=T\circ p\). The invariant alternating form on \(V\) identifies \(T=\operatorname{Sym}^2 V\), and
\[
V\otimes\operatorname{Sym}^2 V\simeq V\oplus\operatorname{Sym}^3 V.
\]
The fully symmetric tensors form the four-space on the right. Contraction with the alternating form gives a nonzero map onto the doublet with that four-space as its kernel. Unitarity supplies the splitting. For \(g\in G\), let \(x=\operatorname{Tr}V(\widetilde g)\) for a lift and \(t=\operatorname{Tr}T(g)=x^2-1\). The symmetric cube has trace \(x^3-2x\), giving squared absolute trace \((t+1)(t-1)^2\).

| Rotation angle up to sign | \(t\) | Squared absolute trace on \(\operatorname{Sym}^3 V\) | In \(S_4\) | In \(A_5\) |
| --- | --- | --- | --- | --- |
| \(0\) | \(3\) | \(16\) | \(1\) | \(1\) |
| \(\pi\) | \(-1\) | \(0\) | \(9\) | \(15\) |
| \(2\pi/3\) | \(0\) | \(1\) | \(8\) | \(20\) |
| \(\pi/2\) | \(1\) | \(0\) | \(6\) | \(0\) |
| \(2\pi/5\) | \(\phi\) | \(1\) | \(0\) | \(12\) |
| \(4\pi/5\) | \(1-\phi\) | \(1\) | \(0\) | \(12\) |

The counts use the axes through opposite vertices, face centers and edge midpoints of the two polyhedra. The two lifts of each rotation have the same squared absolute trace, so the binary character norms are \(24/24\) and \(60/60\). Hence \(\operatorname{Sym}^3 V\) is irreducible and the joint decomposition is \(V^{\oplus2}\oplus\operatorname{Sym}^3 V\). The four-cell module \(1\oplus T\) itself identifies with \(V\otimes V=\bigwedge^2 V\oplus\operatorname{Sym}^2 V\). Thus every balanced case in this scope has an underlying diagonal three-doublet realization after choosing a tensor structure on \(B\). [Polyhedral rotation groups, Cameron, Proposition 3.41](https://webspace.maths.qmul.ac.uk/p.j.cameron/notes/algstr.pdf#page=98)

In the Bloch frame let \(e_j\) denote the basis of \(W\) matched to \(\sigma_j\in\{X,Y,Z\}\), and let \(\ell\) be a unit vector in \(L\). The isometric inclusions of the two doublets are
\[
F_0v=v\otimes\ell,\qquad
F_1v=3^{-1/2}\sum_{j=1}^3\sigma_jv\otimes e_j.
\]
Indeed \(a\sigma_j a^{-1}=\sum_i T([a])_{ij}\sigma_i\) and \(T([a])T([a])^{\mathsf T}=I\), so the sum satisfies the intertwining equation. The Pauli matrices are unitary and \(W\perp L\), giving \(F_i^*F_j=\delta_{ij}I\). The matrix units are \(F_iF_j^*\), and their central identity \(P=F_0F_0^*+F_1F_1^*\) and the scalar identity \(I-P\) both have rank four.

## Two concrete witnesses

For \(q=(a,b,c,d)\) with positive squared norm \(n=a^2+b^2+c^2+d^2\), define
\[
a_q=\frac{aI-\mathrm i(bX+cY+dZ)}{\sqrt n},\qquad B_q=T([a_q])\oplus1.
\]
Use the pair \(([a_q],[B_q])\) at \(q_0=(1,1,1,1)\) in both witnesses. Its rotation \(C\) maps \((x,y,z)\) to \((z,x,y)\).

- For \(S_4\), take the second pair at \(q_1=(1,0,0,1)\), with rotation \((x,y,z)\mapsto(-y,x,z)\). The two rotations act transitively on the six signed coordinate vectors, and the stabilizer of \(e_3\) contains the quarter turn of order four. They generate the full order-24 octahedral rotation group.
- For \(A_5\), take \(q_1=(\phi,0,\phi-1,1)\), with rotation
  \[
  R=\frac12\begin{pmatrix}
  \phi-1&-\phi&1\\
  \phi&1&\phi-1\\
  -1&\phi-1&\phi
  \end{pmatrix}.
  \]
  Both rotations preserve the twelve cyclic coordinate permutations of \((0,\pm1,\pm\phi)\), by substitution using \(\phi^2=\phi+1\). The rotation \(R\) fixes \(v=(0,1,\phi)\) and cycles its five icosahedral neighbors. The point \(Cv=(\phi,0,1)\) is one neighbor, at squared distance four. The orbit contains all five neighbors of \(v\), and equivariance places the neighbors of every vertex reached in the same orbit. Connectivity gives all twelve vertices. The stabilizer of \(v\) has at least five elements, so the two rotations generate the full order-60 icosahedral rotation group.

Adding \(([I_A],[(-I_W)\oplus I_L])\) to either witness gives a kernel of order two. It acts by opposite signs on the two copies of \(V\) and removes the two cross terms. The algebra becomes \(\mathbb C^3\) with central support ranks \(2,2,4\).

## Exact replay

Run the standard-library witness check from the experiments repository root.

~~~sh
python3 -EBS experiments/ch39-omega-research/replay/ch39-polyhedral-three-plus-one.py
~~~

Nonzero scalar factors leave the commutator equations unchanged, so the replay uses unnormalized qubit generators with entries in \(\mathbb Z[1/2,\mathrm i,\phi]\). Reduction modulo \(41\) sends \(\mathrm i\) to \(9\) and \(\phi\) to \(7\). The replay checks the reduced rotation group sizes, vertex actions, trace counts, matrix units and projection ranks. It finds commutator ranks \(14\) on \(B\), \(59\) on \(A\otimes B\), and \(61\) on \(A\otimes B\) with the extra kernel sign. Nonzero reduced minors give lower bounds for the complex ranks. The complex decompositions give the matching upper bounds.
