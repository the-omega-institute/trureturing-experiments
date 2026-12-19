# Balanced commutants of ordered finite gates on a \(2\times4\) carrier

Let \(A=\mathbb C^2\) and \(B=\mathbb C^4\). Take ordered unitary gate pairs \((a_i,b_i)\) with finite joint projective image \(K=\langle([a_i],[b_i])\rangle\leq\mathrm{PU}(2)\times\mathrm{PU}(4)\). A word applied in order \(i_1,\ldots,i_s\) acts by \(a_{i_s}\cdots a_{i_1}\) and \(b_{i_s}\cdots b_{i_1}\). Let \(p:K\to G\) be projection to the actual qubit factor. Compute tensor decompositions on the common finite inverse image \(\widehat K\) in \(\mathrm{SU}(2)\times\mathrm{SU}(4)\). Its scalar kernel acts trivially by conjugation. When \(B\) contains a line with character \(\ell\), twisting by \(\ell^{-1}\) gives a cell module on \(K\) and preserves the commutant.

Put \(T_L=\operatorname{End}_0(L)\) for each doublet \(L\), with the conjugation action on trace-free endomorphisms. These actions descend to \(K\). The full complex commutant is \(\mathbb C\oplus M_2(\mathbb C)\) with minimal central support ranks \(4,4\) exactly in the following cases. Here \(D_n\) is the rotational dihedral group of order \(2n\).

| Qubit projection \(G\) | Allowed cell modules after line normalization |
| --- | --- |
| Cyclic, including the trivial group | None |
| \(D_n\), \(n\ge2\) | \(U\oplus1\oplus\chi\), with \(U\) an irreducible doublet and \(\operatorname{Hom}_K(T_A,T_U)=0\). The character \(\chi\) pulls back along \(p\) from any of the four characters of \(D_2\), or from \(1\) or the axial sign for \(n\ge3\). The axial sign is \(+1\) on rotations and \(-1\) on the reversing coset. |
| \(A_4,S_4,A_5\) | \(U\oplus1\oplus1\), with \(U\) an irreducible doublet and \(\operatorname{Hom}_K(T_A,T_U)=0\). Equivalently, there is no single unitary identifying the projective actions of \(U\) and \(A\) at every same element of \(K\). |
| \(S_4,A_5\) | \(T_A\oplus1\), with \(T_A\) pulled back along \(p\). |

## Proof

The finite rotation-group classification exhausts the qubit projections in the table. A constituent of degree \(d\) and multiplicity \(m\) contributes \(M_m(\mathbb C)\) on a support of rank \(dm\). The target therefore requires a degree-four constituent occurring once and a degree-two constituent occurring twice. Its normalized trace is \(\tau(z,M)=z/2+\operatorname{Tr}(M)/4\). If \(G\) is cyclic, \(A\) splits into two characters. Their twists of a reducible \(B\) have no degree-four constituent. Their twists of an irreducible \(B\) have no degree-two constituent. For every \(G\), irreducible \(B\) excludes the target. Indeed, a degree-two irrep \(W\) has multiplicity \(\dim\operatorname{Hom}_{\widehat K}(A^*\otimes W,B)\leq1\) by adjunction, semisimplicity, and the degree four of both modules in this Hom space.

For noncyclic \(G\), \(A\) is irreducible because an invariant line would put the qubit projection in a diagonal circle. Four cell lines supply only degree-two constituents. In a \(2+1+1\) partition, the two line twists of \(A\) must be equivalent and \(A\otimes U\) must be irreducible. The first condition holds precisely when the line ratio \(\chi\) occurs in \(\operatorname{End}(A)=1\oplus T_A\). For the second, the two trace-free adjoints have no trivial constituents and are self-dual by their real Hermitian models. Consequently
\[
\dim\operatorname{End}_{\widehat K}(A\otimes U)=1+\dim\operatorname{Hom}_K(T_A,T_U).
\]
For \(D_n\), \(n\ge3\), \(T_A\) splits as the axial sign and the irreducible equatorial plane, whose distinct rotation eigenlines exchange under reversal. For \(D_2\), \(T_A\) is the sum of the three distinct nontrivial characters. The platonic adjoint is irreducible of degree three. A nonzero platonic intertwiner \(T_A\to T_U\) is an isomorphism. A nonzero real or imaginary part in the real models gives an invertible real intertwiner. Its orthogonal polar factor can be given determinant \(+1\) by changing its sign. This rotation comes from unitary conjugation, giving the labeled projective test. In the dihedral case, inequivalent adjoints can still share the axial constituent.

For \(3+1\), write \(B=T\oplus1\). The line supplies one copy of \(A\). A second copy in \(A\otimes T\) requires \(\operatorname{Hom}_K(1\oplus T_A,T)\ne0\). This forces \(T\simeq T_A\) on \(K\) and a platonic projection. The determinant-one qubit lift gives \(A\otimes T_A\simeq A\oplus\operatorname{Sym}^3 A\). For \(x=\operatorname{Tr}A\) and \(t=\operatorname{Tr}T_A\), we have \(x^2=t+1\) and \(|\operatorname{Tr}(\operatorname{Sym}^3 A)|^2=(t+1)(t-1)^2\). At rotation traces \(3,-1,0,1,\phi,1-\phi\) with \(\phi=(1+\sqrt5)/2\), the counts are \((1,3,8,0,0,0)\), \((1,9,8,6,0,0)\), and \((1,15,20,0,12,12)\) for \(A_4,S_4,A_5\). The resulting squared character norms are \(2,1,1\), so the symmetric cube supplies the degree-four irrep precisely for \(S_4,A_5\).

For \(2+2\), one four-dimensional tensor summand would have to contain both copies of the repeated doublet, since the other summand must contain the degree-four constituent. The doublet identity above would give \(\dim\operatorname{Hom}_K(T_A,T_U)=3\). A platonic adjoint gives dimension at most one. For \(D_n\) with \(n\ge3\), the presence of the equatorial plane in \(T_U\) gives dimension at most two. Its absence would force three copies of the axial sign, whose determinant is that sign, whereas conjugation on \(T_U\) has determinant one. For \(D_2\), dimension three forces all three character lines of \(T_A\) to occur in \(T_U\). A rotation matching signed real orthonormal bases of those lines gives \(U\simeq A\otimes\alpha\) on \(\widehat K\) for a character \(\alpha\). Then \(A\otimes U\simeq(1\oplus T_A)\otimes\alpha\) contains four distinct lines. This exhausts the cell partitions.

For existence at every noncyclic projection, take the binary lift of \(G\) and an independent \(Q_8\) factor. Let \(A\) be the defining qubit of the first factor and \(U\) the defining doublet of \(Q_8\). Their adjoints have disjoint nontrivial constituents, giving balance with equal lines and with each allowed dihedral line ratio. Take the actual joint projective image. The two allowed \(3+1\) cases are graphs of the corresponding Bloch action with a trivial line.

## Scope and exact replay

In the equal-line independent quaternion example, let \(S=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)\) and \(J=(S\otimes(S\oplus S))\mathcal K\), with \(\mathcal K\) coordinate conjugation. For the defining binary-product lifts, \(J^2=I\) and \(J\) commutes with the tensor action. Its fixed real form is \(\mathbb R\oplus\mathbb H\) on the same support ranks and trace weights. Rephasing a lift preserves its projective conjugation action. H7 additionally concerns the specified observable tests and the exchange sector. Complex local Hermitian products span \(64\) real dimensions on this carrier. Ordinary real factors of dimensions \(2,4\) give \(30\) symmetric product directions out of \(36\), with the remaining six from products of skew-symmetric matrices. The connected scalar-selection argument uses common left \(\mathrm{SU}(2)\) translations. The global Pell crossing remains open.

The proof follows the R645 all-groups derivation and the two independent dihedral sign-offs for the finite gate question in #9441 and the Chapter 39 roadmap in #8453. The Python replay checks explicit fixtures by exact character arithmetic and fixed matrix-unit orbits. Run the following command from the directory containing the four Python sources.

~~~sh
python3 -EBS ch39-finite-balanced-2x4.py
~~~
