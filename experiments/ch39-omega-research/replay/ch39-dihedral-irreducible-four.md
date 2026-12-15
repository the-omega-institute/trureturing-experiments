# Finite dihedral gates on a qubit and a four-cell

Let \(K\leq\mathrm{PU}(A)\times\mathrm{PU}(B)\) be finite, where \(A=\mathbb C^2\) and \(B=\mathbb C^4\). Suppose the qubit projection is the noncyclic rotation group \(G=D_n\) of order \(2n\), \(n\geq2\), and the four-cell projection acts irreducibly. The full tensor commutant cannot be \(\mathbb C\oplus M_2(\mathbb C)\). Its dimension is at most four, and its only noncommutative possibility is \(M_2(\mathbb C)\) with one central support of rank eight. This occurs exactly when \(n=2\) and the qubit-kernel fixed algebra consists of four scalar blocks. [Finite gate question #9441](https://github.com/the-omega-institute/trureturing-books/issues/9441) · [Chapter roadmap #8453](https://github.com/the-omega-institute/trureturing-books/issues/8453)

With a reducible four-cell, two gates with qubit projection \(D_2\) realize \(\mathbb C\oplus M_2(\mathbb C)\) with central support ranks \(4,4\). The classification and realizing families come from R638. The common-cover character check and the reducible counterexample come from R639.

Write \(N=\ker(K\to G)\) and \(Q=\operatorname{End}(B)^N\). Pick a minimal central block of \(Q\), let \(H\leq G\) be its stabilizer, and write \(e=[G:H]\) and \(d\) for its matrix degree. Thus \(Q\simeq\bigoplus_{j=1}^e M_d(\mathbb C)\). In the doublet rows of the table, \(m\) is the order of the rotation subgroup of \(H\), and \(k\) is the exponent of the multiplicity-doublet axial eigenvalue ratio relative to the qubit ratio. The central support ranks are measured in \(A\otimes B\).

| \(d\) | Condition | Full tensor commutant | Central support ranks |
| --- | --- | --- | --- |
| 1 | \(H\) noncyclic | \(\mathbb C\) | \(8\) |
| 1 | \(H\) cyclic of order greater than one | \(\mathbb C^2\) | \(4,4\) |
| 1 | \(H=1\) | \(M_2(\mathbb C)\) | \(8\) |
| 2 | \(m=2\) | \(\mathbb C^4\) | \(2,2,2,2\) |
| 2 | \(m>2\), \(k\equiv\pm 1\pmod m\) | \(\mathbb C^3\) | \(2,2,4\) |
| 2 | \(k\not\equiv 0,\pm 1\pmod m\) | \(\mathbb C^2\) | \(4,4\) |

For \(d=1\), the allowable indices are \(e\in\{1,2,4\}\). For \(d=2\), \(e\in\{1,2\}\) and \(H\) is noncyclic. Every row and every allowed stabilizer and axial parameter has a finite realization. The sharp dimension bound at fixed \(n\) is four for \(n=2,4\) and three for every other \(n\).

## Descent to the block stabilizer

Conjugation by unitary lifts gives well-defined ordinary actions on endomorphisms. Taking kernel-fixed endomorphisms first gives
\[
D=\operatorname{End}(A\otimes B)^K=(\operatorname{End}(A)\otimes Q)^G,
\qquad Q^G=\mathbb C I_B .
\]
The scalar fixed algebra follows from irreducibility on \(B\). Each orbit of minimal central projections of \(Q\) gives an invariant sum, so \(G\) acts transitively on the blocks. Each block acts on its support as \(I_b\otimes M_d(\mathbb C)\) for the same multiplicity \(b\), with \(edb=4\).

Restriction to the chosen block is a unital \(*\)-isomorphism from \(D\) to \((\operatorname{End}(A)\otimes M_d(\mathbb C))^H\). An \(H\)-fixed endomorphism extends by transport to every block, and the choice of transport differs only by an element of \(H\). On \(M_d(\mathbb C)\), the stabilizer acts through \(*\)-automorphisms, hence by a projective unitary representation \(F:H\to\mathrm{PU}(d)\). The same transport applied to \(Q^G\) shows that \(F\) is irreducible. Thus the local algebra is the commutant of \(A|_H\otimes F\). A projection of local rank \(t\) on \(A\otimes\mathbb C^d\) has rank \(ebt\) after restoring the kernel multiplicity and all the blocks.

A cyclic group has only one-dimensional irreducible projective representations, since one lift generator can be diagonalized. Every noncyclic subgroup of \(D_n\) has a cyclic rotation subgroup of index two. For an eigenvector \(v\) of a lift of its rotation generator and a lift \(S\) of a reversing element, the span of \(v,Sv\) is invariant under both generators. This follows from conjugation taking the rotation lift to a scalar times its inverse and from \(S^2\) being scalar. Thus every irreducible projective representation of such a subgroup has dimension at most two. In particular \(d=4\) is impossible, and \(d=2\) requires noncyclic \(H\).

For \(d=1\), only the restricted qubit acts on the local carrier. A nontrivial cyclic subgroup has a generator with two distinct qubit eigenvalues because the qubit map is faithful in \(\mathrm{PU}(2)\). A noncyclic subgroup acts irreducibly. If a common line existed, unitarity would make all the lifts diagonal in one basis, and the finite projective image would lie in a circle and be cyclic. This argument includes \(D_2\), whose lifts need not commute even though its projective elements do. The trivial stabilizer gives the full \(M_2(\mathbb C)\) on the local carrier. Multiplying local ranks by \(eb=4\) gives the first three rows. Here \(H=1\) forces \(|G|=e\leq4\), so \(n=2\) and \(e=4\).

## Axial characters of the two doublets

Use \(r,s\) for the generators of \(D_n\), with \(srs^{-1}=r^{-1}\), \(r^n=s^2=1\). Choose \(r\) to act on the qubit by the projective class of \(\operatorname{diag}(e^{\pi i/n},e^{-\pi i/n})\). A noncyclic stabilizer has the form \(H=\langle r^{n/m},r^j s\rangle\), of order \(2m\) with \(m\geq2\). Put \(u=e^{\pi i/m}\). In each doublet, the axial lift has distinct eigenvalues and a reversing lift must exchange their eigenlines. Scalar changes and a diagonal unitary basis change put these lifts in the form
\[
 R_A=\operatorname{diag}(u,u^{-1}),\qquad
 R_F=\operatorname{diag}(v,v^{-1}),\qquad
 S_A=S_F=X=\begin{pmatrix}0&1\\1&0\end{pmatrix},
 \qquad v=u^k,\quad 1\leq k<m.
\]
The ratio \(v^2\) is an \(m\)-th root because the axial lift has scalar \(m\)-th power. The chosen \(k\) represents that ratio, with changing the eigenline order replacing \(k\) by \(-k\) modulo \(m\). This parametrization includes nonfaithful \(F\). The tensor axial lift has \(m\)-th power \((-1)^{1+k}I\), while the reversing lift squares to identity and inverts it exactly. Rescaling the axial lift by a phase while preserving exact inversion requires the phase to square to one. When \(m\) is odd the axial sign can therefore be normalized to \(+1\), giving an ordinary tensor representation of \(H\). When \(m\) is even the sign is intrinsic. The tensor multiplier is then trivial exactly for odd \(k\).

On the tensor carrier \(X\otimes X\) exchanges the two basis vectors within each of the planes \(\langle ++,--\rangle\) and \(\langle +-, -+\rangle\). The axial spectra in these planes are
\[
 \{uv,(uv)^{-1}\},\qquad \{u/v,v/u\}.
\]
Each plane is irreducible when its two axial eigenvalues are distinct. If they coincide, it splits into the two reflection eigenlines, with reflection eigenvalues \(+1,-1\). The two axial spectra are disjoint. Any shared eigenvalue would give \(v^2=1\) or \(u^2=1\), and both ratios are nontrivial. This uses spectra of the same tensor lift on both invariant planes, as required for the commutant of projective gates. In particular the two lines within a split plane are inequivalent, and there are no cross-plane intertwiners.

The first plane splits exactly when \(k\equiv -1\pmod m\), and the second when \(k\equiv 1\pmod m\). Both split only at \(m=2\). Consequently the local constituent ranks are \((1,1,1,1)\), \((1,1,2)\), or \((2,2)\), each with multiplicity one. Multiplying by \(eb=2\) gives the last three rows via Schur's lemma. Since \(e\) is one or two, \(m=n/e\) there. Thus the four-scalar case occurs at \(n=2\) or \(n=4\). At every \(n>2\), the stabilizer \(H=G\) with \(k=1\) gives dimension three.

The stabilizer argument uses \(\dim B=4\) only for the multiplicity equation and the numerical ranks. For any finite-dimensional irreducible \(B\), the local commutant is again one of the six rows, with each local rank multiplied by \([G:H]b\). This rules out \(\mathbb C\oplus M_2(\mathbb C)\) in the same dihedral setting at any such cell dimension.

R639 computes the same constituents on the ordinary dihedral cover of order \(4m\) with axial generator \(r\) of order \(2m\) and reversing generator \(s\) of order two. If \(W_j\) has axial weights \(j,-j\) modulo \(2m\) and reversing lift \(X\), then \(\chi_A\chi_F=\chi_{W_{1+k}}+\chi_{W_{1-k}}\). Each \(W_j\) with \(j\equiv0,m\pmod{2m}\) splits into two lines distinguished by the sign of \(s\). The other \(W_j\) are irreducible. Using one cover retains the relative phases of both tensor planes. For example, at \(m=4,k=2\), the multiplicity doublet has projective axial order two, the tensor multiplier is nontrivial, and the two tensor doublets are inequivalent.

## Finite realizations

For each row choose a subgroup \(H\) with the stated index, and let \(T_j\in G\) represent the left cosets of \(H\). Put \(B=\bigoplus_j(\mathbb C^b\otimes\mathbb C^d)\) with \(edb=4\). On the \(j\)-th block include independently the finite group generated by \(-I_b\) and the Pauli matrices \(X,Z=\operatorname{diag}(1,-1)\) on each tensor factor of \(\mathbb C^b=(\mathbb C^2)^{\otimes\log_2 b}\). It acts on the multiplicity factor. Its action on that factor is irreducible because the Pauli matrices generate the full matrix algebra there. Let \(P\) be the projective image of the product of these block groups. The signs on separate blocks force the off-block entries of its commutant to vanish. Thus \(\operatorname{End}(B)^P=Q\).

Take \(F\) trivial for \(d=1\), and for \(d=2\) take the displayed axial and reversing lifts on the elements of \(H\), using the axial-then-reversing normal forms. These monomial matrices generate a finite group and have section cocycle in \(\{1,-1\}\), since \(R_F^m=(-1)^k I\), \(X^2=I\), and \(XR_FX=R_F^{-1}\). For \(g\in G\), define \(L(g)\) from the map on blocks \(j\mapsto gj\), with matrix
\[
 I_b\otimes F(T_{gj}^{-1}gT_j)
\]
from the source block to the target block. Here \(F\) in the formula denotes the stated section. The lifted block group is normalized by \(L(g)\), and \(L(g)L(h)L(gh)^{-1}\) acts by one scalar sign per block, hence belongs to that group. Thus the pairs \((g,[L(g)])\) along with \((1,P)\) generate a finite joint group whose qubit kernel is exactly \(P\). The stabilizer acts on the identity coset block by \(F\). Its fixed algebra there is scalar, so the full four-cell action is irreducible. These choices realize each allowed parameter without a condition relating the two doublet multipliers.

## Two-gate reducible counterexample

Let \(X,Y,Z\) be the Pauli matrices, \(I=I_2\), and \(U=(-I+i(X+Y+Z))/2\). On the four-cell \(B=\mathbb C^2\oplus\mathbb C^2\), take the two joint projective gates with lifts
\[
(Z,U\oplus I),\qquad (X,X\oplus I).
\]
The projective qubit image is the half-turn group \(D_2\) of order four. The unitaries on the first four-cell block generate a finite group because \(U\) and \(X\) act by conjugation on the six signed Pauli matrices. The kernel of this permutation action consists of scalars, since \(X,Y,Z\) generate \(M_2(\mathbb C)\). The generator determinants are \(1,-1\), so any scalar in the kernel is a fourth root of unity. The second block is trivial. Both projective projections are therefore finite, and so is the joint subgroup.

The fourth power of the first gate lies in the qubit kernel and acts on \(B\) as \(U\oplus I\), since \(U^3=I\). Conjugating by the second gate gives \(XUX\oplus I\) in the kernel. The unitaries \(U\) and \(XUX\) have no common eigenline, since they fail to commute and any common line of two unitaries in dimension two gives a common eigenbasis. The kernel thus acts irreducibly on the first block and trivially on the second. This gives \(Q=\mathbb C I_2\oplus M_2(\mathbb C)\) with the quotient acting trivially on \(Q\). The qubit action of \(D_2\) is irreducible, so \((\operatorname{End}(A)\otimes Q)^{D_2}=I_A\otimes Q\). The two central supports on \(A\otimes B\) have ranks \(4,4\), and their corner dimensions are \(1,4\).

A single gate has a cyclic projective qubit image. Two gates thus attain the minimum generator count, and \(n=2\) is the smallest noncyclic dihedral parameter.

## Exact replays

Run the adjacent replay with Python 3 and assertions enabled.

~~~sh
python3 -EBS experiments/ch39-omega-research/replay/ch39-dihedral-irreducible-four.py
~~~

The R638 replay constructs monomial gates for all 878 subgroup and multiplicity parameters in the table for \(2\leq n\leq32\). It checks the projective qubit order, coset multiplication up to kernel block signs, and the kernel and four-cell fixed dimensions. It computes the full tensor commutant by propagation on matrix units with phases in \(\mathbb Z/(2n)\). Each consistent orbit contributes one complex dimension. The replay also determines central support ranks from the coordinate orbits and their invariant off-diagonal matrices. [Standard-library replay](ch39-dihedral-irreducible-four.py)

Run the independent R639 replay with SymPy 1.14.0 installed in the Python environment and assertions enabled.

~~~sh
python3 -m pip install 'sympy==1.14.0'
python3 -Bs experiments/ch39-omega-research/replay/ch39-dihedral-irreducible-four-audit.py
~~~

It evaluates integer character multiplicities for 496 pairs \((m,k)\) through \(m=32\) and computes exact commutator nullspaces on seven irreducible four-cell witnesses and the reducible example. It checks the center, central support ranks, and individual corner dimensions. In the reducible example the four-cell and joint fixed algebras both have dimension five. [Independent exact replay](ch39-dihedral-irreducible-four-audit.py)

The stabilizer proof supplies the irreducible classification for all \(n\geq2\). The two-gate example establishes existence in the reducible \(D_2\) case. A general classification of reducible dihedral four-cells and the global Pell crossing remain open here.
