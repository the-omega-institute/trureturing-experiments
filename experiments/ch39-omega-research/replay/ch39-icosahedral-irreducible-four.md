# Irreducible four-cell gates with an icosahedral qubit

Let \(A=\mathbb C^2\), \(B=\mathbb C^4\), and let \(K\leq\mathrm{PU}(A)\times\mathrm{PU}(B)\) be finite. Its first projection is an icosahedral group \(G\simeq A_5\). Assume the second projection is irreducible, meaning that its unitary lifts have no proper nonzero common invariant subspace of \(B\). The full complex commutant of the tensor gates on \(A\otimes B\) is either \(\mathbb C\) or \(\mathbb C\oplus\mathbb C\). In particular the balanced mother algebra \(\mathbb C\oplus M_2(\mathbb C)\) from the finite gate question requires a reducible four-cell projection in this setting. [Finite gate question #9441](https://github.com/the-omega-institute/trureturing-books/issues/9441) · [Chapter roadmap #8453](https://github.com/the-omega-institute/trureturing-books/issues/8453)

Write \(N=\ker(K\to G)\) and \(Q=\operatorname{End}(B)^N\), where the superscript denotes invariants under conjugation. The following cases determine the full commutant.

| Qubit kernel | \(Q\) | Joint commutant |
| --- | --- | --- |
| \(N=1\) | \(M_4(\mathbb C)\) | \(\mathbb C\oplus\mathbb C\) |
| \(N\ne 1\) | \(\mathbb C\) | \(\mathbb C\) |
| \(N\ne 1\) | \(M_2(\mathbb C)\) | \(\mathbb C\oplus\mathbb C\) if the induced \(G\)-action on \(Q\) has the qubit's fivefold angle assignment, and \(\mathbb C\) if it exchanges the two angles |

## The kernel commutant

All actions on endomorphisms are independent of unitary phases. Let \(T\) denote the complexification of the real three-dimensional icosahedral rotation representation. Conjugation gives \(\operatorname{End}(A)=\mathbf 1\oplus T\). In particular \(T\) is irreducible and self-dual. The subgroup \(N\) acts trivially on \(\operatorname{End}(A)\), so taking invariants first under \(N\) and then under \(G=K/N\) gives
\[
\dim_{\mathbb C}\operatorname{End}(A\otimes B)^K
 =\dim_{\mathbb C}((\mathbf 1\oplus T)\otimes Q)^G
 =1+\dim_{\mathbb C}\operatorname{Hom}_G(T,Q).
\]
Here \(Q^G=\operatorname{End}(B)^K=\mathbb C I_B\) by the irreducibility assumption.

Take the finite inverse image of \(N\) on \(B\) in \(\mathrm{SU}(4)\). For its isotypic decomposition \(B=\bigoplus_{j=1}^r W_j\otimes\mathbb C^{m_j}\), the algebra \(Q\) is a direct sum of the \(M_{m_j}(\mathbb C)\). Conjugation by \(K\) preserves \(Q\), and the action on \(Q\) factors through \(G\). This action permutes the \(r\leq4\) minimal central projections. Simplicity and \(60>4!\) make this permutation action trivial. Each such projection thus lies in \(Q^G\), which forces \(r=1\). Consequently \(Q=M_m(\mathbb C)\) with \(m\mid4\). If \(m=4\), \(N\) acts projectively trivially on \(B\), so \(N=1\) as a subgroup of the two-factor projective product. Conversely \(N=1\) gives \(Q=M_4(\mathbb C)\).

For \(Q=\mathbb C\), the multiplicity of \(T\) is zero. For \(Q=M_2(\mathbb C)\), \(G\) acts by unitary conjugation on the matrix algebra because its adjoints and products are preserved. This embeds \(G\) into \(\mathrm{PU}(2)\): the action is nontrivial since \(Q^G=\mathbb C\), and \(G\) is simple. Its traceless module is one of the two rotation representations \(T,T'\). It is \(T\) precisely when the two order-five classes have the same rotation angles as those on \(A\). Both angle assignments are possible. The multiplicity formula gives dimensions \(2\) and \(1\), respectively. [Icosahedral rotation characters](ch39-icosahedral-projective-gates.md)

## Trivial qubit kernel

Now \(K\simeq G\) and \(Q=\operatorname{End}(B)\). For \(g\in G\), every representative unitary \(U_B(g)\) gives
\[
 \chi_Q(g)=|\operatorname{Tr} U_B(g)|^2\geq0.
\]
This inequality applies to every projective multiplier. The ordinary character table of \(G\) is below. The order-five classes are named according to \(T\). Set \(t_\pm=(1\pm\sqrt5)/2\). [Character table of \(A_5\)](https://people.maths.bris.ac.uk/~matyd/GroupNames/1/A5.html)

| Character | \(1\) | \(2\) | \(3\) | \(5_+\) | \(5_-\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| \(\mathbf 1\) | 1 | 1 | 1 | 1 | 1 |
| \(T\) | 3 | −1 | 0 | \(t_+\) | \(t_-\) |
| \(T'\) | 3 | −1 | 0 | \(t_-\) | \(t_+\) |
| \(W_4\) | 4 | 0 | 1 | −1 | −1 |
| \(W_5\) | 5 | 1 | −1 | 0 | 0 |

By Schur's lemma \(\mathbf 1\) occurs once in \(Q\). If the other multiplicities are \(a,b,c,d\), then \(3(a+b)+4c+5d=15\). The only possibilities for \((a+b,c,d)\) are \((5,0,0),(1,3,0),(2,1,1),(0,0,3)\). The first gives \(\chi_Q(2)=-4\). The second has order-five character values \(t_\pm-2<0\). The last gives \(\chi_Q(3)=-2\). For \((2,1,1)\), the \(\mathbf 1\) and \(W_4\) cancel on the order-five classes, and \(W_5\) vanishes there. If both three-dimensional copies were of the same type, one of the order-five values would be \(2t_-<0\). Thus \(a=b=1\) and
\[
 Q\simeq\mathbf 1\oplus T\oplus T'\oplus W_4\oplus W_5.
\]
The joint commutant has dimension two. A finite-dimensional complex unitary commutant of dimension one or two is \(\mathbb C\) or \(\mathbb C\oplus\mathbb C\), respectively, since its dimension is the sum of its squared multiplicities.

## Sharpness and replay

The graph of the projectivized deleted permutation representation \(W_4\) of \(A_5\) gives dimension two with \(N=1\). Its character counts the fixed letters minus one. It is irreducible and its projectivization is faithful by simplicity.

For a nontrivial kernel, take a second doublet with either icosahedral angle assignment and a third doublet with the projective Pauli group \(V_4\) generated by the classes of \(X\) and \(Z\). The joint image consists of
\[
 \bigl([D(g)],\,[D_\epsilon(g)\otimes P(h)]\bigr),\qquad
 g\in G,\quad h\in V_4.
\]
Here \(D(g)\) and \(D_\epsilon(g)\) are unitary representatives of the qubit and the second doublet, and \(P(h)\) is a Pauli representative. The Pauli action has scalar commutant on its doublet, so \(Q=M_2(\mathbb C)\) on the second doublet. The latter also has scalar commutant under \(G\), proving irreducibility on \(B\). The two angle assignments realize both outcomes. The direct product of \(G\) on \(A\) and \(W_4(G)\) on \(B\) realizes \(Q=\mathbb C\).

Run the adjacent replay from the experiments repository root with Python 3 and assertions enabled.

~~~sh
python3 -EBS experiments/ch39-omega-research/replay/ch39-icosahedral-irreducible-four.py
~~~

It reuses the five conjugacy classes from the three-doublet replay. It checks character orthogonality, exhausts the nonnegative adjoint-character candidates over \(\mathbb Z[\sqrt5]\) after doubling, and evaluates the sharpness examples by exact character averages. The theorem covers irreducible four-cell projections with an icosahedral qubit image. The invariant-plane case and the other reducible four-cell types lie outside its hypotheses.
