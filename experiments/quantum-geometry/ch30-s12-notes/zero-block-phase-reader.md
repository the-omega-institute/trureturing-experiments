# An eight-level reader for all-zero blocks

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph on the complex eight-dimensional phase reader that recognizes all-zero gate records of up to 56 frames with false-alarm probability exactly $7/64$, and the upper bounds of 56 frames for any closed eight-state reader and 35 frames for a real reader with orthogonal gates.

## The task

A reader receives a block of $L$ gates, each either the zero gate or a nonzero gate. It must answer "all zero" with certainty on the all-zero block, and on every block with at least one nonzero gate it may answer "all zero" with probability at most $\varepsilon=7/64$. The reader is a closed $d$-level system: an initial density matrix $\rho$, one unitary per gate that may depend on the position and on whether the gate is zero, and one final two-outcome measurement with effect $E$ for "all zero". There is no shared randomness and no reset.

## The construction for $d=8$, $L=56$

Let $A=\{0,1,3,13,32,36,43,52\}$, a set of residues modulo $57$. Prepare $\phi=8^{-1/2}\sum_{a\in A}|a\rangle$. A zero gate acts as the identity. A nonzero gate multiplies $|a\rangle$ by $\omega^a$ with $\omega=e^{2\pi i/57}$. At the end, measure $E=|\phi\rangle\langle\phi|$.

After $n$ nonzero gates in any positions, the state is $8^{-1/2}\sum_a\omega^{an}|a\rangle$, and

$$
\Pr(\text{all zero})=\frac1{64}\Bigl|\sum_{a\in A}\omega^{an}\Bigr|^2=\frac1{64}\Bigl(8+\sum_{a\ne b}\omega^{(a-b)n}\Bigr).
$$

The 56 ordered differences $a-b$ with $a\neq b$ are the 56 nonzero residues modulo $57$, each once, so $A$ is a perfect difference set (a Singer set for the projective plane of order $7$). For $57\nmid n$ the sum over all residues $r$ of $\omega^{rn}$ is $0$, so the sum over nonzero $r$ is $-1$. Hence the probability is $1$ for $n=0$ and exactly $(8-1)/64=7/64$ for $1\le n\le56$.

## Upper bound: 56 frames for every closed eight-state reader

Fix one nonzero gate type. Changing coordinates after each position by the product of the zero-gate unitaries so far, we may assume every zero gate is the identity. Let $V_k$ be the unitary of the nonzero gate at position $k$, $P_0=I$ and $P_k=V_k\cdots V_1$. The block that is nonzero exactly at positions $i+1,\dots,j$ acts as $P_jP_i^\dagger$.

The all-zero block gives $\operatorname{tr}(E\rho)=1$. Since $0\le E\le I$, $E$ acts as the identity on the support of $\rho$, so $E\ge\rho$. For $i<j$ the block nonzero on $(i,j]$ gives

$$
\varepsilon\ge\operatorname{tr}\bigl(E\,P_jP_i^\dagger\rho P_iP_j^\dagger\bigr)\ge\operatorname{tr}\bigl(\rho\,P_jP_i^\dagger\rho P_iP_j^\dagger\bigr)=\operatorname{tr}(\rho_i\rho_j),\qquad \rho_k=P_k^\dagger\rho P_k .
$$

Let $n=L+1$ and $S=\sum_k\rho_k$. Then $\operatorname{tr}S=n$, so $\operatorname{tr}S^2\ge n^2/d$ by the Cauchy–Schwarz inequality for the eigenvalues. Also $\operatorname{tr}S^2=\sum_k\operatorname{tr}\rho_k^2+\sum_{k\neq l}\operatorname{tr}(\rho_k\rho_l)\le n+n(n-1)\varepsilon$. Hence

$$
\varepsilon\ge\frac{n/d-1}{n-1}.
$$

For $d=8$ this equals $7/64$ at $L=56$ and $25/228>7/64$ at $L=57$. So no closed eight-state reader achieves the error $7/64$ on 57 frames, whatever its initial state, measurement or position-dependent gates. The construction shows that 56 is attained.

## Upper bound: 35 frames for a real reader

Now let $\rho$ be a real density matrix and all gates real orthogonal. Then every $\rho_k$ is real symmetric. Put $X_k=\rho_k-I/8$, a real symmetric matrix of trace $0$. These form a real space of dimension $8\cdot9/2-1=35$. For $k\neq l$,

$$
\langle X_k,X_l\rangle=\operatorname{tr}(\rho_k\rho_l)-\tfrac18\le\tfrac7{64}-\tfrac8{64}<0 .
$$

*Lemma.* In $\mathbb R^m$ at most $m+1$ vectors have pairwise negative inner products.

*Proof.* Suppose $x_1,\dots,x_{m+2}$ do. The first $m+1$ are linearly dependent: $\sum_{i\le m+1}c_ix_i=0$ with some $c_i\neq0$. Let $I=\{i:c_i>0\}$, $J=\{i:c_i<0\}$ and $y=\sum_{i\in I}c_ix_i=\sum_{j\in J}(-c_j)x_j$. Then $\langle y,y\rangle=\sum_{i\in I,j\in J}c_i(-c_j)\langle x_i,x_j\rangle\le0$, so $y=0$. If $I\neq\emptyset$ then $\langle y,x_{m+2}\rangle=\sum_{i\in I}c_i\langle x_i,x_{m+2}\rangle<0$, a contradiction; so $I=\emptyset$, and in the same way $J=\emptyset$. This contradicts $c\neq0$. $\square$

So $L+1\le36$, and a real reader reads at most 35 frames at this error.

## Computation

The program `zero-block-phase-reader.py` checks the difference set, the probabilities $1$ and $7/64$ for every $0\le n\le56$ (exactly and in floating point), and the arithmetic of the two bounds.

## Sources

J. Singer, "A theorem in finite projective geometry and some applications to number theory", *Trans. Amer. Math. Soc.* 43 (1938) 377–385, doi:10.1090/S0002-9947-1938-1501951-4 (the cyclic difference sets; not checked against the original here).

First posted as a discussion comment on the book repository.
