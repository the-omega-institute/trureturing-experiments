# Uniqueness of the full signal state on the winning three-dimensional stabilizer support

In the one-use, equal-prior prime-clock depth experiment, fix a three-dimensional complement of a joint eigenstate of the winning commuting group $L=\{0,1,4,5\}$. By a Pauli translation one can use the complement of the trivial character. On that complement, the reduced signal density matrix maximizing the leading Landau coefficient is unique among all complex density matrices. It is diagonal in the stabilizer basis, has rank three, and its diagonal consists of the unique maximizing probabilities of the previous result. Consequently every optimal purification has Schmidt rank three. For another missing character use the corresponding Pauli translation. These uniqueness statements refer to each fixed code. [Definition of the experiment](https://github.com/the-omega-institute/trureturing-experiments/blob/f4166d71357207c1c65399a4b6834f7d2ab14e1e/experiments/ch39-omega-research/replay/route-readout-certificates/query-notes/stabilizer-reference-optima.md) · [Unique positive probabilities after stabilizer averaging](https://github.com/the-omega-institute/trureturing-experiments/blob/c2873fbf726424e5d91b6080e3ac3ac8aa347132/experiments/ch39-omega-research/replay/route-readout-certificates/query-notes/stabilizer-probability-uniqueness.md)

## The signs of the four coset matrices

Use $a_i=\lambda_{2,i}$, $b_j=\lambda_{3,j}$ in the eigenaxis order of the source. For the coset representatives $c=0,2,8,10$ let $i=\lfloor c/4\rfloor$ and $j=c\bmod4$. Taking the three nontrivial characters in order $1,2,3$, the four matrices from the Walsh formula are
$$
H_c=\begin{pmatrix}m&0&r\\0&m&t\\r&t&m\end{pmatrix},\quad
8m=a_i+a_{i+1}+b_j+b_{j+1},\quad
8r=a_i-a_{i+1},\quad 8t=b_j-b_{j+1}.
$$
The mixed Walsh coefficient vanishes because the weights are additive in $i,j$. The eigenvalues are $m$ and $m\pm\sqrt{r^2+t^2}$. The interval certificate proves the following data. The middle two rows also have $r,t\ne0$.

| Coset | Sign of $m$ | Positive, negative eigenvalue counts |
| --- | --- | --- |
| $0+L$ | negative | $(0,3)$ |
| $2+L$ | positive | $(2,1)$ |
| $8+L$ | negative | $(1,2)$ |
| $10+L$ | positive | $(3,0)$ |

Write $D_p=\operatorname{diag}(\sqrt{p_k})$ for a strictly positive probability vector. Each block $D_pH_cD_p$ has the same inertia as $H_c$. In the second row the single negative eigenline has full coordinate support. In the third row the single positive eigenline has full coordinate support. Indeed that eigenvalue $\lambda$ has the opposite sign to $m$, so $(mp_k-\lambda)z_k=-h_k\sqrt{p_kp_3}z_3$ for $k=1,2$ and $h_1=r,h_2=t$. The two nonzero couplings and the nonzero denominators force all three components of the eigenvector to be nonzero.

## Equality before averaging

Averaging an optimal reduced density $\rho$ over $L$ preserves the support and cannot reduce the score by concavity and covariance. The result is its stabilizer-basis diagonal, which must therefore equal the unique maximizing diagonal $p$. All $p_k$ are positive. Use the three allowed basis vectors $|k\rangle$ on the reference and all four on the signal. Let
$$
|\Omega\rangle=\sum_{k=1}^3|k\rangle\otimes|k\rangle,\qquad
J=\sum_g w_g(P_g\otimes I)|\Omega\rangle\langle\Omega|(P_g^\dagger\otimes I).
$$
The vector is deliberately unnormalized so that $(I\otimes\sqrt{\rho^\top})|\Omega\rangle$ is a normalized purification of $\rho$. Set $A=(I\otimes D_p)J(I\otimes D_p)$, $E=I\otimes(\sqrt{\rho^\top}D_p^{-1})$ and $G=E^\dagger E$. The equal optimal scores read $\|EAE^\dagger\|_1=\|A\|_1$. On the spaces
$$
V_c=\operatorname{span}\{P_c|k\rangle\otimes|k\rangle: k=1,2,3\},
$$
$A$ has matrices $D_pH_cD_p$ in the displayed bases. Here each $P_c$ translates the joint character by its commutation character, and may multiply the resulting vector by a unit phase. The four translations are distinct, since labels with equal commutation character differ by $L$. Thus the four spaces are orthogonal and account for all twelve dimensions. The same decomposition holds for $|A|$. Within a single $V_c$, off-diagonal entries vanish after the partial trace over the signal since $P_c|k\rangle$ are orthogonal. The diagonal of $D_p^{-1}\rho^\top D_p^{-1}$ consists entirely of ones. It follows that $\operatorname{tr}(G|A|)=\operatorname{tr}|A|$.

Writing $A=A_+-A_-$, the upper bound $\|EAE^\dagger\|_1\le\operatorname{tr}(G|A|)$ must be attained. For two positive matrices the trace norm of their difference equals the sum of their traces precisely when their images are orthogonal. Factoring $EA_\pm E^\dagger$ shows that $A_+^{1/2}G A_-^{1/2}=0$. Since $A$ has no kernel this says $G$ preserves its negative eigenspace. The argument also holds when $\rho$ is singular.

The whole space $V_0$ lies in the negative eigenspace. Apply $G$ to its basis vector $|k\rangle\otimes|k\rangle$. For $j\ne k$ the component on $|k\rangle\otimes|j\rangle$ belongs to the unique translated coset carrying the basis index $j$ to $k$. Holding $k$ fixed, distinct $j$ give distinct cosets. The projection onto each such coset is therefore a multiple of a single basis vector. In $V_2$ the negative space is a single line of full support, and in $V_8$ it is orthogonal to a line of full support. Neither negative space contains a coordinate axis. In $V_{10}$ the negative space is zero. Thus every projected component just described vanishes. Its coefficient, up to the unit basis phase, is $(D_p^{-1}\rho^\top D_p^{-1})_{jk}$. All off-diagonal entries of $\rho$ vanish, proving uniqueness.

Run <code>python3 stabilizer_signal_uniqueness.py</code> with python-flint to reproduce the four sign counts and certify both nonzero couplings in the two mixed blocks. The proof applies the resulting inequalities to arbitrary positive diagonal probabilities and arbitrary complex phases of the off-diagonal entries.
