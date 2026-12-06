# Optimizing quantum reference states in stabilizer supports

Use the base-2 and base-3 Fejér-clock experiment with one ordinary use to distinguish depth one from fixed depth $d\ge 2$ at equal priors. Let $N(H)$ count the positive zeta ordinates through height $H$, with multiplicity. The quantity optimized below is the advantage over chance multiplied by $N(H)/H$, first taking the height limit at fixed smoothing order, then removing the smoothing. The limiting signed map is a sum of two-qubit Pauli conjugations with real weights $w_{ij}=(\lambda_{2,i}+\lambda_{3,j})/16$. Use index $0$ for the identity, $1$ for the negative marginal eigenvalue, and $2,3$ for the positive eigenvalues in increasing order. Write the Pauli label as the binary integer $4i+j$. Products use bitwise XOR up to a global phase. The inputs and the coefficient normalization are given in [the Landau calculation](quantum-landau-advantage.md) and the [reference dimension proof](https://github.com/the-omega-institute/trureturing-experiments/blob/a1a5c95aabc2707c9d7c308cfa3cdb21c2f3b637/experiments/ch39-omega-research/replay/route-readout-certificates/query-notes/reference-dimension.md).

## Two-dimensional Pauli eigenspaces

Consider any probe whose reduced signal state is supported in a fixed eigenspace of a nonidentity Pauli $P_h$. Allow arbitrary purification in an external reference. The best coefficient in this code is
$$
\frac14\sum_{\{g,g\oplus h\}}|w_g+w_{g\oplus h}|.
$$
The sum runs over eight disjoint pairs. Among all fifteen choices of $h$ the unique winning label is $h=4$, with value between $0.02784147550007779$ and $0.02784147550007781$. The two eigenspaces for a given label give the same value.

To prove optimality within each code, let $F(\rho)$ be the achievable coefficient using a purification of the reduced signal state $\rho$. Any two such purifications differ by an isometry on the reference, so give the same optimum. The function is concave: purify a mixture by coherently attaching a flag to each component; measuring the flag and using the conditional optimum attains the average. The resulting purification can be compressed to a reference of dimension $\operatorname{rank}\rho$ by Schmidt decomposition. Pauli covariance gives $F(P\rho P^*)=F(\rho)$. The Paulis commuting with $h$ act irreducibly on its two-dimensional eigenspace. Indeed the quotient of the commuting labels by $\langle h\rangle$ contains two anticommuting Paulis on that code. Averaging therefore gives the normalized code projector as a maximizer. Its Pauli expectations vanish outside $0,h$. On the purified input, outputs with labels $g$ and $g\oplus h$ coincide up to phase. Distinct pairs have orthogonal outputs. The equal-prior norm formula gives the displayed sum.

## Three-dimensional complements of stabilizer states

Now restrict the signal to the orthogonal complement of a two-qubit stabilizer state. Such a state is a joint eigenvector of a maximal commuting Pauli group $L=\{0,u,v,u\oplus v\}$. All four possible deleted eigenvectors are equivalent under Pauli translation. Optimizing every state supported on each resulting three-dimensional code gives a best coefficient $S$ with
$$
0.02866521633 < S < 0.02866521802.
$$
Only the group $L=\{0,1,4,5\}$ attains this optimum among the fifteen groups. For every other group the optimum is below $0.0284280$. On the winning support even the simple ratio $7:14:19$ gives more than $0.02866518894$. This is a lower bound for an arbitrary three-dimensional reference. The best unrestricted supports at ranks two and three remain open.

Average a trial $\rho$ over $L$. The deleted eigenline stays fixed and concavity makes the diagonal signal state at least as effective. Label the three remaining characters $1,2,3$, omitting the zero character by translation. Let $p_i$ be their probabilities, $D=\operatorname{diag}(\sqrt{p_i})$, and $\chi_i(l)$ their signs in the ordered basis $(u,v)$. Define for each coset $c+L$ the real matrix
$$
(H_c)_{ij}=\sum_{l\in L}w_{c\oplus l}\chi_i(l)\chi_j(l).
$$
For the standard purification, the four outputs in one coset have components $\sqrt{p_i}\chi_i(l)$ in orthonormal rows, up to irrelevant phases. Distinct cosets occupy orthogonal blocks, since every Pauli outside $L$ has zero expectation in an $L$-diagonal input. The coefficient is consequently $\frac14\sum_c\|D H_c D\|_1$.

A positive rational trial $p$ gives both bounds. It is an achievable input. Also set $Y_c=D^{-1}|D H_c D|D^{-1}$. Then $Y_c\pm H_c$ are positive semidefinite. For any other probabilities $q$, congruence by $\operatorname{diag}(\sqrt{q_i})$ preserves these inequalities. Taking traces on the positive and negative spectral subspaces bounds the coefficient by $\frac14\max_i\sum_c(Y_c)_{ii}$, including boundary inputs. The certificate enumerates the fifteen groups and gives one set of rational probabilities per group. For the winner they are $(17508077,35123372,47368551)/10^8$. It computes each norm and diagonal of $Y_c$ by interval evaluation of the three eigenvalues and their spectral projectors. No global optimality of a floating-point search is required. The source uses $180$-bit Arb and the predecessor's certified marginal eigenvalues.

Run the accompanying <code>stabilizer_query_certificate.py</code> in this directory with python-flint. It verifies all numerical bounds, including the separate $7:14:19$ witness.
