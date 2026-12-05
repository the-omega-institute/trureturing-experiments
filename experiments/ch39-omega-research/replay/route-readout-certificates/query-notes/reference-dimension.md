# How much external reference recovers the first-order signal?

For one call distinguishing depths one and fixed $d\ge2$ of the two-prime Octarcon, a four-dimensional external reference is necessary and sufficient to extract the entire leading advantage. The following bounds apply to the randomized Fejér protocol, first taking the height limit and then the smoothing-order limit as in the [quantum Landau calculation](quantum-landau-advantage.md). Write $A_r$ for the coefficient of $H/N(H)$ in the equal-prior success probability above one half when the external reference has dimension $r$. The two qubits used below to represent the signal are both internal to its four-dimensional space.

| External dimension | Attainable coefficient | Upper bound |
| --- | ---: | ---: |
| 1 | $0.022598549335119648\ldots$ | attained |
| 2 | $0.027841475500077796\ldots$ | $<0.03043394028171169$ |
| 3 | at least the dimension-two value | $<0.03066268511875784$ |
| 4 | $0.030777057537280914\ldots$ | attained |

## An equality test for a signed two-qubit Pauli map

In the real eigenbasis of each marginal matrix $A_p$, the identity and three mutually orthogonal imaginary quaternion units give a Pauli basis up to phases. Products of two distinct imaginary axes are the third axis up to sign. Thus the sixteen bilateral eigenoperators form two-qubit Paulis $P_g$, with labels $g\in V=\mathbb F_2^2\times\mathbb F_2^2$ and multiplication given by XOR up to phase. Choose Hermitian representatives throughout. The limiting signed map is
$$
E(X)=\sum_{g=(i,j)} w_g P_g X P_g^*,\qquad
w_g=(\lambda_{2,i}+\lambda_{3,j})/16.
$$
Convergence of its finite-dimensional Choi matrix gives norm convergence, uniformly on inputs with fixed reference dimension. Thus the ordered optimal coefficient is one quarter of the maximum output trace norm of this limiting map. Convexity and compactness allow a pure maximizing probe. Its reduced signal state $\rho$ has rank at most $r$, and every such density matrix has a purification with an $r$-dimensional reference.

For each $g$ put $\psi_g=(P_g\otimes I)\psi$. The trace norm of $\sum_g w_g |\psi_g\rangle\langle\psi_g|$ reaches $\sum_g|w_g|$ exactly when the positive and negative mixtures have orthogonal supports. Indeed an optimal binary test for the two mixtures attains equality exactly when it accepts every positively weighted vector with probability one and every negatively weighted vector with probability zero. For an opposite-sign pair $g,k$, their overlap has modulus $|\operatorname{Tr}(\rho P_{g\oplus k})|$. Consequently, with
$$
D=\{g\oplus k : w_g>0,\ w_k<0\},
$$
a pure probe attains the full advantage exactly when all Pauli expectations of its reduced state vanish on $D$.

This gives an exact dimension test for any real signed combination in a two-qubit Pauli basis.

* Dimension one suffices exactly when the allowed nonidentity labels contain three distinct labels $a,b,a\oplus b$ with $P_a$ and $P_b$ commuting. Their common eigenstate has a rank-one stabilizer projector supported on those three labels and the identity. Conversely, write a pure state as $(I+T)/4$, where $T=\sum_{h\ne0} t_h P_h$. Purity forces $T^2=3I+2T$. At least one $t_h$ is nonzero. A nonzero coefficient of $P_h$ in $T^2$ must come from a pair of distinct commuting Paulis with nonzero coefficients, since squares contribute only the identity and anticommuting pairs cancel. The two indices and their XOR $h$ give the required triple.
* If any nonidentity label $h$ is missing from $D$, then $(I+P_h)/4$ is a normalized rank-two state satisfying every constraint. In the absence of an allowed commuting triple the minimum is exactly two.
* If $D$ contains all fifteen nonidentity labels, the only feasible marginal is $I/4$ by orthogonality of the Pauli basis. The minimum external dimension is exactly four, and every optimal pure probe is maximally entangled across signal and reference.

For the two prime clocks, order the four labels of each marginal as the identity eigenvector followed by the three pure-axis eigenvectors in ascending eigenvalue order. The certified rows of the sign matrix $(w_{ij})$ are `0-++`, `----`, `+-++`, `+-++`. Taking XOR of all opposite-sign pairs covers all fifteen nonidentity labels. The zero-weight identity imposes no constraint.

## Bounds below full reference dimension

For fixed $h\ne0$, split the sixteen labels into disjoint pairs $g,g\oplus h$. For an opposite-sign pair with absolute weights $a,b$ and overlap of modulus $z=|\operatorname{Tr}(\rho P_h)|$, its contribution has trace norm $\sqrt{(a+b)^2-4abz^2}$. Its deficit below $a+b$ is at least $2abz^2/(a+b)$ by rationalizing the difference. The triangle inequality applied to the pairs therefore bounds the total trace-norm deficit $\Delta$ by
$$
\Delta\ge c_h|\operatorname{Tr}(\rho P_h)|^2,\qquad
c_h=\sum_{g:\,w_g>0>w_{g\oplus h}}
\frac{2w_g |w_{g\oplus h}|}{w_g+|w_{g\oplus h}|}.
$$
Each opposite-sign pair is counted once for the chosen $h$. All $c_h$ are positive for these clocks. The Pauli expansion gives $\sum_{h\ne0}|\operatorname{Tr}(\rho P_h)|^2=4\operatorname{Tr}(\rho^2)-1\ge4/r-1$. Summing the fifteen inequalities $|\operatorname{Tr}(\rho P_h)|^2\le\Delta/c_h$ yields
$$
A_4-A_r\ge\frac{4/r-1}{4\sum_{h\ne0}1/c_h},\qquad
0.00034311725556923<\frac{1}{4\sum_{h\ne0}1/c_h}<0.00034311725556924 .
$$

An explicit qubit reference already improves the signal-only result. Prepare the right internal qubit maximally entangled with the external reference. Independently, prepare the left internal qubit pure along a maximizing singular direction of its marginal Bloch derivative $M_2$. Put $s=\|M_2\|_2=\max_i|\lambda_{2,i}|/2$. The derivative on the full signal is $E_2\otimes\mathcal D_3+\mathcal D_2\otimes E_3$, with completely depolarizing qubit marginals $\mathcal D_p$. The left Bloch derivative has eigenvalues $\pm s/2$ on this preparation. The right derivative on its entangled pair has normalized Choi eigenvalues $\lambda_{3,j}/4$. Since depolarizing the right pair gives $I_4/4$ and depolarizing the pure left qubit gives $I_2/2$, the output eigenvalues are $(\lambda_{3,j}\pm s)/8$. Its equal-prior advantage coefficient is $\sum_j\max(|\lambda_{3,j}|,s)/16$. The exact optimum for a reference of dimension two or three remains open. For comparison the signal-only coefficient is $\max_{p,i}|\lambda_{p,i}|/8$, obtained by a product preparation of the two internal qubits. [Signal-only calculation at fixed concurrence](https://github.com/the-omega-institute/trureturing-experiments/blob/f189c91918cc9104c874edad4ec89314f0e7eb64/experiments/ch39-omega-research/replay/route-readout-certificates/query-notes/real-query-moments.md)

Run `python3 reference_dimension.py` with python-flint to reproduce the sign matrix, coverage, construction, full coefficient and strict finite-rank upper bounds using Arb intervals.
